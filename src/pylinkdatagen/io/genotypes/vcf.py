"""Read genotypes at annotation sites from VCF, BCF and gVCF files.

Any number of files are merged by sample. Calls are looked up by chromosome and
position (a `chr` prefix is ignored) and must match the site's REF base; the count
of the site's ALT allele is taken from each sample's GT, and samples carrying any
other allele are missing. gVCF reference blocks (`INFO/END`) give homozygous
reference calls at every annotation site they cover, which is how sites where the
whole family matches the reference get genotyped. Haploid calls (male chrX) count
as homozygous. Per-sample depth and genotype quality filters set only that sample
missing. A sample with a passing call carrying an allele that removes a site (a
deletion, MNP or complex allele whose REF bases run past the site, or a symbolic
`<DEL>` or `<CN0>`) is missing at that site, whatever other records say there.
"""

import dataclasses
import os
from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field
from enum import Enum, auto
from pathlib import Path

import numpy as np
from cyvcf2 import VCF, Variant

from pylinkdatagen.chromosomes import bare_chrom
from pylinkdatagen.errors import InputError
from pylinkdatagen.model import MISSING, Genotypes, Markers

REF_ONLY_ALTS = frozenset({"<NON_REF>", "<*>", "*", "."})
"""ALT entries that carry no alternative base: gVCF and all-sites placeholders."""
SYMBOLIC_DELETIONS = ("<DEL", "<CN0>")
"""Prefixes of symbolic ALT alleles that remove the reference bases they span."""
PASSING_FILTERS = frozenset({"RefCall"})
"""Non-PASS FILTER values that still mean a valid call (DeepVariant hom-ref)."""
HAPLOID_PAD = -2
"""cyvcf2's marker for the absent second allele of a haploid call."""
INDEX_SUFFIXES = (".tbi", ".csi")


@dataclass(frozen=True)
class VcfFilters:
    """Per-call and per-record quality thresholds."""

    min_dp: int = 10
    min_gq: int = 20
    pass_only: bool = True


@dataclass
class VcfReport:
    """Counts gathered while reading VCF files.

    `other_allele_calls` and `deleted_calls` count distinct calls set missing; a
    call flagged both ways is counted under the record read first.
    """

    records: int = 0
    failed_filter: int = 0
    ref_mismatch: int = 0
    indel_records: int = 0
    other_allele_records: int = 0
    other_allele_calls: int = 0
    deletion_records: int = 0
    deleted_calls: int = 0
    sites_called: int = 0
    block_sites: int = 0
    failed_calls: int = 0
    imputed_ref: int = 0
    uncovered_chromosomes: list[str] = field(default_factory=list)


@dataclass(frozen=True)
class SiteIndex:
    """Annotation sites on one chromosome, sorted by position."""

    pos: np.ndarray
    ref: np.ndarray
    alt: np.ndarray
    row: np.ndarray


@dataclass
class CallMatrix:
    """ALT allele counts being filled in, sites by samples, and what was observed.

    `seen` marks calls some record spoke for, usable or not. `unusable` marks
    samples carrying an allele that is neither the site's REF nor its ALT (from
    another record at the same position), or an allele from upstream that removes
    the site; these end up missing. `covered` marks calls inside the span of
    records a sample's file has on that chromosome, the only places
    `absent_as_ref` may fill in.
    """

    alt: np.ndarray
    seen: np.ndarray
    unusable: np.ndarray
    covered: np.ndarray
    report: VcfReport = field(default_factory=VcfReport)


class RecordKind(Enum):
    """How a record is read."""

    BLOCK = auto()
    """No alternative base: a gVCF reference block or all-sites reference call."""
    SITE = auto()
    """A single-base REF with alternative bases."""
    INDEL = auto()
    """A multi-base REF; it says nothing usable about a SNP at its position."""


def site_index(markers: Markers) -> dict[str, SiteIndex]:
    """Per-chromosome position index of the annotation sites."""
    frame = markers.frame.with_row_index("_row").sort("chrom", "pos")
    index = {}
    for (chrom,), part in frame.group_by("chrom", maintain_order=True):
        index[str(chrom)] = SiteIndex(
            pos=part["pos"].to_numpy(),
            ref=part["ref"].to_numpy(),
            alt=part["alt"].to_numpy(),
            row=part["_row"].to_numpy(),
        )
    return index


def empty_matrix(sites: int, samples: int) -> CallMatrix:
    """A call matrix with every call missing and nothing observed."""
    shape = (sites, samples)
    return CallMatrix(
        alt=np.full(shape, MISSING, np.int8),
        seen=np.zeros(shape, bool),
        unusable=np.zeros(shape, bool),
        covered=np.zeros(shape, bool),
    )


def sample_columns(vcf_samples: Sequence[str], wanted: Sequence[str]) -> dict[int, int]:
    """Map each wanted sample found in a file to (file column -> output column)."""
    position = {name: i for i, name in enumerate(vcf_samples)}
    return {position[name]: out for out, name in enumerate(wanted) if name in position}


def allele_columns(gt: np.ndarray) -> np.ndarray:
    """Two allele columns per sample from cyvcf2's genotype array.

    cyvcf2 returns one column per allele of the record's largest ploidy plus a
    final phase flag. The flag is dropped; an all-haploid record gains a padded
    second column, and calls with more than two alleles become no-calls.
    """
    alleles = gt[:, :-1]
    if alleles.shape[1] == 1:
        pad = np.full_like(alleles, HAPLOID_PAD)
        return np.concatenate([alleles, pad], axis=1)
    pair = alleles[:, :2].copy()
    if alleles.shape[1] > 2:
        polyploid = (alleles[:, 2:] != HAPLOID_PAD).any(axis=1)
        pair[polyploid] = -1
    return pair


def alt_copies(gt: np.ndarray, alt_index: int) -> np.ndarray:
    """Copies of allele `alt_index` per sample; missing for no-calls and other alleles.

    `gt` holds two allele columns per sample (see `allele_columns`).
    """
    first = gt[:, 0]
    second = np.where(gt[:, 1] == HAPLOID_PAD, first, gt[:, 1])
    alleles = np.stack([first, second], axis=1)
    usable = ((alleles == 0) | (alleles == alt_index)).all(axis=1)
    counts = (alleles == alt_index).sum(axis=1).astype(np.int8)
    return np.where(usable, counts, MISSING).astype(np.int8)


def ref_copies(gt: np.ndarray) -> np.ndarray:
    """Zero ALT copies for homozygous (or hemizygous) reference calls, else missing."""
    second = np.where(gt[:, 1] == HAPLOID_PAD, gt[:, 0], gt[:, 1])
    hom_ref = (gt[:, 0] == 0) & (second == 0)
    return np.where(hom_ref, 0, MISSING).astype(np.int8)


def passing_calls(
    variant: Variant, columns: np.ndarray, filters: VcfFilters
) -> np.ndarray:
    """Whether each selected sample's call meets the depth and quality thresholds."""
    keep = np.ones(columns.size, dtype=bool)
    if filters.min_dp > 0 and (depth := variant.format("DP")) is not None:
        keep &= depth[columns, 0] >= filters.min_dp
    if filters.min_gq > 0 and (quality := variant.format("GQ")) is not None:
        keep &= quality[columns, 0] >= filters.min_gq
    return keep


def format_fields(vcf: VCF) -> set[str]:
    """FORMAT fields declared in a VCF header."""
    return {h["ID"] for h in vcf.header_iter() if h["HeaderType"] == "FORMAT"}


def file_filters(vcf: VCF, filters: VcfFilters) -> VcfFilters:
    """The filters usable on one file: thresholds on undeclared fields are dropped."""
    declared = format_fields(vcf)
    return dataclasses.replace(
        filters,
        min_dp=filters.min_dp if "DP" in declared else 0,
        min_gq=filters.min_gq if "GQ" in declared else 0,
    )


def record_passes(variant: Variant, filters: VcfFilters) -> bool:
    """Whether the record's FILTER allows its calls to be used."""
    status = variant.FILTER
    return not filters.pass_only or status is None or status in PASSING_FILTERS


def covered_sites(sites: SiteIndex, start: int, end: int) -> slice:
    """Index range of annotation sites with start <= pos <= end."""
    lo = int(np.searchsorted(sites.pos, start, side="left"))
    hi = int(np.searchsorted(sites.pos, end, side="right"))
    return slice(lo, hi)


def classify_record(ref: str, alts: Sequence[str]) -> RecordKind:
    """Whether a record is a reference block, a SNP-style site or an indel."""
    if not alts or all(alt in REF_ONLY_ALTS for alt in alts):
        return RecordKind.BLOCK
    if len(ref) != 1:
        return RecordKind.INDEL
    return RecordKind.SITE


def symbolic_end(variant: Variant, allele: int) -> int:
    """Last reference base a symbolic deletion removes: `INFO/END`, else POS + |SVLEN|.

    `SVLEN` may hold one value per ALT allele (VCF 4.4); `allele` is 1-based.
    """
    if variant.INFO.get("END") is not None:
        return variant.end
    svlen = variant.INFO.get("SVLEN")
    if svlen is None:
        return variant.POS
    if isinstance(svlen, tuple):
        svlen = svlen[allele - 1]
    return variant.POS + abs(int(svlen))


def replaced_bases(pos: int, ref: str, alt: str) -> tuple[int, int]:
    """First and last reference positions a sequence ALT changes or removes.

    Bases REF and ALT share at either end are left out, so an insertion replaces
    nothing (an empty range, last < first) and a deletion only what it removes.
    """
    prefix = len(os.path.commonprefix([ref, alt]))
    tail_ref, tail_alt = ref[prefix:][::-1], alt[prefix:][::-1]
    suffix = len(os.path.commonprefix([tail_ref, tail_alt]))
    return pos + prefix, pos + len(ref) - suffix - 1


def removed_range(variant: Variant, ref: str, alt: str, allele: int) -> tuple[int, int]:
    """First and last reference positions one ALT allele removes or replaces."""
    if alt.startswith(SYMBOLIC_DELETIONS):
        return variant.POS + 1, symbolic_end(variant, allele)
    if alt.startswith("<") or alt in REF_ONLY_ALTS:
        return variant.POS, variant.POS - 1
    return replaced_bases(variant.POS, ref, alt)


def deletion_spans(
    variant: Variant,
    kind: RecordKind,
    ref: str,
    alts: Sequence[str],
    sites: SiteIndex,
) -> list[tuple[int, slice]]:
    """Annotation sites after a record's POS that each ALT allele removes.

    Returns (1-based allele, site range) for alleles whose range holds a site. Only
    multi-base REF records and symbolic deletions can remove a downstream site;
    sites at POS itself are read from the record as usual.
    """
    if kind is RecordKind.BLOCK:
        return []
    if kind is RecordKind.SITE and not any(alt.startswith("<") for alt in alts):
        return []
    spans = []
    for allele, alt in enumerate(alts, start=1):
        first, last = removed_range(variant, ref, alt, allele)
        span = covered_sites(sites, max(first, variant.POS + 1), last)
        if span.start != span.stop:
            spans.append((allele, span))
    return spans


def store(
    matrix: CallMatrix, rows: np.ndarray, out: np.ndarray, calls: np.ndarray
) -> None:
    """Write calls for the given annotation rows and output sample columns."""
    matrix.alt[np.ix_(rows, out)] = calls
    mark_seen(matrix, rows, out)


def mark_seen(matrix: CallMatrix, rows: np.ndarray, out: np.ndarray) -> None:
    """Record that these calls were observed, so they are never treated as absent."""
    matrix.seen[np.ix_(rows, out)] = True


def carriers(gt: np.ndarray, allele: int | None = None) -> np.ndarray:
    """Samples carrying `allele`, or any non-reference allele when it is None."""
    if allele is None:
        return (gt > 0).any(axis=1)
    return (gt == allele).any(axis=1)


def flag_unusable(
    matrix: CallMatrix, rows: np.ndarray, out: np.ndarray, flagged: np.ndarray
) -> int:
    """Mark the flagged samples' calls at `rows` unusable; return how many are new."""
    cells = np.ix_(rows, out)
    before = matrix.unusable[cells]
    new = flagged[None, :] & ~before
    matrix.unusable[cells] = before | new
    return int(new.sum())


def mark_other_alleles(
    matrix: CallMatrix, rows: np.ndarray, out: np.ndarray, gt: np.ndarray
) -> None:
    """Flag samples carrying a non-reference allele of a record without the site's ALT.

    Such a record (a split multiallelic site, say) says nothing about the site's
    ALT allele, so it never writes calls; its carriers are set missing at the end.
    """
    matrix.report.other_allele_calls += flag_unusable(matrix, rows, out, carriers(gt))


def deletion_calls(
    matrix: CallMatrix,
    sites: SiteIndex,
    spans: list[tuple[int, slice]],
    out: np.ndarray,
    gt: np.ndarray,
    passing: np.ndarray,
) -> None:
    """Flag carriers of each allele at every annotation site that allele removes.

    A carrier has at most one copy of the reference sequence there, so no record
    at the site itself can give a usable diploid call; the calls are set missing at
    the end. Only calls passing the depth and quality thresholds count. Samples
    carrying other alleles, or none, are untouched.
    """
    report = matrix.report
    for allele, span in spans:
        flagged = carriers(gt, allele) & passing
        report.deleted_calls += flag_unusable(matrix, sites.row[span], out, flagged)
    report.deletion_records += 1


def ref_block_calls(
    matrix: CallMatrix,
    sites: SiteIndex,
    span: slice,
    out: np.ndarray,
    gt: np.ndarray,
    passing: np.ndarray,
) -> None:
    """Homozygous reference calls at every annotation site a reference block covers."""
    calls = np.where(passing, ref_copies(gt), MISSING).astype(np.int8)
    rows = sites.row[span]
    store(matrix, rows, out, np.broadcast_to(calls, (rows.size, calls.size)))
    matrix.report.block_sites += rows.size


def site_calls(
    ref: str,
    alts: list[str],
    matrix: CallMatrix,
    sites: SiteIndex,
    i: int,
    out: np.ndarray,
    gt: np.ndarray,
    passing: np.ndarray,
) -> None:
    """Calls at annotation site `i` from a record at its position."""
    report = matrix.report
    row = sites.row[i : i + 1]
    if ref != sites.ref[i]:
        report.ref_mismatch += 1
        mark_seen(matrix, row, out)
        return
    if sites.alt[i] not in alts:
        mark_other_alleles(matrix, row, out, gt)
        report.other_allele_records += 1
        return
    alt_index = alts.index(sites.alt[i]) + 1
    calls = np.where(passing, alt_copies(gt, alt_index), MISSING).astype(np.int8)
    report.failed_calls += int((~passing).sum())
    store(matrix, row, out, calls[None, :])
    report.sites_called += 1


def read_record(
    variant: Variant,
    sites: SiteIndex,
    columns: np.ndarray,
    out: np.ndarray,
    filters: VcfFilters,
    matrix: CallMatrix,
) -> None:
    """Fill in calls from one record at the annotation sites it covers or deletes."""
    ref, alts = variant.REF, variant.ALT
    kind = classify_record(ref, alts)
    end = variant.end if kind is RecordKind.BLOCK else variant.POS
    span = covered_sites(sites, variant.POS, end)
    at_site = span.start != span.stop
    deletions = deletion_spans(variant, kind, ref, alts, sites)
    if not at_site and not deletions:
        return
    if not record_passes(variant, filters):
        if at_site:
            matrix.report.failed_filter += 1
            mark_seen(matrix, sites.row[span], out)
        return
    if kind is RecordKind.INDEL:
        if at_site:
            matrix.report.indel_records += 1
            mark_seen(matrix, sites.row[span], out)
        if not deletions:
            return
    gt = allele_columns(variant.genotype.array()[columns])
    passing = passing_calls(variant, columns, filters)
    if deletions:
        deletion_calls(matrix, sites, deletions, out, gt, passing)
    match kind:
        case RecordKind.BLOCK:
            ref_block_calls(matrix, sites, span, out, gt, passing)
        case RecordKind.SITE if at_site:
            for i in range(span.start, span.stop):
                site_calls(ref, alts, matrix, sites, i, out, gt, passing)


def is_indexed(path: Path) -> bool:
    """Whether a tabix or CSI index sits next to the file."""
    return any(Path(f"{path}{suffix}").exists() for suffix in INDEX_SUFFIXES)


def records(vcf: VCF, path: Path, chroms: set[str]) -> Iterator:
    """The file's records, only on annotation chromosomes when the file is indexed."""
    if not is_indexed(path):
        yield from vcf
        return
    for name in vcf.seqnames:
        if bare_chrom(name) in chroms:
            yield from vcf(name)


def extend_span(spans: dict[str, list[int]], chrom: str, start: int, end: int) -> None:
    """Widen a chromosome's observed record span to include start..end."""
    span = spans.get(chrom)
    if span is None:
        spans[chrom] = [start, end]
    else:
        span[0] = min(span[0], start)
        span[1] = max(span[1], end)


def mark_covered(
    matrix: CallMatrix,
    index: dict[str, SiteIndex],
    spans: dict[str, list[int]],
    out: np.ndarray,
) -> None:
    """Mark the annotation sites inside a file's record spans for its samples."""
    for chrom, (start, end) in spans.items():
        sites = index[chrom]
        rows = sites.row[covered_sites(sites, start, end)]
        matrix.covered[np.ix_(rows, out)] = True


def read_file(
    path: Path,
    index: dict[str, SiteIndex],
    samples: Sequence[str],
    filters: VcfFilters,
    matrix: CallMatrix,
) -> tuple[set[str], set[str]]:
    """Read one VCF/BCF/gVCF into the call matrix.

    Returns the file's sample names and the annotation chromosomes it has records on.
    """
    vcf = VCF(str(path), gts012=False, lazy=True, threads=2)
    try:
        names = set(vcf.samples)
        mapping = sample_columns(vcf.samples, samples)
        if not mapping:
            raise InputError(f"{path}: none of the requested samples are in this file")
        columns = np.fromiter(mapping.keys(), dtype=np.int64)
        out = np.fromiter(mapping.values(), dtype=np.int64)
        usable = file_filters(vcf, filters)
        spans: dict[str, list[int]] = {}
        for variant in records(vcf, path, set(index)):
            matrix.report.records += 1
            chrom = bare_chrom(variant.CHROM)
            sites = index.get(chrom)
            if sites is not None:
                extend_span(spans, chrom, variant.POS, variant.end)
                read_record(variant, sites, columns, out, usable, matrix)
    finally:
        vcf.close()
    mark_covered(matrix, index, spans, out)
    return names, set(spans)


def vcf_samples(paths: Sequence[Path]) -> set[str]:
    """Every sample name in the files' headers."""
    names: set[str] = set()
    for path in paths:
        vcf = VCF(str(path))
        try:
            names.update(vcf.samples)
        finally:
            vcf.close()
    return names


def to_allele_b(markers: Markers, alt: np.ndarray) -> np.ndarray:
    """Convert ALT allele counts to copies of allele B, keeping missing calls."""
    alt_is_b = (markers.frame["alt"] == markers.frame["allele_b"]).to_numpy()[:, None]
    b = np.where(alt_is_b, alt, 2 - alt)
    return np.where(alt == MISSING, MISSING, b).astype(np.int8)


def fill_absent_as_ref(matrix: CallMatrix) -> None:
    """Call homozygous reference wherever a covering file has no record for a sample.

    Calls already known to be unusable (a third allele or a spanning deletion) are
    left alone, so the count is of calls that really end up as reference.
    """
    absent = matrix.covered & ~matrix.seen & ~matrix.unusable
    matrix.alt[absent] = 0
    matrix.report.imputed_ref = int(absent.sum())


def mask_unusable_calls(matrix: CallMatrix) -> None:
    """Set calls of samples carrying a third allele or a spanning deletion missing."""
    matrix.alt[matrix.unusable] = MISSING


def read_vcf(
    paths: Sequence[Path],
    markers: Markers,
    samples: Sequence[str],
    sample_ids: tuple[tuple[str, str], ...],
    filters: VcfFilters | None = None,
    absent_as_ref: bool = False,
) -> tuple[Genotypes, VcfReport]:
    """Genotypes at every annotation site for `samples`, merged across `paths`.

    Output columns follow `samples`. A site no file covers for a sample is missing,
    unless `absent_as_ref`, which calls it homozygous reference when it lies within
    the span of records the sample's file has on that chromosome (only safe for
    joint-called VCFs that omit sites where every sample is reference). A sample
    carrying a deletion that spans the site is missing there either way.
    """
    filters = filters or VcfFilters()
    if (duplicate := markers.duplicate_id()) is not None:
        raise InputError(f"annotation IDs must be unique to read a VCF: {duplicate}")
    matrix = empty_matrix(markers.frame.height, len(samples))
    index = site_index(markers)
    found: set[str] = set()
    chroms: set[str] = set()
    for path in paths:
        names, seen_chroms = read_file(path, index, samples, filters, matrix)
        found |= names
        chroms |= seen_chroms
    absent = [s for s in samples if s not in found]
    if absent:
        raise InputError(f"samples not in any VCF: {', '.join(absent)}")
    matrix.report.uncovered_chromosomes = [c for c in index if c not in chroms]
    if absent_as_ref:
        fill_absent_as_ref(matrix)
    mask_unusable_calls(matrix)
    genotypes = Genotypes(
        marker_ids=markers.frame["id"].to_numpy(),
        sample_ids=sample_ids,
        calls=to_allele_b(markers, matrix.alt),
    )
    return genotypes, matrix.report
