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

Sites a file has no record at stay missing unless absent calls are filled (see
`AbsentFill`), which calls them homozygous reference only where there is evidence
the sample was callable: inside its callable BED, or else near its own usable calls.
"""

import os
import warnings
from collections.abc import Iterable, Iterator, Sequence
from contextlib import closing
from dataclasses import dataclass, field, replace
from enum import Enum, auto
from pathlib import Path

import numpy as np
from cyvcf2 import VCF, Variant

from pylinkdatagen.chromosomes import bare_chrom
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.bed import Intervals, in_intervals, read_bed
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
UNKNOWN_GT = 2
"""cyvcf2's `gt_types` code for a missing genotype (with `gts012=False`)."""
COHORT_SAMPLES = 100
"""Above this many samples, a file's absent sites are mostly coverage gaps."""


@dataclass(frozen=True)
class AbsentFill:
    """Which absent calls to fill as homozygous reference.

    A sample with a callable BED in `beds` (keyed by VCF sample name) is filled
    inside it; any other sample only within `window` bp of a record where its own
    call is usable. Either way, only on chromosomes the sample's file has records on.
    """

    window: int = 10_000
    beds: dict[str, Path] = field(default_factory=dict)


@dataclass(frozen=True)
class FillEvidence:
    """`AbsentFill` with the BEDs read, keyed by VCF sample name."""

    window: int
    callable: dict[str, Intervals]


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
    imputed_ref_per_sample: dict[str, int] = field(default_factory=dict)
    uncovered_chromosomes: list[str] = field(default_factory=list)
    cohort_files: list[str] = field(default_factory=list)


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
    the site; these end up missing. `fillable` marks calls where there is evidence
    the sample was callable (see `AbsentFill`), the only places absent calls may be
    filled in.
    """

    alt: np.ndarray
    seen: np.ndarray
    unusable: np.ndarray
    fillable: np.ndarray
    report: VcfReport = field(default_factory=VcfReport)


class DuplicateVcfWarning(UserWarning):
    """The same VCF was given more than once."""


@dataclass(frozen=True)
class VcfHeader:
    """A VCF's samples and, when it is indexed, the chromosomes it has records on."""

    path: Path
    samples: tuple[str, ...]
    chroms: frozenset[str] | None
    """Bare names of the chromosomes asked about that have records; None if the
    file has no index, so its chromosomes are only known once it is read."""


Sources = dict[tuple[str, str], Path]
"""The file that gave each (sample, chromosome) its records."""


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
        fillable=np.zeros(shape, bool),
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
    alleles = diploid(gt)
    usable = ((alleles == 0) | (alleles == alt_index)).all(axis=1)
    return missing_unless(usable, (alleles == alt_index).sum(axis=1))


def ref_copies(gt: np.ndarray) -> np.ndarray:
    """Zero ALT copies for homozygous (or hemizygous) reference calls, else missing."""
    return missing_unless((diploid(gt) == 0).all(axis=1), 0)


def diploid(gt: np.ndarray) -> np.ndarray:
    """Allele columns with a haploid call's pad replaced by its one allele."""
    return np.where(gt == HAPLOID_PAD, gt[:, :1], gt)


def missing_unless(keep: np.ndarray, calls: np.ndarray | int) -> np.ndarray:
    """int8 `calls` where `keep` holds, missing elsewhere."""
    return np.where(keep, calls, MISSING).astype(np.int8)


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
    return replace(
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
    calls = missing_unless(passing, ref_copies(gt))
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
        # A record without the site's ALT (a split multiallelic site, say) says
        # nothing about that allele: its carriers are set missing at the end.
        report.other_allele_calls += flag_unusable(matrix, row, out, carriers(gt))
        report.other_allele_records += 1
        return
    alt_index = alts.index(sites.alt[i]) + 1
    calls = missing_unless(passing, alt_copies(gt, alt_index))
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


def records(vcf: VCF, path: Path, chroms: set[str]) -> Iterator[Variant]:
    """The file's records, only on annotation chromosomes when the file is indexed."""
    if not is_indexed(path):
        yield from vcf
        return
    for name in vcf.seqnames:
        if bare_chrom(name) in chroms:
            yield from vcf(name)


def usable_calls(
    variant: Variant, columns: np.ndarray, filters: VcfFilters
) -> np.ndarray:
    """Whether each selected sample has a called genotype passing every filter."""
    if not record_passes(variant, filters):
        return np.zeros(columns.size, bool)
    called = variant.gt_types[columns] != UNKNOWN_GT
    return called & passing_calls(variant, columns, filters)


@dataclass
class UsableRecords:
    """The span of each record on one chromosome and who has a usable call there."""

    chrom: str
    first: list[int] = field(default_factory=list)
    last: list[int] = field(default_factory=list)
    usable: list[np.ndarray] = field(default_factory=list)

    def add(self, variant: Variant, usable: np.ndarray) -> None:
        """Record one record's span and usable calls."""
        self.first.append(variant.POS)
        self.last.append(variant.end)
        self.usable.append(usable)


def mark_window_fillable(
    matrix: CallMatrix,
    sites: SiteIndex,
    found: UsableRecords,
    out: np.ndarray,
    window: int,
) -> None:
    """Mark sites within `window` bp of a record where each sample's call is usable."""
    if not found.usable:
        return
    first = np.asarray(found.first) - window
    last = np.asarray(found.last) + window
    usable = np.stack(found.usable)
    for j, column in enumerate(out):
        keep = usable[:, j]
        inside = in_intervals(sites.pos, first[keep], last[keep])
        matrix.fillable[sites.row[inside], column] = True


def mark_bed_fillable(
    matrix: CallMatrix,
    sites: SiteIndex,
    chrom: str,
    beds: Sequence[Intervals],
    out: np.ndarray,
) -> None:
    """Mark sites inside each sample's callable intervals on one chromosome."""
    for intervals, column in zip(beds, out, strict=True):
        if chrom in intervals:
            inside = in_intervals(sites.pos, *intervals[chrom])
            matrix.fillable[sites.row[inside], column] = True


@dataclass(frozen=True)
class FileFill:
    """One file's samples split by how absent calls are filled for them."""

    window: int
    window_columns: np.ndarray
    window_out: np.ndarray
    beds: list[Intervals]
    bed_out: np.ndarray


def file_fill(
    evidence: FillEvidence,
    samples: Sequence[str],
    columns: np.ndarray,
    out: np.ndarray,
) -> FileFill:
    """Split a file's samples into those with a callable BED and the rest."""
    has_bed = np.array([samples[o] in evidence.callable for o in out], bool)
    return FileFill(
        window=evidence.window,
        window_columns=columns[~has_bed],
        window_out=out[~has_bed],
        beds=[evidence.callable[samples[o]] for o in out[has_bed]],
        bed_out=out[has_bed],
    )


@dataclass
class FillTracker:
    """Marks a file's fillable calls as its records are read, a chromosome at a time.

    Only one chromosome's records are held at once, to bound memory on whole genomes.
    """

    matrix: CallMatrix
    index: dict[str, SiteIndex]
    fill: FileFill
    filters: VcfFilters
    found: UsableRecords | None = None

    def see(self, variant: Variant, chrom: str) -> None:
        """Note a record on an annotation chromosome."""
        if self.found is None or self.found.chrom != chrom:
            self.finish()
            self.found = UsableRecords(chrom)
        columns = self.fill.window_columns
        if columns.size:
            self.found.add(variant, usable_calls(variant, columns, self.filters))

    def finish(self) -> None:
        """Mark the fillable calls of the chromosome being read."""
        if self.found is not None:
            found, fill = self.found, self.fill
            sites = self.index[found.chrom]
            mark_window_fillable(
                self.matrix, sites, found, fill.window_out, fill.window
            )
            mark_bed_fillable(self.matrix, sites, found.chrom, fill.beds, fill.bed_out)
            self.found = None


def read_file(
    path: Path,
    index: dict[str, SiteIndex],
    samples: Sequence[str],
    filters: VcfFilters,
    matrix: CallMatrix,
    sources: Sources,
    evidence: FillEvidence | None = None,
) -> tuple[set[str], set[str]]:
    """Read one VCF/BCF/gVCF into the call matrix, marking fillable calls if asked.

    Returns the file's sample names and the annotation chromosomes it has records on.
    Stops at the first record on a chromosome another file in `sources` gave records
    on for one of the same requested samples.
    """
    chroms: set[str] = set()
    with closing(VCF(str(path), gts012=False, lazy=True, threads=2)) as vcf:
        names = set(vcf.samples)
        mapping = sample_columns(vcf.samples, samples)
        if not mapping:
            raise InputError(f"{path}: none of the requested samples are in this file")
        columns = np.fromiter(mapping.keys(), dtype=np.int64)
        out = np.fromiter(mapping.values(), dtype=np.int64)
        requested = [samples[i] for i in out.tolist()]
        usable = file_filters(vcf, filters)
        tracker = (
            FillTracker(
                matrix, index, file_fill(evidence, samples, columns, out), usable
            )
            if evidence
            else None
        )
        for variant in records(vcf, path, set(index)):
            matrix.report.records += 1
            chrom = bare_chrom(variant.CHROM)
            sites = index.get(chrom)
            if sites is None:
                continue
            if chrom not in chroms:
                claim_chromosome(sources, path, chrom, requested)
                chroms.add(chrom)
            read_record(variant, sites, columns, out, usable, matrix)
            if tracker:
                tracker.see(variant, chrom)
        if tracker:
            tracker.finish()
    return names, chroms


def unique_files(paths: Sequence[Path]) -> list[Path]:
    """`paths` without repeats of a file, warning about each repeat.

    Files are compared by resolved path; the path as first given is kept and opened.
    """
    kept: dict[Path, Path] = {}
    for path in paths:
        key = path.resolve()
        if key in kept:
            warnings.warn(
                f"{path} is the same file as {kept[key]}; reading it once",
                DuplicateVcfWarning,
                stacklevel=2,
            )
            continue
        kept[key] = path
    return list(kept.values())


def indexed_chroms(vcf: VCF, chroms: set[str]) -> frozenset[str]:
    """Bare names of `chroms` the file's index has records on.

    cyvcf2's `seqnames` lists the header's contigs whether or not they have records,
    so each contig is queried through the index, which costs one seek.
    """
    found: set[str] = set()
    with warnings.catch_warnings():
        # cyvcf2 warns about every region with no records.
        warnings.simplefilter("ignore", UserWarning)
        for name in vcf.seqnames:
            bare = bare_chrom(name)
            if bare in chroms and bare not in found and any(True for _ in vcf(name)):
                found.add(bare)
    return frozenset(found)


def vcf_headers(paths: Sequence[Path], chroms: set[str]) -> list[VcfHeader]:
    """Each file's samples and, if indexed, which of `chroms` it has records on.

    Each file is opened once.
    """
    headers: list[VcfHeader] = []
    for path in paths:
        with closing(VCF(str(path))) as vcf:
            found = indexed_chroms(vcf, chroms) if is_indexed(path) else None
            headers.append(VcfHeader(path, tuple(vcf.samples), found))
    return headers


def claim_chromosome(
    sources: Sources, path: Path, chrom: str, samples: Iterable[str]
) -> None:
    """Record `path` as the source of `samples`' calls on `chrom`.

    Stops if another file already gave one of them records there: each file's
    calls overwrite the earlier files' at the sites it has records at, so the
    calls would depend on the order of the files.
    """
    for sample in samples:
        first = sources.setdefault((sample, chrom), path)
        if first != path:
            raise InputError(
                f"sample {sample} has records on chromosome {chrom} in both {first} "
                f"and {path}; give each sample's calls on a chromosome in one VCF"
            )


def require_single_sources(
    headers: Sequence[VcfHeader], samples: Sequence[str], chroms: set[str]
) -> None:
    """Stop when two indexed files have records for one of `samples` on one of
    `chroms`, before any records are read.

    Unindexed files are checked as they are read (see `read_vcf`).
    """
    sources: Sources = {}
    wanted = set(samples)
    for header in headers:
        if header.chroms is None:
            continue
        requested = [name for name in header.samples if name in wanted]
        for chrom in sorted(header.chroms & chroms):
            claim_chromosome(sources, header.path, chrom, requested)


def to_allele_b(markers: Markers, alt: np.ndarray) -> np.ndarray:
    """Convert ALT allele counts to copies of allele B, keeping missing calls."""
    alt_is_b = (markers.frame["alt"] == markers.frame["allele_b"]).to_numpy()[:, None]
    return missing_unless(alt != MISSING, np.where(alt_is_b, alt, 2 - alt))


def read_fill_evidence(absent: AbsentFill, samples: Sequence[str]) -> FillEvidence:
    """Read the callable BEDs of `samples`, each file once."""
    unknown = sorted(set(absent.beds) - set(samples))
    if unknown:
        raise InputError(
            f"callable BEDs given for unknown samples: {', '.join(unknown)}"
        )
    read = {path: read_bed(path) for path in dict.fromkeys(absent.beds.values())}
    return FillEvidence(
        window=absent.window,
        callable={sample: read[path] for sample, path in absent.beds.items()},
    )


def fill_absent_as_ref(matrix: CallMatrix, samples: Sequence[str]) -> None:
    """Call homozygous reference wherever a sample is fillable but has no record.

    Calls already known to be unusable (a third allele or a spanning deletion) are
    left alone, so the counts are of calls that really end up as reference.
    """
    absent = matrix.fillable & ~matrix.seen & ~matrix.unusable
    matrix.alt[absent] = 0
    per_sample = absent.sum(axis=0)
    matrix.report.imputed_ref = int(per_sample.sum())
    matrix.report.imputed_ref_per_sample = dict(
        zip(samples, per_sample.tolist(), strict=True)
    )


def mask_unusable_calls(matrix: CallMatrix) -> None:
    """Set calls of samples carrying a third allele or a spanning deletion missing."""
    matrix.alt[matrix.unusable] = MISSING


def read_vcf(
    paths: Sequence[Path],
    markers: Markers,
    samples: Sequence[str],
    sample_ids: tuple[tuple[str, str], ...],
    filters: VcfFilters | None = None,
    absent: AbsentFill | None = None,
) -> tuple[Genotypes, VcfReport]:
    """Genotypes at every annotation site for `samples`, merged across `paths`.

    Output columns follow `samples`. A site no file has a record at for a sample is
    missing, unless `absent` is given, which calls it homozygous reference where
    there is evidence the sample was callable (only safe for joint-called VCFs that
    omit sites where every sample is reference; see `AbsentFill`). A sample carrying
    a deletion that spans the site is missing there either way.

    A file given more than once is read once, with a warning. Each requested sample's
    records on a chromosome must come from one file: files split by chromosome are
    fine, but a sample with records on the same chromosome in two files (a joint VCF
    and its gVCF, say) is an error, raised as soon as the second file's first record
    there is read. `require_single_sources` makes the same check on indexed files
    before any records are read.
    """
    filters = filters or VcfFilters()
    paths = unique_files(paths)
    if (duplicate := markers.duplicate_id()) is not None:
        raise InputError(f"annotation IDs must be unique to read a VCF: {duplicate}")
    evidence = read_fill_evidence(absent, samples) if absent else None
    matrix = empty_matrix(markers.frame.height, len(samples))
    index = site_index(markers)
    found: set[str] = set()
    chroms: set[str] = set()
    sources: Sources = {}
    for path in paths:
        names, seen_chroms = read_file(
            path, index, samples, filters, matrix, sources, evidence
        )
        found |= names
        chroms |= seen_chroms
        if evidence and len(names) > COHORT_SAMPLES:
            matrix.report.cohort_files.append(str(path))
    missing = [s for s in samples if s not in found]
    if missing:
        raise InputError(f"samples not in any VCF: {', '.join(missing)}")
    matrix.report.uncovered_chromosomes = [c for c in index if c not in chroms]
    if evidence:
        fill_absent_as_ref(matrix, samples)
    mask_unusable_calls(matrix)
    genotypes = Genotypes(
        marker_ids=markers.frame["id"],
        sample_ids=sample_ids,
        calls=to_allele_b(markers, matrix.alt),
    )
    return genotypes, matrix.report
