"""Read genotypes at annotation sites from VCF, BCF and gVCF files.

Any number of files are merged by sample, as long as no two have records for one
sample at one site. Calls are looked up by chromosome and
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

import gzip
import os
import warnings
from collections.abc import Iterator, Sequence
from contextlib import ExitStack, closing
from dataclasses import dataclass, field, replace
from enum import Enum, auto
from pathlib import Path

import numpy as np
from cyvcf2 import VCF, Variant

from pylinkdatagen.chromosomes import bare_chrom, canonical_build, contig_build
from pylinkdatagen.errors import InputError, LinkdatagenWarning
from pylinkdatagen.io.bed import Intervals, in_intervals, read_bed
from pylinkdatagen.model import MISSING, Genotypes, Markers
from pylinkdatagen.options import MAX_REF_MISMATCH

REF_ONLY_ALTS = frozenset({"<NON_REF>", "<*>", "*", "."})
"""ALT entries that carry no alternative base: gVCF and all-sites placeholders."""
GVCF_ALTS = frozenset({"<NON_REF>", "<*>"})
"""Reference-only ALTs that only a gVCF writes (a lone `*` can be in any VCF).

Header lines such as `##GVCFBlock` or `##ALT=<ID=NON_REF>` do not mark a gVCF:
joint-called variant-only VCFs from GATK and every `bcftools call` file keep them.
"""
SYMBOLIC_DELETIONS = ("<DEL", "<CN0>")
"""Prefixes of symbolic ALT alleles that remove the reference bases they span."""
PASSING_FILTERS = frozenset({"RefCall"})
"""Non-PASS FILTER values that still mean a valid call (DeepVariant hom-ref)."""
DEPTH_FIELDS = ("DP", "MIN_DP")
"""FORMAT fields `--min-dp` tests, in order of preference within a record."""
HAPLOID_PAD = -2
"""cyvcf2's marker for the absent second allele of a haploid call."""
INDEX_SUFFIXES = (".csi", ".tbi")
"""Index suffixes in the order htslib tries them."""
UNKNOWN_GT = 2
"""cyvcf2's `gt_types` code for a missing genotype (with `gts012=False`)."""
COHORT_SAMPLES = 100
"""Above this many samples, a file's absent sites are mostly coverage gaps."""
MIN_REF_COMPARED = 1_000
"""SNP and one-base reference records compared before the REF limit applies."""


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
    """Per-call and per-record quality thresholds, and the REF mismatch limit.

    `max_ref_mismatch` is the largest fraction of records at annotation sites whose
    REF base may differ from the annotation (see `check_ref_mismatch`).
    """

    min_dp: int = 10
    min_gq: int = 20
    pass_only: bool = True
    max_ref_mismatch: float = MAX_REF_MISMATCH


@dataclass
class VcfReport:
    """Counts gathered while reading VCF files.

    `other_allele_calls` and `deleted_calls` count distinct calls set missing; a
    call flagged both ways is counted under the record read first.
    """

    records: int = 0
    failed_filter: int = 0
    ref_mismatch: int = 0
    ref_only_matched: int = 0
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
    unknown_build_files: list[str] = field(default_factory=list)
    """Files whose build could not be checked: no contig lengths, or no known match."""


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
    filled in. `source` holds the index of the file whose records spoke for each call
    (-1 for none yet), and `file` the index of the file being read. `snp_stored` marks
    calls a SNP record stored, which a reference-only record must not replace.
    """

    alt: np.ndarray
    seen: np.ndarray
    unusable: np.ndarray
    fillable: np.ndarray
    source: np.ndarray
    snp_stored: np.ndarray
    file: int = 0
    report: VcfReport = field(default_factory=VcfReport)


class SourceClash(Exception):
    """A file has a record for a call that an earlier file already spoke for."""

    def __init__(self, row: int, column: int, first: int, second: int) -> None:
        super().__init__(row, column, first, second)
        self.row = row
        self.column = column
        self.first = first
        self.second = second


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


def empty_matrix(sites: int, samples: int, files: int = 1) -> CallMatrix:
    """A call matrix for reading `files` files, every call missing, nothing observed."""
    shape = (sites, samples)
    return CallMatrix(
        alt=np.full(shape, MISSING, np.int8),
        seen=np.zeros(shape, bool),
        unusable=np.zeros(shape, bool),
        fillable=np.zeros(shape, bool),
        snp_stored=np.zeros(shape, bool),
        source=np.full(
            shape, -1, np.int8 if files <= np.iinfo(np.int8).max else np.int32
        ),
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
    if filters.min_dp > 0 and (depth := call_depth(variant)) is not None:
        # A missing depth reads as a large negative number, so it fails.
        keep &= depth[columns, 0] >= filters.min_dp
    if filters.min_gq > 0 and (quality := variant.format("GQ")) is not None:
        keep &= quality[columns, 0] >= filters.min_gq
    return keep


def call_depth(variant: Variant) -> np.ndarray | None:
    """Per-sample depth: each sample's DP, else its gVCF block MIN_DP.

    A merged gVCF record can hold DP for one sample and only MIN_DP for another,
    so the fallback is per sample. A sample with neither keeps a missing value.
    """
    depth, min_depth = (declared_format(variant, name) for name in DEPTH_FIELDS)
    if depth is None or min_depth is None:
        return depth if depth is not None else min_depth
    return np.where(depth < 0, min_depth, depth)


def declared_format(variant: Variant, name: str) -> np.ndarray | None:
    """A FORMAT field's values, or None when the record or header lacks it."""
    try:
        return variant.format(name)
    except KeyError:  # not declared in the header
        return None


def format_fields(vcf: VCF) -> set[str]:
    """FORMAT fields declared in a VCF header."""
    return {h["ID"] for h in vcf.header_iter() if h["HeaderType"] == "FORMAT"}


def file_filters(vcf: VCF, filters: VcfFilters) -> VcfFilters:
    """The filters usable on one file: thresholds on undeclared fields are dropped."""
    declared = format_fields(vcf)
    return replace(
        filters,
        min_dp=filters.min_dp if declared & set(DEPTH_FIELDS) else 0,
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
    cells = np.ix_(rows, out)
    claim_calls(matrix, cells)
    matrix.seen[cells] = True


def claim_calls(matrix: CallMatrix, cells: tuple[np.ndarray, ...]) -> None:
    """Record the file being read as the source of these calls.

    Raises `SourceClash` if an earlier file already spoke for one of them: a later
    file's call would replace the earlier one, so the calls would depend on the
    order of the files.
    """
    source = matrix.source[cells]
    clash = (source >= 0) & (source != matrix.file)
    if clash.any():
        i, j = np.argwhere(clash)[0]
        raise SourceClash(
            int(cells[0][i, 0]), int(cells[1][0, j]), int(source[i, j]), matrix.file
        )
    matrix.source[cells] = matrix.file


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


def is_single_base_ref_record(variant: Variant) -> bool:
    """Whether a record is one base with no ALT or only `*`, not a gVCF block."""
    return (
        all(alt == "*" for alt in variant.ALT)
        and len(variant.REF) == 1
        and not is_gvcf_record(variant)
    )


def ref_only_calls(
    ref: str,
    matrix: CallMatrix,
    sites: SiteIndex,
    i: int,
    out: np.ndarray,
    gt: np.ndarray,
    passing: np.ndarray,
) -> None:
    """Reference calls at site `i` from a one-base record with no ALT, if REF fits.

    A REF base that differs from the annotation counts in `ref_mismatch` and gives no
    call, as at a SNP record (see `site_calls`). A call a SNP record of the file already
    stored at the site is kept, in either record order, unless the sample carries a
    non-reference allele in this record (a `*`): that call is missing, as at a record
    with another ALT allele.
    """
    if ref.upper() != sites.ref[i]:
        matrix.report.ref_mismatch += 1
        mark_seen(matrix, sites.row[i : i + 1], out)
        return
    matrix.report.ref_only_matched += 1
    rows = sites.row[i : i + 1]
    cells = np.ix_(rows, out)
    calls = missing_unless(passing, ref_copies(gt))
    matrix.report.other_allele_calls += flag_unusable(matrix, rows, out, carriers(gt))
    keep = ~matrix.snp_stored[cells]
    matrix.alt[cells] = np.where(keep, calls[None, :], matrix.alt[cells])
    mark_seen(matrix, rows, out)
    matrix.report.block_sites += 1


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
    """Calls at annotation site `i` from a record at its position.

    Bases are compared upper-cased, as soft-masked references give lowercase ones.
    """
    report = matrix.report
    row = sites.row[i : i + 1]
    if ref.upper() != sites.ref[i]:
        report.ref_mismatch += 1
        mark_seen(matrix, row, out)
        return
    alts = [alt.upper() for alt in alts]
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
    matrix.snp_stored[np.ix_(row, out)] = True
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
        case RecordKind.BLOCK if is_single_base_ref_record(variant):
            for i in range(span.start, span.stop):
                ref_only_calls(ref, matrix, sites, i, out, gt, passing)
        case RecordKind.BLOCK:
            ref_block_calls(matrix, sites, span, out, gt, passing)
        case RecordKind.SITE if at_site:
            for i in range(span.start, span.stop):
                site_calls(ref, alts, matrix, sites, i, out, gt, passing)


def is_indexed(path: Path) -> bool:
    """Whether a tabix or CSI index sits next to the file."""
    return any(Path(f"{path}{suffix}").exists() for suffix in INDEX_SUFFIXES)


def is_gvcf_record(variant: Variant) -> bool:
    """Whether a record only a gVCF writes: a `<NON_REF>` or `<*>` ALT, or a block.

    A block is a reference-only record whose `INFO/END` passes its position, as in
    Strelka2 genome VCFs and gVCFs trimmed with `bcftools view -a` (ALT `.`).
    """
    alts = variant.ALT
    if not GVCF_ALTS.isdisjoint(alts):
        return True
    return (
        classify_record(variant.REF, alts) is RecordKind.BLOCK
        and variant.INFO.get("END") is not None
        and variant.end > variant.POS
    )


def gvcf_error(path: Path) -> InputError:
    """The error for a gVCF read with `--absent-as-ref`."""
    return InputError(
        f"{path}: this is a gVCF (a record has a <NON_REF> or <*> ALT, or is a "
        "reference block with INFO/END), so --absent-as-ref cannot be used with it. "
        "A gap between gVCF records means no coverage, so it cannot be filled as "
        "reference. Run without --absent-as-ref, which reads the reference blocks."
    )


def index_advice(path: Path) -> str:
    """How to make a new index for `path`, as a BCF or a bgzipped VCF."""
    if path.suffix == ".bcf":
        return f"`bcftools index -f {path}`"
    return (
        f"delete its old .tbi and .csi files, then `tabix -f -p vcf {path}` "
        f"(or `bcftools index -f -t {path}` for a .tbi index)"
    )


def index_error(path: Path, detail: str) -> InputError:
    """The error for an index that does not belong to its file or cannot be read.

    These checks cannot catch every wrong index; after any change to a VCF, index it
    again.
    """
    return InputError(
        f"{path}: {detail}. Index the file again ({index_advice(path)}) and rerun"
    )


def loaded_index(path: Path) -> Path | None:
    """The index htslib loads for `path`: `.csi` if present, else `.tbi`."""
    for suffix in INDEX_SUFFIXES:
        index = Path(f"{path}{suffix}")
        if index.exists():
            return index
    return None


def warn_if_index_older(path: Path) -> None:
    """Warn when the index htslib loads is older than its file.

    This often means the file was rewritten and the index is stale, but a correct
    index can be older too (a download that fetched it first), and a stale index can
    be newer, so it is a warning only. `records` makes the checks that stop the run.
    """
    index = loaded_index(path)
    if index is None or not path.is_file():
        return
    if index.stat().st_mtime_ns < path.stat().st_mtime_ns:
        warnings.warn(
            f"{path}: its index {index.name} is older than the file. If the file "
            "was rewritten, the index may not belong to it; index it again "
            f"({index_advice(path)})",
            LinkdatagenWarning,
            stacklevel=2,
        )


def index_contigs(index: Path) -> set[str] | None:
    """Contig names an index lists (as in the file's records), or None if unread.

    Reads the name block of a tabix index, or of a CSI index that carries one (a
    CSI index of a BCF does not). This is written by hand because no dependency of
    the project, cyvcf2 included, gives the names an index lists, and one check does
    not justify another dependency such as pysam.
    """
    try:
        with gzip.open(index, "rb") as handle:
            magic = handle.read(4)
            if magic == b"TBI\x01":
                handle.read(4)
            elif magic == b"CSI\x01":
                head = handle.read(12)
                if int.from_bytes(head[8:12], "little") < 28:
                    return None
            else:
                return None
            handle.read(24)
            length = int.from_bytes(handle.read(4), "little")
            names = handle.read(length).decode().split("\0")
    except (OSError, EOFError, ValueError):
        return None
    return {name for name in names if name}


def first_record(path: Path) -> tuple[str, int, str] | None:
    """The chromosome, position and REF of the file's first record, read without
    its index; None for a file with no record."""
    with closing(open_vcf(path)) as plain:
        variant = next(iter(plain), None)
        return None if variant is None else (variant.CHROM, variant.POS, variant.REF)


def check_index_gives_first_record(vcf: VCF, path: Path) -> None:
    """Stop unless the index returns the file's first record, as a right one does.

    The first record read from the start of the file must also be the first one the
    index returns on its contig. This needs no knowledge of the index format, so it
    covers VCF and BCF with a `.tbi` or `.csi` index. A file with no record passes.
    """
    first = first_record(path)
    if first is None:
        return
    chrom, pos, ref = first
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            found = next(iter(vcf(chrom)), None)
            seen = None if found is None else (found.POS, found.REF)
    except AssertionError as error:
        raise index_error(path, "its index cannot be loaded") from error
    except Exception as error:
        raise index_error(
            path, f"reading {chrom} through its index failed ({error})"
        ) from error
    if seen != (pos, ref):
        raise index_error(
            path,
            f"its index does not give the file's first record ({chrom}:{pos}), so "
            "it probably does not belong to the file",
        )


def indexed_records(vcf: VCF, path: Path, name: str) -> Iterator[Variant]:
    """The records of one whole contig of an indexed file.

    cyvcf2 raises AssertionError for an index it cannot load, which stops the run as
    an index error. Any other failure is reported as a failed read of the file.
    """
    try:
        yield from vcf(name)
    except AssertionError as error:
        raise index_error(path, "its index cannot be loaded") from error
    except Exception as error:
        raise InputError(
            f"{path}: reading {name} failed ({error}). A wrong index can be the "
            "cause, so try indexing the file again first"
        ) from error


def requested_contigs(vcf: VCF, chroms: set[str], listed: set[str] | None) -> list[str]:
    """Contigs to fetch: annotation chromosomes the index lists, if it is known.

    The names come from the header, or from the index when the header has no contig
    lines. Contigs the index does not list are not fetched, as they hold no record.
    """
    names = list(vcf.seqnames) or sorted(listed or ())
    return [
        name
        for name in names
        if bare_chrom(name) in chroms and (listed is None or name in listed)
    ]


def contig_records(
    vcf: VCF, path: Path, names: Sequence[str], listed: set[str] | None
) -> Iterator[Variant]:
    """The records of each contig; a contig the index lists must give a record."""
    for name in names:
        count = 0
        for variant in indexed_records(vcf, path, name):
            count += 1
            yield variant
        if listed is not None and name in listed and count == 0:
            raise index_error(
                path,
                f"its index lists {name} but the file has no record there, so it "
                "probably does not belong to the file",
            )


def records(vcf: VCF, path: Path, chroms: set[str]) -> Iterator[Variant]:
    """The file's records, only on annotation chromosomes when the file is indexed.

    An indexed file is checked first: its index must return the file's first record
    (see `check_index_gives_first_record`), and each requested contig that the index
    lists must give a record (see `contig_records`). A file with a header with no
    contig lines and an index with no names is read in full, from a new handle.
    """
    if not is_indexed(path):
        yield from vcf
        return
    check_index_gives_first_record(vcf, path)
    index = loaded_index(path)
    listed = index_contigs(index) if index else None
    if not vcf.seqnames and not listed:
        with closing(open_vcf(path)) as plain:
            yield from plain
        return
    yield from contig_records(vcf, path, requested_contigs(vcf, chroms, listed), listed)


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


def open_vcf(path: Path) -> VCF:
    """Open one VCF/BCF/gVCF for reading. A stream can only be opened this once.

    Raises InputError, naming the file, when the file cannot be opened or its header
    cannot be read. cyvcf2 raises an OSError for a file of another format and a plain
    Exception for a header that is cut short, so every failure of the open counts.
    """
    try:
        return VCF(str(path), gts012=False, lazy=True, threads=2)
    except Exception as error:
        raise InputError(f"{path} is not a readable VCF or BCF file") from error


def is_stream(path: Path) -> bool:
    """Whether `path` must be opened only once: not a regular file, or under `/dev/`.

    `/dev/stdin` and `/dev/fd/N` can point at a regular file, but a second open of
    them shares the first one's offset on some systems, so they count as streams.
    """
    spellings = (Path(os.path.abspath(path)), path.resolve())
    under_dev = any(p.parts[:2] == ("/", "dev") for p in spellings)
    return under_dev or not path.is_file()


def peek_vcfs(
    paths: Sequence[Path], stack: ExitStack
) -> tuple[set[str], list[VCF | None]]:
    """Every sample name in the files' headers, and the handles that must be kept.

    A regular file is opened to read its header and closed again, so one file at a
    time is open; its handle is `None` and `read_vcf` reopens it. A stream (see
    `is_stream`) can be opened only once, so its handle stays open until `stack`
    closes.
    """
    names: set[str] = set()
    handles: list[VCF | None] = []
    for path in paths:
        if not is_stream(path):
            with closing(open_vcf(path)) as vcf:
                names.update(vcf.samples)
            handles.append(None)
        else:
            kept = stack.enter_context(closing(open_vcf(path)))
            names.update(kept.samples)
            handles.append(kept)
    return names, handles


def read_file(
    path: Path,
    vcf: VCF,
    index: dict[str, SiteIndex],
    samples: Sequence[str],
    filters: VcfFilters,
    matrix: CallMatrix,
    evidence: FillEvidence | None = None,
    build: str | None = None,
) -> tuple[set[str], set[str]]:
    """Read an open VCF/BCF/gVCF into the call matrix, marking fillable calls if asked.

    `vcf` is the handle the records are read from; a stream is opened only once (see
    `peek_vcfs`), so the file may be a stream. The caller closes it. `path` names the
    file in messages and locates its index. The header is checked against the
    annotation's `build` before records are read (see `check_build`), and reading
    stops once its REF mismatches pass the limit (see `RefGuard`). Returns the file's
    sample names and the annotation chromosomes it has records on.
    """
    chroms: set[str] = set()
    check_build(vcf, path, build, matrix.report)
    guard = RefGuard.start_at(path, matrix.report, filters.max_ref_mismatch)
    names = set(vcf.samples)
    mapping = sample_columns(vcf.samples, samples)
    if not mapping:
        raise InputError(f"{path}: none of the requested samples are in this file")
    columns = np.fromiter(mapping.keys(), dtype=np.int64)
    out = np.fromiter(mapping.values(), dtype=np.int64)
    usable = file_filters(vcf, filters)
    tracker = (
        FillTracker(matrix, index, file_fill(evidence, samples, columns, out), usable)
        if evidence
        else None
    )
    for variant in records(vcf, path, set(index)):
        matrix.report.records += 1
        chrom = bare_chrom(variant.CHROM)
        sites = index.get(chrom)
        if sites is None:
            continue
        if evidence and is_gvcf_record(variant):
            raise gvcf_error(path)
        chroms.add(chrom)
        read_record(variant, sites, columns, out, usable, matrix)
        guard.see()
        if tracker:
            tracker.see(variant, chrom)
    guard.check()
    if tracker:
        tracker.finish()
    return names, chroms


def unique_files(
    paths: Sequence[Path],
) -> tuple[list[Path], list[tuple[Path, Path]]]:
    """`paths` split into the first mention of each file and the repeats.

    Files are compared by resolved path, so a symlink or a `..` path to a file
    already given is a repeat. Each repeat comes with the path it repeats; paths
    are returned as given.
    """
    first: dict[Path, Path] = {}
    repeats: list[tuple[Path, Path]] = []
    for path in paths:
        key = path.resolve()
        if key in first:
            repeats.append((path, first[key]))
        else:
            first[key] = path
    return list(first.values()), repeats


def contig_lengths(vcf: VCF) -> dict[str, int]:
    """Declared `##contig` lengths by bare chromosome name; empty when none are."""
    try:
        lengths = vcf.seqlens
    except AttributeError:
        # cyvcf2 raises when the header declares no contig lengths at all.
        return {}
    return {
        bare_chrom(name): length
        for name, length in zip(vcf.seqnames, lengths, strict=True)
        if length > 0
    }


def require_build(path: Path, found: str | None, expected: str) -> None:
    """Stop when a file's contig lengths match another build than the annotation's."""
    if found is not None and found != expected:
        raise InputError(
            f"{path}: its contig lengths match {found}, but the annotation is "
            f"{expected}; use VCFs and an annotation on the same build"
        )


def check_build(vcf: VCF, path: Path, build: str | None, report: VcfReport) -> None:
    """Check an open file's contig lengths against the annotation's known `build`.

    A file whose lengths match another build stops the run. One without contig
    lengths, or whose lengths match no known build, cannot be checked and is noted in
    `report.unknown_build_files`. Nothing is checked when `build` is None.
    """
    if build is None:
        return
    found = contig_build(contig_lengths(vcf))
    require_build(path, found, build)
    if found is None:
        report.unknown_build_files.append(str(path))


class RefMismatchWarning(LinkdatagenWarning):
    """Many REF mismatches, but over too few records to stop the run."""


@dataclass(frozen=True)
class RefCounts:
    """Records at annotation sites whose REF was compared, and how many differed.

    The records compared are SNP records called at a site, those carrying another ALT
    (their REF matched), one-base records with no ALT whose REF matched, and every
    record whose REF differed.
    """

    compared: int
    mismatched: int

    @property
    def fraction(self) -> float:
        """Mismatches as a fraction of the records compared; zero when none were."""
        return self.mismatched / self.compared if self.compared else 0.0

    def since(self, start: "RefCounts") -> "RefCounts":
        """The counts added after `start` was taken."""
        return RefCounts(
            self.compared - start.compared, self.mismatched - start.mismatched
        )


def ref_counts(report: VcfReport) -> RefCounts:
    """The REF comparisons counted in a report so far."""
    compared = (
        report.sites_called
        + report.other_allele_records
        + report.ref_only_matched
        + report.ref_mismatch
    )
    return RefCounts(compared, report.ref_mismatch)


def ref_mismatch_message(
    counts: RefCounts, max_fraction: float, source: str, limit_note: str = ""
) -> str:
    """What to tell the user when too many REF bases differ in `source`.

    `limit_note` goes right after the limit, before the advice.
    """
    return (
        f"{source}: {counts.mismatched} of {counts.compared} SNP and one-base reference records at "
        f"annotation sites ({counts.fraction:.1%}) have a REF base differing from "
        f"the annotation, more than {max_fraction:.1%}{limit_note}. If the VCF was "
        "exported from PLINK, its REF base is usually wrong, and raising "
        "--max-ref-mismatch would give wrong calls; see the PLINK data page in the "
        "documentation. Otherwise check that the VCFs and the annotation are on the "
        "same build, or raise --max-ref-mismatch"
    )


def require_ref_match(counts: RefCounts, max_fraction: float, source: str) -> None:
    """Stop when, over at least `MIN_REF_COMPARED` records, too many REF bases differ.

    Many mismatches mean the VCFs and the annotation are on different builds. gVCF
    reference blocks carry no REF base to compare, so on the wrong build they would
    give plausible but wrong homozygous reference calls.
    """
    if counts.compared >= MIN_REF_COMPARED and counts.fraction > max_fraction:
        raise InputError(ref_mismatch_message(counts, max_fraction, source))


def check_ref_mismatch(report: VcfReport, max_fraction: float) -> None:
    """The REF mismatch check over all files once they are read.

    Below `MIN_REF_COMPARED` records the limit is not enforced; a fraction above it
    only warns.
    """
    counts = ref_counts(report)
    require_ref_match(counts, max_fraction, "the VCFs")
    if counts.fraction > max_fraction:
        note = f" (not enforced below {MIN_REF_COMPARED} records)"
        warnings.warn(
            ref_mismatch_message(counts, max_fraction, "the VCFs", note),
            RefMismatchWarning,
            stacklevel=2,
        )


@dataclass
class RefGuard:
    """Stops reading a file as soon as its own REF mismatches pass the limit.

    The fraction only rises when a mismatch is counted, so it is checked then, which
    keeps the cost per record to one comparison.
    """

    path: Path
    report: VcfReport
    max_fraction: float
    start: RefCounts
    seen: int

    @classmethod
    def start_at(cls, path: Path, report: VcfReport, max_fraction: float) -> "RefGuard":
        """A guard over the comparisons `report` gains from now on."""
        return cls(path, report, max_fraction, ref_counts(report), report.ref_mismatch)

    def see(self) -> None:
        """Check the file's counts if a mismatch was counted since the last call."""
        if self.report.ref_mismatch != self.seen:
            self.seen = self.report.ref_mismatch
            self.check()

    def check(self) -> None:
        """Stop when the file's counts so far pass the limit."""
        counts = ref_counts(self.report).since(self.start)
        require_ref_match(counts, self.max_fraction, str(self.path))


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


def clash_error(
    clash: SourceClash, markers: Markers, samples: Sequence[str], paths: Sequence[Path]
) -> InputError:
    """The error for a call two files have records for."""
    chrom = markers.frame["chrom"][clash.row]
    pos = markers.frame["pos"][clash.row]
    return InputError(
        f"sample {samples[clash.column]} has records at {chrom}:{pos} in both "
        f"{paths[clash.first]} and {paths[clash.second]}; give each sample's calls "
        "at a site in one VCF"
    )


def require_reference_alleles(markers: Markers) -> None:
    """Stop when the annotation has no REF alleles, as an array annotation has none."""
    frame = markers.frame
    if frame.is_empty():
        return
    missing = frame.height if "ref" not in frame.columns else frame["ref"].null_count()
    if missing == frame.height:
        raise InputError(
            "the annotation has no REF alleles, so VCF genotypes cannot be matched to "
            "it. Annotations converted from array chips (such as with `annot "
            "convert-legacy`) are for --finalreport input only."
        )
    if missing:
        raise InputError(
            f"{missing} of {frame.height} annotation markers have no REF allele, so "
            "VCF genotypes cannot be matched to them. Use an annotation with a REF "
            "allele at every marker."
        )


def read_vcf(
    paths: Sequence[Path],
    markers: Markers,
    samples: Sequence[str],
    sample_ids: tuple[tuple[str, str], ...],
    filters: VcfFilters | None = None,
    absent: AbsentFill | None = None,
    build: str | None = None,
    handles: Sequence[VCF | None] | None = None,
) -> tuple[Genotypes, VcfReport]:
    """Genotypes at every annotation site for `samples`, merged across `paths`.

    Output columns follow `samples`. A site no file has a record at for a sample is
    missing, unless `absent` is given, which calls it homozygous reference where
    there is evidence the sample was callable (only safe for joint-called VCFs that
    omit sites where every sample is reference; see `AbsentFill`). A sample carrying
    a deletion that spans the site is missing there either way.

    Each requested sample's calls at a site must come from one file: files holding
    different chromosomes or different blocks of a chromosome are merged, but a
    file with a record at a site (a call or a reference block over it) for a sample
    another file already had a record for there is an error, raised at that record.
    Give each file once (see `unique_files`).

    When `build` (the annotation's) is a known build, each file's contig lengths are
    checked against it just before the file's records are read (see `check_build`).
    A stream is opened once and a regular file twice (header, then records). An
    indexed file is opened once more for the first-record probe, and once more when
    the header and the index give no contig names.
    `handles` come from `peek_vcfs`: one per path, in
    order, either a stream already open or `None` for a file opened here. A handle
    is consumed by the read, so do not pass the same handles to `read_vcf` twice.
    Files opened here are closed as soon as they are read. A file stops the read
    once enough of its SNP and one-base reference records are compared and too many REF bases differ (see
    `RefGuard`).
    """
    filters = filters or VcfFilters()
    for path in paths:
        warn_if_index_older(path)
    if (duplicate := markers.duplicate_id()) is not None:
        raise InputError(f"annotation IDs must be unique to read a VCF: {duplicate}")
    require_reference_alleles(markers)
    expected = canonical_build(build) if build else None
    evidence = read_fill_evidence(absent, samples) if absent else None
    matrix = empty_matrix(markers.frame.height, len(samples), len(paths))
    index = site_index(markers)
    found: set[str] = set()
    chroms: set[str] = set()
    files = handles if handles is not None else [None] * len(paths)
    for number, (path, handle) in enumerate(zip(paths, files, strict=True)):
        matrix.file = number
        try:
            with ExitStack() as stack:
                vcf = (
                    handle
                    if handle is not None
                    else stack.enter_context(closing(open_vcf(path)))
                )
                names, seen_chroms = read_file(
                    path, vcf, index, samples, filters, matrix, evidence, expected
                )
        except SourceClash as clash:
            raise clash_error(clash, markers, samples, paths) from None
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
