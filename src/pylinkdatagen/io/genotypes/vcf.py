"""Read genotypes at annotation sites from VCF, BCF and gVCF files.

Any number of files are merged by sample. Calls are looked up by chromosome and
position (a `chr` prefix is ignored) and must match the site's REF base; the count
of the site's ALT allele is taken from each sample's GT, and samples carrying any
other allele are missing. gVCF reference blocks (`INFO/END`) give homozygous
reference calls at every annotation site they cover, which is how sites where the
whole family matches the reference get genotyped. Haploid calls (male chrX) count
as homozygous. Per-sample depth and genotype quality filters set only that sample
missing.
"""

import dataclasses
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import polars as pl
from cyvcf2 import VCF

from pylinkdatagen.errors import InputError
from pylinkdatagen.model import MISSING, Genotypes, Markers

REF_ONLY_ALTS = frozenset({"<NON_REF>", "<*>", "*", "."})
"""ALT entries that carry no alternative base: gVCF and all-sites placeholders."""
PASSING_FILTERS = frozenset({"RefCall"})
"""Non-PASS FILTER values that still mean a valid call (DeepVariant hom-ref)."""
HAPLOID_PAD = -2
"""cyvcf2's marker for the absent second allele of a haploid call."""


@dataclass(frozen=True)
class VcfFilters:
    """Per-call and per-record quality thresholds."""

    min_dp: int = 10
    min_gq: int = 20
    pass_only: bool = True


@dataclass
class VcfReport:
    """Counts gathered while reading VCF files."""

    records: int = 0
    failed_filter: int = 0
    ref_mismatch: int = 0
    other_allele_records: int = 0
    other_allele_calls: int = 0
    sites_called: int = 0
    block_sites: int = 0
    failed_calls: int = 0


@dataclass(frozen=True)
class SiteIndex:
    """Annotation sites on one chromosome, sorted by position."""

    pos: np.ndarray
    ref: np.ndarray
    alt: np.ndarray
    row: np.ndarray


@dataclass
class CallMatrix:
    """ALT allele counts being filled in, sites by samples, and which were seen.

    `other` marks samples carrying an allele that is neither the site's REF nor its
    ALT (from another record at the same position); those calls end up missing.
    """

    alt: np.ndarray
    seen: np.ndarray
    other: np.ndarray
    report: VcfReport = field(default_factory=VcfReport)


def bare_chrom(chrom: str) -> str:
    """Chromosome name without a `chr` prefix."""
    return chrom.removeprefix("chr")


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


def sample_columns(vcf_samples: Sequence[str], wanted: Sequence[str]) -> dict[int, int]:
    """Map each wanted sample found in a file to (file column -> output column)."""
    position = {name: i for i, name in enumerate(vcf_samples)}
    return {position[name]: out for out, name in enumerate(wanted) if name in position}


def alt_copies(gt: np.ndarray, alt_index: int) -> np.ndarray:
    """Copies of allele `alt_index` per sample; missing for no-calls and other alleles.

    `gt` is cyvcf2's genotype array (samples by alleles, phase flag dropped).
    """
    first = gt[:, 0]
    second = np.where(gt[:, 1] == HAPLOID_PAD, first, gt[:, 1])
    alleles = np.stack([first, second], axis=1)
    usable = ((alleles == 0) | (alleles == alt_index)).all(axis=1)
    counts = (alleles == alt_index).sum(axis=1).astype(np.int8)
    return np.where(usable, counts, MISSING).astype(np.int8)


def passing_calls(variant, columns: np.ndarray, filters: VcfFilters) -> np.ndarray:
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


def record_passes(variant, filters: VcfFilters) -> bool:
    """Whether the record's FILTER allows its calls to be used."""
    status = variant.FILTER
    return not filters.pass_only or status is None or status in PASSING_FILTERS


def covered_sites(sites: SiteIndex, start: int, end: int) -> slice:
    """Index range of annotation sites with start <= pos <= end."""
    lo = int(np.searchsorted(sites.pos, start, side="left"))
    hi = int(np.searchsorted(sites.pos, end, side="right"))
    return slice(lo, hi)


def is_ref_only(variant) -> bool:
    """Whether a record has no alternative base (gVCF block or all-sites ref call)."""
    return all(alt in REF_ONLY_ALTS for alt in variant.ALT) or not variant.ALT


def store(
    matrix: CallMatrix, rows: np.ndarray, out: np.ndarray, calls: np.ndarray
) -> None:
    """Write calls for the given annotation rows and output sample columns."""
    matrix.alt[np.ix_(rows, out)] = calls
    matrix.seen[np.ix_(rows, out)] = True


def mark_other_alleles(
    matrix: CallMatrix, row: int, out: np.ndarray, gt: np.ndarray
) -> None:
    """Flag samples carrying a non-reference allele of a record without the site's ALT.

    Such a record (a split multiallelic site, say) says nothing about the site's
    ALT allele, so it never writes calls; its carriers are set missing at the end.
    """
    carriers = (gt > 0).any(axis=1)
    matrix.other[row, out] |= carriers


def read_record(
    variant,
    sites: SiteIndex,
    columns: np.ndarray,
    out: np.ndarray,
    filters: VcfFilters,
    matrix: CallMatrix,
) -> None:
    """Fill in calls from one record at the annotation sites it covers."""
    report = matrix.report
    end = variant.end if is_ref_only(variant) else variant.POS
    span = covered_sites(sites, variant.POS, end)
    if span.start == span.stop:
        return
    if not record_passes(variant, filters):
        report.failed_filter += 1
        matrix.seen[np.ix_(sites.row[span], out)] = True  # observed, so never absent
        return
    gt = variant.genotype.array()[columns, :2]
    passing = passing_calls(variant, columns, filters)
    if is_ref_only(variant):
        calls = np.where(passing, alt_copies(gt, alt_index=-99), MISSING).astype(
            np.int8
        )
        rows = sites.row[span]
        store(matrix, rows, out, np.broadcast_to(calls, (rows.size, calls.size)))
        report.block_sites += rows.size
        return
    if len(variant.REF) != 1:
        return
    i = span.start
    if variant.REF != sites.ref[i]:
        report.ref_mismatch += 1
        return
    if sites.alt[i] not in variant.ALT:
        mark_other_alleles(matrix, sites.row[i], out, gt)
        report.other_allele_records += 1
        return
    alt_index = variant.ALT.index(sites.alt[i]) + 1
    calls = np.where(passing, alt_copies(gt, alt_index), MISSING).astype(np.int8)
    report.failed_calls += int((~passing).sum())
    store(matrix, sites.row[i : i + 1], out, calls[None, :])
    report.sites_called += 1


def read_file(
    path: Path,
    index: dict[str, SiteIndex],
    samples: Sequence[str],
    filters: VcfFilters,
    matrix: CallMatrix,
) -> None:
    """Read one VCF/BCF/gVCF into the call matrix."""
    vcf = VCF(str(path), gts012=False, lazy=True, threads=2)
    mapping = sample_columns(vcf.samples, samples)
    if not mapping:
        raise InputError(f"{path}: none of the requested samples are in this file")
    columns = np.fromiter(mapping.keys(), dtype=np.int64)
    out = np.fromiter(mapping.values(), dtype=np.int64)
    filters = file_filters(vcf, filters)
    for variant in vcf:
        matrix.report.records += 1
        sites = index.get(bare_chrom(variant.CHROM))
        if sites is not None:
            read_record(variant, sites, columns, out, filters, matrix)
    vcf.close()


def to_allele_b(markers: Markers, alt: np.ndarray) -> np.ndarray:
    """Convert ALT allele counts to copies of allele B, keeping missing calls."""
    alt_is_b = (markers.frame["alt"] == markers.frame["allele_b"]).to_numpy()[:, None]
    b = np.where(alt_is_b, alt, 2 - alt)
    return np.where(alt == MISSING, MISSING, b).astype(np.int8)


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
    unless `absent_as_ref`, which calls it homozygous reference (only safe for
    joint-called VCFs that omit sites where every sample is reference).
    """
    filters = filters or VcfFilters()
    if markers.frame["id"].is_duplicated().any():
        raise InputError("annotation IDs must be unique to read a VCF")
    shape = (markers.frame.height, len(samples))
    matrix = CallMatrix(
        alt=np.full(shape, MISSING, np.int8),
        seen=np.zeros(shape, bool),
        other=np.zeros(shape, bool),
    )
    index = site_index(markers)
    found: set[str] = set()
    for path in paths:
        read_file(path, index, samples, filters, matrix)
        found.update(VCF(str(path)).samples)
    absent = [s for s in samples if s not in found]
    if absent:
        raise InputError(f"samples not in any VCF: {', '.join(absent)}")
    if absent_as_ref:
        matrix.alt[~matrix.seen] = 0
    matrix.report.other_allele_calls = int(matrix.other.sum())
    matrix.alt[matrix.other] = MISSING
    genotypes = Genotypes(
        marker_ids=markers.frame["id"].to_numpy(),
        sample_ids=sample_ids,
        calls=to_allele_b(markers, matrix.alt),
    )
    return genotypes, matrix.report


def sites_with_calls(genotypes: Genotypes) -> np.ndarray:
    """Rows where at least one sample has a call."""
    return (genotypes.calls != MISSING).any(axis=1)


def drop_uncalled(markers: Markers, genotypes: Genotypes) -> tuple[Markers, Genotypes]:
    """Keep only annotation sites called in at least one sample."""
    keep = sites_with_calls(genotypes)
    frame = markers.frame.filter(pl.Series(keep))
    return (
        Markers(frame=frame, format=markers.format, freq_allele=markers.freq_allele),
        Genotypes(
            marker_ids=genotypes.marker_ids[keep],
            sample_ids=genotypes.sample_ids,
            calls=genotypes.calls[keep],
        ),
    )
