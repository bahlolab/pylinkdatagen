"""Read an input file with the reader that `linkdatagen run` uses, and count it."""

import warnings
from collections.abc import Iterator, Sequence
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path

import polars as pl

from pylinkdatagen.chromosomes import AUTOSOMES_AND_X
from pylinkdatagen.errors import InputError
from pylinkdatagen.io import annotation as annotation_io
from pylinkdatagen.io import pedigree as ped_io
from pylinkdatagen.io.annotation import check_frequency_range, on_chromosomes
from pylinkdatagen.io.annotation_v2 import AnnotationHeader, read_annotation_v2
from pylinkdatagen.io.genotypes import illumina
from pylinkdatagen.io.genotypes import vcf as vcf_io
from pylinkdatagen.map_order import require_map_order
from pylinkdatagen.model import AnnotationFormat, Markers
from pylinkdatagen.run import pipeline as run_pipeline
from pylinkdatagen.run.finalreport import (
    alias_map,
    is_array_annotation,
    reject_bottom_strand,
)
from pylinkdatagen.run.samples import check_affection


@dataclass(frozen=True)
class PedigreeSummary:
    individuals: int
    families: int
    founders: int
    males: int
    females: int
    unknown_sex: int
    affected: int
    unaffected: int
    unknown_affection: int
    stem_problem: str | None


@dataclass(frozen=True)
class AnnotationSummary:
    format: AnnotationFormat
    markers: int
    chromosomes: tuple[str, ...]
    no_chromosome: int
    populations: tuple[str, ...]
    meta: dict[str, str]
    array: bool
    no_alt: int = 0
    notes: tuple[str, ...] = ()
    """Whether no marker has REF and ALT (version 2 only)."""


@dataclass(frozen=True)
class VcfFileSummary:
    path: Path
    samples: tuple[str, ...]
    indexed: bool
    first_record: tuple[str, int, str] | None
    warnings: tuple[str, ...] = ()


@dataclass(frozen=True)
class FinalReportSummary:
    path: Path
    samples: tuple[str, ...]


def check_pedigree(path: Path, header: ped_io.HeaderRule = "auto") -> PedigreeSummary:
    """Read and validate a pedigree as `run` does, then count its individuals."""
    frame = ped_io.read_pedigree(path, header)
    check_affection(frame)
    pedigree = ped_io.build_pedigree(frame)
    frame = pedigree.frame
    sex = frame["sex"].to_list()
    affection = frame["affection"].to_list()
    try:
        ped_io.check_output_stem(path)
        stem_problem = None
    except InputError as error:
        stem_problem = str(error)
    return PedigreeSummary(
        individuals=frame.height,
        families=frame["fid"].n_unique(),
        founders=int(((pedigree.father_idx < 0) & (pedigree.mother_idx < 0)).sum()),
        males=sex.count("1"),
        females=sex.count("2"),
        unknown_sex=frame.height - sex.count("1") - sex.count("2"),
        affected=affection.count("2"),
        unaffected=affection.count("1"),
        unknown_affection=frame.height - affection.count("1") - affection.count("2"),
        stem_problem=stem_problem,
    )


def check_annotation(path: Path) -> AnnotationSummary:
    """Read an annotation of any supported format, then apply the checks of `run`."""
    try:
        return summarise_annotation(path)
    except pl.exceptions.PolarsError as error:
        raise InputError(f"{path}: cannot read as an annotation: {error}") from error


def range_fault(frame: pl.DataFrame, pop: str) -> str:
    """Why the frequencies of `pop` on chromosomes 1 to 22 and X are not usable."""
    try:
        used = frame.select("chrom", pop).filter(pl.col("chrom").is_in(AUTOSOMES_AND_X))
        check_frequency_range(used, pop)
    except InputError as error:
        return str(error)
    return ""


def population_faults(
    markers: Markers,
    header: AnnotationHeader,
    path: Path,
    check_range: bool = False,
) -> dict[str, str]:
    """The reason each population cannot be used by a run, if any.

    The rows on chromosomes 1 to 22 and X outside the X PARs are cut out once, in
    the order of the output. Populations with the same pattern of missing frequencies
    share one test, so each test holds one small frame at a time.
    """
    frame = markers.frame
    keep = pl.col("chrom").is_in(AUTOSOMES_AND_X)
    if (frame["chrom"] == "X").any():
        keep = keep & ~run_pipeline.pseudoautosomal_mask(header.meta.get("build", ""))
    selected = frame.select(keep.alias("keep"))["keep"].fill_null(False)
    keys = frame.filter(selected).select("id", "chrom", "pos", "cm")
    faults: dict[str, str] = {}
    groups: list[tuple[pl.Series, list[str]]] = []
    for pop in header.populations:
        present = frame[pop].is_not_null().filter(selected)
        for mask, members in groups:
            if mask.equals(present):
                members.append(pop)
                break
        else:
            groups.append((present, [pop]))
    for present, members in groups:
        reason = group_fault(keys, present, path)
        faults |= dict.fromkeys(members, reason)
    if check_range:
        for pop in header.populations:
            faults[pop] = range_fault(frame, pop) or faults[pop]
    return {pop: reason for pop, reason in faults.items() if reason}


def group_fault(keys: pl.DataFrame, present: pl.Series, path: Path) -> str:
    """Why rows with a frequency cannot be used by a run, or an empty string."""
    rows = keys.filter(present)
    try:
        run_pipeline.require_markers(rows)
        require_map_order(rows, str(path))
    except InputError as error:
        return str(error)
    return ""


def check_vcf_annotation(
    markers: Markers, header: AnnotationHeader, path: Path
) -> tuple[str, ...]:
    """The stops of a `--vcf` run that need no pedigree or population choice.

    Returns a note for each population that a run could not use. Stops when none can.
    """
    if not header.populations:
        raise InputError("the annotation has no population frequencies")
    vcf_io.require_reference_alleles(markers)
    if (duplicate := markers.duplicate_id()) is not None:
        raise InputError(f"annotation IDs must be unique to read a VCF: {duplicate}")
    return unusable_populations(markers, header, path)


def check_array_annotation(
    markers: Markers, header: AnnotationHeader, path: Path
) -> tuple[str, ...]:
    """The stops of a `--finalreport` run that need no population choice.

    Returns a note for each population that a run could not use. Stops when none can.
    """
    if not header.populations:
        raise InputError("the annotation has no population frequencies")
    alias_map(markers.frame, path)
    used = on_chromosomes(markers.frame, AUTOSOMES_AND_X)
    reject_bottom_strand(path, used)
    return unusable_populations(markers, header, path, check_range=True)


def summarise_annotation(path: Path) -> AnnotationSummary:
    no_alt = 0
    notes: tuple[str, ...] = ()
    if annotation_io.sniff_format(path) is AnnotationFormat.LINKDATAGEN:
        markers, header = read_annotation_v2(path, text_populations=())
        meta, populations = header.meta, header.populations
        array = is_array_annotation(markers)
        if array:
            notes = check_array_annotation(markers, header, path)
        else:
            notes = check_vcf_annotation(markers, header, path)
            no_alt = markers.frame["alt"].null_count()
    else:
        markers, _ = annotation_io.read_annotation(path)
        meta, populations, array = {}, (), True
        if markers.frame.is_empty():
            raise InputError(f"{path}: no markers")
    frame = markers.frame
    chroms = frame["chrom"]
    return AnnotationSummary(
        format=markers.format,
        markers=frame.height,
        chromosomes=tuple(chroms.drop_nulls().unique(maintain_order=True).to_list()),
        no_chromosome=chroms.null_count(),
        populations=tuple(populations),
        meta=meta,
        array=array,
        no_alt=no_alt,
        notes=notes,
    )


def index_warnings(path: Path) -> tuple[str, ...]:
    """Check an index the way `run` does: its first record, and its age."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        with closing(vcf_io.open_vcf(path)) as vcf:
            vcf_io.check_index_gives_first_record(vcf, path)
        vcf_io.warn_if_index_older(path)
    return tuple(str(w.message) for w in caught)


def read_first_record(path: Path) -> tuple[str, int, str] | None:
    try:
        return vcf_io.first_record(path)
    except Exception as error:
        raise InputError(
            f"{path}: the first record cannot be read ({error})"
        ) from error


def check_vcfs(paths: Sequence[Path]) -> list[VcfFileSummary]:
    """Open each VCF or BCF; read its header, index and first record."""
    summaries: list[VcfFileSummary] = []
    for path in paths:
        with closing(vcf_io.open_vcf(path)) as vcf:
            samples = tuple(vcf.samples)
        stream = vcf_io.is_stream(path)
        indexed = vcf_io.is_indexed(path)
        summaries.append(
            VcfFileSummary(
                path=path,
                samples=samples,
                indexed=indexed,
                first_record=None if stream else read_first_record(path),
                warnings=index_warnings(path) if indexed and not stream else (),
            )
        )
    return summaries


def check_final_reports(spec: str) -> list[FinalReportSummary]:
    """Find the FinalReports named by `spec` and read the samples in each."""
    summaries: list[FinalReportSummary] = []
    for path in illumina.find_final_reports(spec):
        parsed = illumina.parse_final_report(path, wanted=FirstSample())
        if not parsed.names:
            raise InputError(f"{path}: no data rows after the [Data] header")
        summaries.append(FinalReportSummary(path=path, samples=parsed.names))
    return summaries


class FirstSample:
    """A `wanted` set that holds only the first sample name it is asked about.

    The check then keeps the calls of one sample, which bounds its memory, and the
    reader's repeated-SNP test still runs on that sample.
    """

    def __init__(self) -> None:
        self.name: str | None = None

    def __contains__(self, item: object) -> bool:
        if self.name is None and isinstance(item, str):
            self.name = item
        return item == self.name

    def __iter__(self) -> Iterator[str]:
        return iter(() if self.name is None else (self.name,))

    def __len__(self) -> int:
        return int(self.name is not None)


def unusable_populations(
    markers: Markers,
    header: AnnotationHeader,
    path: Path,
    check_range: bool = False,
) -> tuple[str, ...]:
    """A note for each population that a run cannot use; stop if none can be used."""
    faults = population_faults(markers, header, path, check_range)
    if len(faults) == len(header.populations):
        detail = "; ".join(f"population {p}: {r}" for p, r in faults.items())
        raise InputError(f"no population can be used: {detail}")
    return tuple(f"population {p}: {r}" for p, r in faults.items())
