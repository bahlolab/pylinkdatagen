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
from pylinkdatagen.io.annotation import on_chromosomes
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


def check_vcf_annotation(
    markers: Markers, header: AnnotationHeader, path: Path
) -> None:
    """The stops of a `--vcf` run that need no pedigree or population choice."""
    vcf_io.require_reference_alleles(markers)
    if (duplicate := markers.duplicate_id()) is not None:
        raise InputError(f"annotation IDs must be unique to read a VCF: {duplicate}")
    build = header.meta.get("build", "")
    for pop in header.populations:
        usable = run_pipeline.filter_chromosomes(markers, pop, None)
        run_pipeline.require_markers(usable.frame)
        kept, _ = run_pipeline.drop_pseudoautosomal(usable, build)
        require_map_order(kept.frame, str(path))
    if not header.populations:
        on_run = markers.frame.filter(pl.col("chrom").is_in(AUTOSOMES_AND_X))
        run_pipeline.require_markers(on_run)
        require_map_order(on_run, str(path))


def check_array_annotation(
    markers: Markers, header: AnnotationHeader, path: Path
) -> None:
    """The stops of a `--finalreport` run that need no population choice."""
    if not header.populations:
        raise InputError("the annotation has no population frequencies")
    alias_map(markers.frame, path)
    used = on_chromosomes(markers.frame, AUTOSOMES_AND_X)
    reject_bottom_strand(path, used)


def summarise_annotation(path: Path) -> AnnotationSummary:
    no_alt = 0
    if annotation_io.sniff_format(path) is AnnotationFormat.LINKDATAGEN:
        markers, header = read_annotation_v2(path, text_populations=())
        meta, populations = header.meta, header.populations
        array = is_array_annotation(markers)
        if array:
            check_array_annotation(markers, header, path)
        else:
            check_vcf_annotation(markers, header, path)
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
