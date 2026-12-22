"""Read an input file with the reader that `linkdatagen run` uses, and count it."""

import warnings
from collections.abc import Iterator, Sequence
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path

import polars as pl

from pylinkdatagen.errors import InputError
from pylinkdatagen.io import annotation as annotation_io
from pylinkdatagen.io import pedigree as ped_io
from pylinkdatagen.io.annotation_v2 import read_annotation_v2
from pylinkdatagen.io.genotypes import illumina
from pylinkdatagen.io.genotypes import vcf as vcf_io
from pylinkdatagen.map_order import require_map_order
from pylinkdatagen.model import AnnotationFormat, Markers
from pylinkdatagen.run import pipeline as run_pipeline
from pylinkdatagen.run.finalreport import (
    array_annotation,
    is_array_annotation,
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
    no_ref: int = 0
    pop: str | None = None
    usable: int = 0
    first_not_a: int = 0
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


def check_annotation(path: Path, pop: str | None = None) -> AnnotationSummary:
    """Read an annotation; with `pop`, prepare it for a run as `run` does."""
    try:
        return summarise_annotation(path, pop)
    except pl.exceptions.PolarsError as error:
        raise InputError(f"{path}: cannot read as an annotation: {error}") from error


def first_allele_not_a(markers: Markers) -> int:
    """The number of markers whose first allele is not A."""
    return int((markers.frame["allele_a"] != "A").sum())


def prepare_for_run(path: Path, pop: str, array: bool) -> tuple[int, int]:
    """Prepare the annotation for `pop` as `run_pipeline` does, in its order.

    The order is that of `run_pipeline`: read (`read_run_annotation`, or
    `read_array_annotation` for the array route), `check_population`,
    `filter_chromosomes`, `require_markers`, `drop_pseudoautosomal`, then, for
    `--vcf` only, `require_vcf_annotation` on the rows left (as `read_vcf` does),
    and `require_map_order`. Returns the number of markers a run can use and the
    number of array markers whose first allele is not A.
    """
    if array:
        markers, header = array_annotation(path, pop)
    else:
        markers, header = read_annotation_v2(path, text_populations=(pop,))
    run_pipeline.check_population(header, pop)
    usable = run_pipeline.filter_chromosomes(markers, pop, None)
    run_pipeline.require_markers(usable.frame)
    kept, _ = run_pipeline.drop_pseudoautosomal(usable, header.meta.get("build", ""))
    if not array:
        vcf_io.require_vcf_annotation(kept)
    require_map_order(kept.frame, str(path))
    return kept.frame.height, first_allele_not_a(kept) if array else 0


def summarise_annotation(path: Path, pop: str | None) -> AnnotationSummary:
    no_alt = no_ref = usable = first_not_a = 0
    meta: dict[str, str] = {}
    populations: tuple[str, ...] = ()
    if annotation_io.sniff_format(path) is AnnotationFormat.LINKDATAGEN:
        markers, header = read_annotation_v2(path, text_populations=())
        meta, populations = header.meta, header.populations
        array = is_array_annotation(markers)
        if not array:
            no_ref = markers.frame["ref"].null_count()
            no_alt = markers.frame["alt"].null_count()
    else:
        markers, _ = annotation_io.read_annotation(path)
        array = True
        if markers.frame.is_empty():
            raise InputError(f"{path}: no markers")
    if pop is not None:
        usable, first_not_a = prepare_for_run(path, pop, array)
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
        no_ref=no_ref,
        pop=pop,
        usable=usable,
        first_not_a=first_not_a,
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
