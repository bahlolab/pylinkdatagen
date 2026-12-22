"""Read an input file with the reader that `linkdatagen run` uses, and count it."""

from collections.abc import Sequence
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path

from pylinkdatagen.io import annotation as annotation_io
from pylinkdatagen.io import pedigree as ped_io
from pylinkdatagen.io.annotation_v2 import read_annotation_v2
from pylinkdatagen.io.genotypes import illumina
from pylinkdatagen.io.genotypes import vcf as vcf_io
from pylinkdatagen.model import AnnotationFormat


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


@dataclass(frozen=True)
class AnnotationSummary:
    format: str
    markers: int
    chromosomes: tuple[str, ...]
    populations: tuple[str, ...]
    meta: dict[str, str]
    has_alleles: bool


@dataclass(frozen=True)
class VcfFileSummary:
    path: Path
    samples: tuple[str, ...]
    indexed: bool
    first_record: tuple[str, int, str] | None


@dataclass(frozen=True)
class FinalReportSummary:
    path: Path
    samples: tuple[str, ...]


def check_pedigree(path: Path, header: ped_io.HeaderRule = "auto") -> PedigreeSummary:
    """Read and validate a pedigree, then count its individuals."""
    pedigree = ped_io.build_pedigree(ped_io.read_pedigree(path, header))
    frame = pedigree.frame
    sex = frame["sex"].to_list()
    affection = frame["affection"].to_list()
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
    )


def check_annotation(path: Path) -> AnnotationSummary:
    """Read an annotation of any supported format, unfiltered, and count it."""
    if annotation_io.sniff_format(path) is AnnotationFormat.LINKDATAGEN:
        markers, header = read_annotation_v2(path, text_populations=())
        meta, populations = header.meta, header.populations
    else:
        markers, _ = annotation_io.read_annotation(path)
        meta, populations = {}, ()
    frame = markers.frame
    chromosomes = tuple(frame["chrom"].unique(maintain_order=True).to_list())
    has_alleles = (
        "ref" in frame.columns
        and "alt" in frame.columns
        and frame["ref"].null_count() < frame.height
    )
    return AnnotationSummary(
        format=markers.format.value,
        markers=frame.height,
        chromosomes=chromosomes,
        populations=tuple(populations),
        meta=meta,
        has_alleles=has_alleles,
    )


def check_vcfs(paths: Sequence[Path]) -> list[VcfFileSummary]:
    """Open each VCF or BCF and read its header and first record."""
    summaries: list[VcfFileSummary] = []
    for path in paths:
        with closing(vcf_io.open_vcf(path)) as vcf:
            samples = tuple(vcf.samples)
        summaries.append(
            VcfFileSummary(
                path=path,
                samples=samples,
                indexed=vcf_io.is_indexed(path),
                first_record=None
                if vcf_io.is_stream(path)
                else vcf_io.first_record(path),
            )
        )
    return summaries


def check_final_reports(spec: str) -> list[FinalReportSummary]:
    """Find the FinalReports named by `spec` and read the samples in each."""
    summaries: list[FinalReportSummary] = []
    for path in illumina.find_final_reports(spec):
        parsed = illumina.parse_final_report(path, wanted=())
        summaries.append(FinalReportSummary(path=path, samples=parsed.names))
    return summaries
