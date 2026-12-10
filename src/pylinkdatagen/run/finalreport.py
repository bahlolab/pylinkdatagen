"""Illumina FinalReports as the genotype input of `linkdatagen run`.

The file reader and the recode are r997's (`io.genotypes.illumina`, `match`); this
module adds what a run needs around them: finding each sample's file by the sample
ID inside it, the legacy Illumina annotation as a run annotation, and the checks
that stop a run on the wrong build or on files that do not belong together.
"""

import warnings
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import polars as pl

from pylinkdatagen.errors import InputError, LinkdatagenWarning
from pylinkdatagen.io.annotation import (
    dedupe_last,
    filter_annotation,
    read_annotation,
    sniff_format,
)
from pylinkdatagen.io.annotation_v2 import AnnotationHeader
from pylinkdatagen.io.genotypes.illumina import (
    combine_final_reports,
    final_report_positions,
    final_report_sample,
    read_final_report,
)
from pylinkdatagen.match import intersect, recode_illumina
from pylinkdatagen.model import (
    HAPMAP_POPULATIONS,
    AnnotationFormat,
    Genotypes,
    Markers,
)

ARRAY_BUILD = "GRCh37"
"""Build of the original LINKDATAGEN Illumina annotations (`physical_position_build37`)."""
MIN_POSITIONS_COMPARED = 100
"""Fewest SNPs whose positions must be comparable before the build check can stop."""
MIN_POSITION_AGREEMENT = 0.5
"""Smallest share of compared SNPs at the annotation's position."""


class FinalReportWarning(LinkdatagenWarning):
    """A FinalReport run went on after something unexpected."""


@dataclass(frozen=True)
class FinalReportReport:
    """Counts from joining FinalReport SNPs to the annotation, for run.json."""

    snps_in_reports: int
    absent_from_annotation: int
    absent_from_reports: int
    matched: int
    unrecoded_calls: int
    """Calls whose alleles are not the annotation SNP's two (not `--`); set missing."""
    positions_compared: int
    """SNPs whose FinalReport position was compared with the annotation's, or 0 when
    the first file has no `Chr` and `Position` columns."""


def array_annotation(path: Path, pop: str) -> tuple[Markers, AnnotationHeader]:
    """The original LINKDATAGEN Illumina annotation as the markers of a run.

    Filtered as r997 does for `-data i` (no indels, no strand-ambiguous SNPs and
    only markers with a frequency for `pop`), with duplicate rows reduced to the last.
    The header lists every HapMap population and names the build, which the
    annotation files do not state (see `ARRAY_BUILD`).
    """
    fmt = sniff_format(path)
    if fmt is AnnotationFormat.LINKDATAGEN:
        raise InputError(
            f"{path} is a version-2 annotation, which --finalreport does not read yet; "
            "give an Illumina annotation from the original LINKDATAGEN (annotIllumina)"
        )
    if fmt is not AnnotationFormat.ILLUMINA_LEGACY:
        raise InputError(
            f"{path} is not an Illumina annotation from the original LINKDATAGEN "
            f"(it looks like a {fmt} file); --finalreport needs one, such as "
            "annotIllumina/annot610.txt"
        )
    if pop not in HAPMAP_POPULATIONS:
        raise InputError(
            f"population {pop} is not in the annotation; "
            f"choose from {', '.join(HAPMAP_POPULATIONS)}"
        )
    markers, _ = read_annotation(path)
    markers = dedupe_last(filter_annotation(markers, pop))
    header = AnnotationHeader(
        meta={"format": "illumina_legacy", "build": ARRAY_BUILD},
        columns=tuple(markers.frame.columns),
        populations=HAPMAP_POPULATIONS,
        lines=1,
    )
    return markers, header


def sample_files(paths: Sequence[Path]) -> dict[str, Path]:
    """Each FinalReport's file by the sample ID inside it, in the order given.

    Stops when two files hold one sample.
    """
    files: dict[str, Path] = {}
    for path in paths:
        sample = final_report_sample(path)
        if sample in files:
            raise InputError(
                f"{files[sample]} and {path} are both FinalReports of sample {sample}"
            )
        files[sample] = path
    return files


def check_one_sample(path: Path, sample: str, sample_ids: frozenset[str]) -> None:
    """Stop when a FinalReport holds calls of other samples than `sample`."""
    if sample_ids - {sample}:
        raise InputError(
            f"{path} has calls for {len(sample_ids)} samples; export one FinalReport "
            "for each sample"
        )


def check_build(path: Path, markers: Markers) -> int:
    """Stop when the FinalReport's SNP positions disagree with the annotation's.

    FinalReports usually have no positions; when the file has `Chr` and `Position`
    columns, the share of SNPs at the annotation's position tells whether both are on
    one build. Returns how many SNPs were compared (0 when the file has no positions).
    """
    positions = final_report_positions(path)
    if not positions:
        return 0
    reported = pl.DataFrame(
        {
            "id": list(positions),
            "report_chrom": [c for c, _ in positions.values()],
            "report_pos": [p for _, p in positions.values()],
        },
        schema={"id": pl.String, "report_chrom": pl.String, "report_pos": pl.Int64},
    )
    compared = markers.frame.select("id", "chrom", "pos").join(reported, on="id")
    compared = compared.filter(
        pl.col("chrom") == pl.col("report_chrom").str.strip_prefix("chr")
    )
    if compared.height < MIN_POSITIONS_COMPARED:
        return compared.height
    agreeing = int((compared["pos"] == compared["report_pos"]).sum())
    agreement = agreeing / compared.height
    if agreement < MIN_POSITION_AGREEMENT:
        raise InputError(
            f"{path}: only {agreement:.0%} of {compared.height} SNPs have the "
            f"annotation's position; the annotation is on build 37 (hg19), so "
            "the FinalReports were probably exported on another build"
        )
    return compared.height


def read_genotypes(
    files: Sequence[Path],
    names: Sequence[str],
    sample_ids: tuple[tuple[str, str], ...],
    markers: Markers,
) -> tuple[Markers, Genotypes, FinalReportReport]:
    """Genotypes of `sample_ids` from their FinalReports, at the annotation SNPs
    they report, in annotation order.

    `files`, the FinalReport sample `names` and `sample_ids` are in the same order.
    Calls are recoded to copies of allele B; the returned markers are those present
    in the reports.
    """
    compared = check_build(files[0], markers)
    reports = [read_final_report(path) for path in files]
    for path, report, name in zip(files, reports, names, strict=True):
        check_one_sample(path, name, report.sample_ids)
    allele_calls, _ = combine_final_reports(reports, sample_ids, override_hint="")
    matched_markers, matched_calls, match = intersect(markers, allele_calls)
    if not match.matched:
        raise InputError(
            "no SNP in the FinalReports is in the annotation; check that the "
            "annotation is for the same chip (for example annot610.txt for a 610 chip)"
        )
    recoded, genotypes, unrecoded = recode_illumina(matched_markers, matched_calls)
    if unrecoded:
        warnings.warn(
            f"{unrecoded} FinalReport calls have alleles other than the annotation "
            "SNP's two and were set missing; check that the annotation is for the "
            "same chip and that the FinalReports give Top-strand alleles",
            FinalReportWarning,
            stacklevel=2,
        )
    report = FinalReportReport(
        snps_in_reports=match.genotyped,
        absent_from_annotation=match.absent_from_annotation,
        absent_from_reports=match.absent_from_genotypes,
        matched=match.matched,
        unrecoded_calls=unrecoded,
        positions_compared=compared,
    )
    return recoded, genotypes, report
