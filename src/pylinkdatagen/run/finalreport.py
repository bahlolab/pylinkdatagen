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
    FinalReport,
    combine_final_reports,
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
    """SNPs compared in the file with the lowest `position_agreement`, or 0 when no
    file has `Chr` and `Position` columns with enough comparable SNPs."""
    position_agreement: float | None
    """Lowest share, over the files, of compared SNPs at the annotation's position."""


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


def sample_files(
    paths: Sequence[Path],
) -> tuple[dict[str, Path], dict[str, list[Path]]]:
    """Each FinalReport's file by the sample ID inside it, in the order given, and
    the files of each sample that more than one file holds (left out of the first).
    """
    files: dict[str, Path] = {}
    repeated: dict[str, list[Path]] = {}
    for path in paths:
        sample = final_report_sample(path)
        if sample in repeated:
            repeated[sample].append(path)
        elif sample in files:
            repeated[sample] = [files.pop(sample), path]
        else:
            files[sample] = path
    return files, repeated


def check_repeated_samples(
    repeated: dict[str, list[Path]], used: Sequence[str]
) -> None:
    """Stop when the pedigree uses a sample that several files hold, and warn of the
    other repeated samples, whose files are left out."""
    for sample in used:
        if sample in repeated:
            files = " and ".join(str(p) for p in repeated[sample])
            raise InputError(f"{files} are all FinalReports of sample {sample}")
    for sample, files in repeated.items():
        warnings.warn(
            f"{len(files)} FinalReports hold sample {sample} ({', '.join(map(str, files))}); "
            "none is used because no pedigree individual has that name",
            FinalReportWarning,
            stacklevel=2,
        )


def check_one_sample(path: Path, sample: str, sample_ids: frozenset[str]) -> None:
    """Stop when a FinalReport holds calls of other samples than `sample`, the one
    the run took its name from."""
    if sample_ids - {sample}:
        raise InputError(
            f"{path} has calls for {len(sample_ids)} samples "
            f"({', '.join(sorted(sample_ids))}) but the run uses it as sample "
            f"{sample}; export one FinalReport for each sample"
        )


def check_positions(
    files: Sequence[Path], reports: Sequence[FinalReport], markers: Markers
) -> tuple[int, float | None]:
    """Compare each file's positions with the annotation's and warn for a file that
    disagrees. Returns the compared count and share of the file with the lowest share
    (0 and None when no file has enough positions)."""
    lowest: tuple[int, float | None] = (0, None)
    for path, report in zip(files, reports, strict=True):
        count, share = position_share(report.positions, markers)
        if share is None:
            continue
        if share < MIN_POSITION_AGREEMENT:
            warnings.warn(
                f"{path}: only {share:.0%} of {count} SNPs are at the annotation's "
                "position, so the file is probably on another build than the "
                "annotation (build 37). Calls are matched by SNP name and positions "
                "are taken from the annotation, so the run goes on",
                FinalReportWarning,
                stacklevel=2,
            )
        if lowest[1] is None or share < lowest[1]:
            lowest = (count, share)
    return lowest


def position_share(
    positions: dict[str, tuple[str, int]], markers: Markers
) -> tuple[int, float | None]:
    """How many SNPs of a FinalReport can be compared with the annotation's
    positions, and the share at the same position.

    The share is None without positions in the file or with fewer than
    `MIN_POSITIONS_COMPARED` comparable SNPs. Calls join the annotation by SNP name
    and positions come from the annotation, so a low share never changes the result.
    """
    if not positions:
        return 0, None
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
        return compared.height, None
    agreeing = int((compared["pos"] == compared["report_pos"]).sum())
    return compared.height, agreeing / compared.height


def read_genotypes(
    files: Sequence[Path],
    names: Sequence[str],
    sample_ids: tuple[tuple[str, str], ...],
    markers: Markers,
    common_snps: bool = False,
) -> tuple[Markers, Genotypes, FinalReportReport]:
    """Genotypes of `sample_ids` from their FinalReports, at the annotation SNPs
    they report, in annotation order.

    `files`, the FinalReport sample `names` and `sample_ids` are in the same order.
    Calls are recoded to copies of allele B; the returned markers are those present
    in the reports. Samples must report the same SNPs, unless `common_snps` keeps
    the SNPs that every sample reports and warns of the rest.
    """
    reports = [read_final_report(path) for path in files]
    compared, share = check_positions(files, reports, markers)
    for path, report, name in zip(files, reports, names, strict=True):
        check_one_sample(path, name, report.sample_ids)
    allele_calls, _ = combine_final_reports(
        reports,
        sample_ids,
        remove_ais=common_snps,
        override_hint=", or give --common-snps to keep the SNPs that every sample reports",
    )
    reported = set().union(*(r.calls for r in reports))
    reported.difference_update(*(r.indels for r in reports))
    dropped = len(reported) - len(allele_calls.marker_ids)
    if common_snps and dropped:
        warnings.warn(
            f"{dropped} SNPs are not reported by every sample and were left out "
            "(--common-snps)",
            FinalReportWarning,
            stacklevel=2,
        )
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
        position_agreement=share,
    )
    return recoded, genotypes, report
