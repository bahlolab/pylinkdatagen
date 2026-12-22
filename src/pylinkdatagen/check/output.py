"""Text printed by the `check` commands."""

from collections.abc import Sequence
from pathlib import Path

from pylinkdatagen.check.pipeline import (
    AnnotationSummary,
    FinalReportSummary,
    PedigreeSummary,
    VcfFileSummary,
)
from pylinkdatagen.model import AnnotationFormat

SHOWN = 5


def names(items: Sequence[str]) -> str:
    """The first few names, then how many more."""
    text = ", ".join(items[:SHOWN])
    return text if len(items) <= SHOWN else f"{text}, and {len(items) - SHOWN} more"


def pedigree_lines(path: Path, summary: PedigreeSummary) -> list[str]:
    lines = [
        f"{path}: pedigree is valid",
        (
            f"Individuals: {summary.individuals} in {summary.families} families, "
            f"{summary.founders} founders"
        ),
        (
            f"Sex: {summary.males} male, {summary.females} female, "
            f"{summary.unknown_sex} unknown"
        ),
        (
            f"Affection: {summary.affected} affected, {summary.unaffected} unaffected, "
            f"{summary.unknown_affection} unknown"
        ),
    ]
    if summary.stem_problem:
        lines.append(
            f"Note: {summary.stem_problem} (this matters only for MERLIN output)"
        )
    return lines


def annotation_use(summary: AnnotationSummary) -> str:
    """Which `run` input the annotation fits, from its format and alleles."""
    match summary.format:
        case AnnotationFormat.LINKDATAGEN if summary.array:
            return "array annotation, for --finalreport"
        case AnnotationFormat.LINKDATAGEN:
            return "REF on every marker, for --vcf"
        case AnnotationFormat.ILLUMINA_LEGACY:
            return (
                "legacy Illumina layout, read by `run --finalreport`; "
                "`linkdatagen annot convert-legacy` converts it to version 2"
            )
        case _:
            return (
                "run cannot read this legacy layout, and `annot convert-legacy` "
                "converts only legacy Illumina annotations"
            )


def annotation_lines(path: Path, summary: AnnotationSummary) -> list[str]:
    if summary.pop is None:
        head = f"{path}: annotation is readable"
    else:
        head = f"{path}: annotation is valid for run with --pop {summary.pop}"
    lines = [
        head,
        f"Format: {summary.format.value}",
        f"Markers: {summary.markers}",
        f"Chromosomes: {names(summary.chromosomes)}",
    ]
    if summary.no_chromosome:
        lines.append(f"Markers without a chromosome: {summary.no_chromosome}")
    if summary.populations:
        lines.append(f"Populations: {', '.join(summary.populations)}")
    if "build" in summary.meta:
        lines.append(f"Build: {summary.meta['build']}")
    lines.append(f"Use: {annotation_use(summary)}")
    if summary.no_ref:
        lines.append(f"Note: {summary.no_ref} markers have no REF allele")
    if summary.no_alt:
        lines.append(f"Note: {summary.no_alt} markers have no ALT allele")
    if summary.pop is None:
        lines.append("Give --pop POP for the checks that a run makes.")
        return lines
    lines.append(f"Markers a run can use: {summary.usable}")
    if summary.first_not_a:
        lines.append(
            f"Note: {summary.first_not_a} markers have a first allele that is not A; "
            "a run stops on such a marker only if a FinalReport holds it"
        )
    return lines


def vcf_lines(summaries: Sequence[VcfFileSummary]) -> list[str]:
    lines: list[str] = []
    for item in summaries:
        lines.append(f"{item.path}: readable, {len(item.samples)} samples")
        lines.append(f"  Samples: {names(item.samples)}")
        lines.append(f"  Index: {'found' if item.indexed else 'none'}")
        lines.extend(f"  Warning: {text}" for text in item.warnings)
        if item.first_record is not None:
            chrom, pos, ref = item.first_record
            lines.append(f"  First record: {chrom}:{pos} REF {ref}")
    return lines


def final_report_lines(summaries: Sequence[FinalReportSummary]) -> list[str]:
    lines: list[str] = []
    for item in summaries:
        lines.append(f"{item.path}: readable, {len(item.samples)} samples")
        lines.append(f"  Samples: {names(item.samples)}")
    return lines
