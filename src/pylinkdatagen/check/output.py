"""Text printed by the `check` commands."""

from collections.abc import Sequence
from pathlib import Path

from pylinkdatagen.check.pipeline import (
    AnnotationSummary,
    FinalReportSummary,
    PedigreeSummary,
    VcfFileSummary,
)

SHOWN = 5


def names(items: Sequence[str]) -> str:
    """The first few names, then how many more."""
    text = ", ".join(items[:SHOWN])
    return text if len(items) <= SHOWN else f"{text}, and {len(items) - SHOWN} more"


def pedigree_lines(path: Path, summary: PedigreeSummary) -> list[str]:
    return [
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


def annotation_lines(path: Path, summary: AnnotationSummary) -> list[str]:
    lines = [
        f"{path}: annotation is valid",
        f"Format: {summary.format}",
        f"Markers: {summary.markers}",
        f"Chromosomes: {names(summary.chromosomes)}",
    ]
    if summary.populations:
        lines.append(f"Populations: {', '.join(summary.populations)}")
    if "build" in summary.meta:
        lines.append(f"Build: {summary.meta['build']}")
    kind = "REF and ALT alleles (sequencing data)" if summary.has_alleles else "array"
    lines.append(f"Use: {kind}")
    return lines


def vcf_lines(summaries: Sequence[VcfFileSummary]) -> list[str]:
    lines: list[str] = []
    for item in summaries:
        lines.append(f"{item.path}: readable, {len(item.samples)} samples")
        lines.append(f"  Samples: {names(item.samples)}")
        lines.append(f"  Index: {'found' if item.indexed else 'none'}")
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
