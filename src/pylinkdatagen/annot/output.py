"""Writers and messages for `annot build`."""

from pathlib import Path

from pylinkdatagen.annot.pipeline import AnnotResult
from pylinkdatagen.resources.build import write_annotation
from pylinkdatagen.resources.panel import exclusion_counts


def conflict_lines(result: AnnotResult) -> list[str]:
    """Positions dropped for each panel conflict cause, then in total."""
    if result.exclusions is None:
        return []
    lines = [
        f"Panel conflicts, {cause}: {count} positions"
        for cause, count in exclusion_counts(result.exclusions).items()
    ]
    total = result.exclusions.select("chrom", "pos").n_unique()
    return [*lines, f"Panel conflicts, total: {total} positions"]


def write_build(out: Path, result: AnnotResult) -> None:
    """Write the annotation with its provenance header."""
    write_annotation(out, result.annotation, result.info)
