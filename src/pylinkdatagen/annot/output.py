"""Messages for `annot build`; the annotation itself is written by
`resources.build.write_annotation`."""

import polars as pl

from pylinkdatagen.resources.panel import exclusion_counts


def conflict_lines(exclusions: pl.DataFrame) -> list[str]:
    """Positions dropped for each panel conflict cause, then in total."""
    lines = [
        f"Panel conflicts, {cause}: {count} positions"
        for cause, count in exclusion_counts(exclusions).items()
    ]
    total = exclusions.select("chrom", "pos").n_unique()
    return [*lines, f"Panel conflicts, total: {total} positions"]
