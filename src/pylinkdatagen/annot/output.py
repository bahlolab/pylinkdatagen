"""Output of the `annot` commands: messages for `annot build` (its annotation is
written by `resources.build.write_annotation`) and the file `annot convert-legacy`
writes."""

from pathlib import Path

import polars as pl

from pylinkdatagen.annot.legacy import LegacyConversion
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.annotation_v2 import write_annotation_v2
from pylinkdatagen.resources.panel import exclusion_counts


def conflict_lines(exclusions: pl.DataFrame) -> list[str]:
    """Positions dropped for each panel conflict cause, then in total."""
    lines = [
        f"Panel conflicts, {cause}: {count} positions"
        for cause, count in exclusion_counts(exclusions).items()
    ]
    total = exclusions.select("chrom", "pos").n_unique()
    return [*lines, f"Panel conflicts, total: {total} positions"]


def require_gzip_name(path: Path) -> None:
    """Stop unless `path` ends in `.gz`, as the annotation is always written as gzip."""
    if path.suffix != ".gz":
        raise InputError(
            f"{path}: the annotation is written as gzip, so the name must end in .gz"
        )


def write_legacy_conversion(path: Path, conversion: LegacyConversion) -> None:
    """Write the converted annotation as deterministic gzip."""
    require_gzip_name(path)
    write_annotation_v2(
        path, conversion.annotation, conversion.meta, round_frequencies=False
    )
