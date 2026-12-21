"""The check that genetic positions rise along each chromosome.

MERLIN orders markers by map position, so a missing cM value (binned at 0) or one
that decreases with physical position gives false recombinations.
"""

from collections.abc import Mapping

import polars as pl

from pylinkdatagen.chromosomes import chromosome_rank
from pylinkdatagen.errors import InputError
from pylinkdatagen.selection import marker_order


def describe_point(row: Mapping[str, object]) -> str:
    """A marker or map point's ID, location and genetic position, for messages."""
    cm = row["cm"]
    value = "no" if cm is None else repr(cm)
    where = f"at {row['chrom']}:{row['pos']} ({value} cM)"
    return f"marker {row['id']} {where}" if "id" in row else f"point {where}"


def output_order(frame: pl.DataFrame) -> pl.DataFrame:
    if "id" in frame.columns:
        return marker_order(frame)
    return frame.sort(chromosome_rank(pl.col("chrom")), "pos", maintain_order=True)


def require_map_order(frame: pl.DataFrame, source: str) -> None:
    """Stop unless each row has a cM value (NaN is missing) not decreasing with pos."""
    columns = [c for c in ("id", "chrom", "pos", "cm") if c in frame.columns]
    ordered = output_order(
        frame.select(columns).with_columns(pl.col("cm").fill_nan(None))
    )
    missing = ordered.filter(pl.col("cm").is_null())
    if not missing.is_empty():
        point = describe_point(missing.row(0, named=True))
        raise InputError(f"{source}: {point} has no genetic position")
    previous = ordered.select(pl.all().shift().over("chrom").name.prefix("prev_"))
    paired = pl.concat([ordered, previous], how="horizontal")
    decreasing = paired.filter(pl.col("cm") < pl.col("prev_cm"))
    if decreasing.is_empty():
        return
    row = decreasing.row(0, named=True)
    before = {c: row[f"prev_{c}"] for c in columns} | {"chrom": row["chrom"]}
    raise InputError(
        f"{source}: {describe_point(row)} has a smaller genetic position than "
        f"{describe_point(before)}; cM values must not decrease along a chromosome"
    )


SEX_MAP_LABELS = {"cm_male": "male", "cm_female": "female"}


def require_sex_positions(frame: pl.DataFrame, x_slot: int) -> None:
    """Stop unless each autosomal marker has a male and a female position that does
    not decrease along its chromosome.

    `frame` holds the selected markers in output order, with `name`, `slot`, `chrom`,
    `pos`, `cm_male` and `cm_female`. The X chromosome (`x_slot`) is not checked,
    because the maps write its `cm` in both columns.
    """
    autosomal = frame.filter(pl.col("slot") != x_slot)
    for column, label in SEX_MAP_LABELS.items():
        values = pl.col(column).fill_nan(None)
        missing = autosomal.filter(values.is_null())
        if not missing.is_empty():
            row = missing.row(0, named=True)
            raise InputError(
                f"marker {row['name']} at {row['chrom']}:{row['pos']} has no {label} "
                f"genetic position ({column}), which --sex-specific-map needs"
            )
        previous = autosomal.select(
            "name",
            "chrom",
            "pos",
            column,
            pl.col(column).shift().over("slot").alias("before"),
        )
        decreasing = previous.filter(pl.col(column) < pl.col("before"))
        if not decreasing.is_empty():
            row = decreasing.row(0, named=True)
            raise InputError(
                f"marker {row['name']} at {row['chrom']}:{row['pos']} has a smaller "
                f"{label} genetic position ({row[column]!r} cM) than the marker before "
                f"it ({row['before']!r} cM); {column} must not decrease along a "
                "chromosome"
            )


def require_sex_map_columns(frame: pl.DataFrame, source: str) -> None:
    """Stop unless the annotation has the `cm_male` and `cm_female` columns."""
    absent = [c for c in SEX_MAP_LABELS if c not in frame.columns]
    if absent:
        raise InputError(
            f"{source}: --sex-specific-map needs the columns {' and '.join(SEX_MAP_LABELS)}, "
            f"but the annotation has no {' or '.join(absent)}"
        )
