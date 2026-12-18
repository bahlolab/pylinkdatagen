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
