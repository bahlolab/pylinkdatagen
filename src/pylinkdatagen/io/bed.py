"""Read BED intervals, such as a sample's callable regions, and test positions in them.

BED is 0-based and half-open, so an interval `start end` holds the 1-based positions
`start + 1` to `end`. Intervals are kept as closed 1-based ranges per chromosome,
with any `chr` prefix removed.
"""

from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.chromosomes import bare_chroms
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.compressed import read_tsv

Intervals = dict[str, tuple[np.ndarray, np.ndarray]]
"""Per chromosome, the first and last 1-based position of each interval."""

HEADER = r"^(#|track\b|browser\b)"
"""Comment, track and browser lines, which hold no interval."""
UNSPLIT = "\x1f"
"""A separator no BED line holds, so each line is read whole and split here."""


def read_bed_lines(path: Path) -> pl.Series:
    """The file's interval lines, without header, comment or blank lines."""
    try:
        lines = read_tsv(
            path, separator=UNSPLIT, has_header=False, new_columns=["line"]
        )["line"]
    except pl.exceptions.NoDataError:
        return pl.Series("line", [], pl.String)
    lines = lines.drop_nulls()
    return lines.filter(~lines.str.contains(HEADER) & (lines.str.strip_chars() != ""))


def read_bed(path: Path) -> Intervals:
    """Intervals of a BED file (possibly compressed) as closed 1-based ranges."""
    fields = read_bed_lines(path).str.split("\t")
    frame = pl.DataFrame(
        {
            "chrom": fields.list.get(0, null_on_oob=True),
            "start": fields.list.get(1, null_on_oob=True).cast(pl.Int64, strict=False),
            "end": fields.list.get(2, null_on_oob=True).cast(pl.Int64, strict=False),
        }
    )
    bad = frame.filter(
        pl.any_horizontal(pl.all().is_null()) | (pl.col("start") < 0)
    ).height
    if bad:
        raise InputError(f"{path}: {bad} lines are not 'chrom start end' BED intervals")
    intervals: Intervals = {}
    frame = frame.with_columns(bare_chroms(pl.col("chrom")).alias("chrom"))
    for (chrom,), part in frame.group_by("chrom", maintain_order=True):
        intervals[str(chrom)] = (part["start"].to_numpy() + 1, part["end"].to_numpy())
    return intervals


def in_intervals(pos: np.ndarray, first: np.ndarray, last: np.ndarray) -> np.ndarray:
    """Whether each position lies in any closed interval `first[i]..last[i]`."""
    if first.size == 0:
        return np.zeros(pos.shape, bool)
    order = np.argsort(first, kind="stable")
    starts = first[order]
    reach = np.maximum.accumulate(last[order])
    nearest = np.searchsorted(starts, pos, side="right") - 1
    inside = np.zeros(pos.shape, bool)
    found = nearest >= 0
    inside[found] = reach[nearest[found]] >= pos[found]
    return inside
