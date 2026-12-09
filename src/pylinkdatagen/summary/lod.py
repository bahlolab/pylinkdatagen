"""LOD rows from MERLIN's `--tabulate` tables, without marker labels or file names.

`merlin-parametric.tbl` has the columns CHR, POS, LABEL, MODEL, LOD, ALPHA and HLOD.
Its POS is in Morgans. `merlin-nonparametric.tbl` has CHR, POS, LABEL, ANALYSIS,
ZSCORE, DELTA, LOD, PVALUE, ExDELTA, ExLOD and PVALUE again. Its POS is in cM.
Both put the minimum and maximum possible scores on rows where CHR is `na`.
MERLIN writes the LABEL as a marker name at a marker, which can hold anything the
user put in the map, so it is never copied.
"""

import csv
import math
import re
from dataclasses import dataclass
from pathlib import Path

from pylinkdatagen.errors import InputError

NUMBER = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")
SPECIAL = {"-INFINITY": "-inf", "INFINITY": "inf", "na": "NA"}
CHROMOSOME = re.compile(r"^(\d{1,2}|X)$")
X_CODES = {"23", "999"}
"""MERLIN labels X 23, and MINX labels it 999."""
SAFE_NAME = re.compile(r"^[A-Za-z0-9_.+\- \[\]]{1,40}$")

PARAMETRIC = ("CHR", "POS", "MODEL", "LOD")
NONPARAMETRIC = ("CHR", "POS", "ANALYSIS", "ZSCORE", "LOD", "ExLOD")


@dataclass(frozen=True)
class LodRow:
    """One position of one model or analysis."""

    kind: str
    chrom: str
    cm: float
    model: str
    values: tuple[str, ...]
    """LOD for a parametric row; Z-score, LOD and exact LOD for a nonparametric one."""


def number_text(text: str) -> str:
    """A MERLIN score as text, with `-INFINITY` as `-inf` and anything odd as `NA`."""
    text = text.strip()
    if text in SPECIAL:
        return SPECIAL[text]
    return text if NUMBER.match(text) else "NA"


def chromosome_text(code: str) -> str | None:
    """The chromosome of a CHR cell, X for 23 and 999, or None if it is not one."""
    code = code.strip()
    if code in X_CODES:
        return "X"
    return code if CHROMOSOME.match(code) else None


def table_kind(header: list[str]) -> str:
    """`parametric` or `nonparametric` from a table's header; else an error."""
    if "MODEL" in header and "LOD" in header:
        return "parametric"
    if "ANALYSIS" in header and "ZSCORE" in header:
        return "nonparametric"
    raise InputError(
        "A --lod file is not a MERLIN --tabulate table: "
        "it has neither a MODEL nor an ANALYSIS column"
    )


def model_name(name: str, names: dict[str, str]) -> str:
    """A model's name if it is plain text, else `model<n>` by order of first use."""
    name = name.strip()
    if SAFE_NAME.match(name):
        return name
    return names.setdefault(name, f"model{len(names) + 1}")


def read_lod_table(path: Path, names: dict[str, str]) -> list[LodRow]:
    """The rows of one MERLIN table that sit at a position on a chromosome."""
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if header is None:
            raise InputError("A --lod file is empty")
        kind = table_kind(header)
        wanted = PARAMETRIC if kind == "parametric" else NONPARAMETRIC
        # The nonparametric table repeats PVALUE, so find each wanted column by
        # its first occurrence.
        columns = [header.index(name) for name in wanted]
        rows = []
        for cells in reader:
            if len(cells) <= max(columns):
                continue
            chrom = chromosome_text(cells[columns[0]])
            if chrom is None:
                continue
            rows.append(lod_row(kind, chrom, [cells[i] for i in columns[1:]], names))
    return rows


def lod_row(kind: str, chrom: str, cells: list[str], names: dict[str, str]) -> LodRow:
    """A row from the cells after CHR: position, model, then the scores."""
    position, model, *scores = cells
    try:
        value = float(position)
    except ValueError:
        raise InputError("A --lod file has a position that is not a number") from None
    cm = value * 100 if kind == "parametric" else value
    return LodRow(
        kind=kind,
        chrom=chrom,
        cm=round(cm, 4),
        model=model_name(model, names),
        values=tuple(number_text(score) for score in scores),
    )


def chromosome_order(chrom: str) -> int:
    """Sort key putting X after chromosome 22."""
    return 23 if chrom == "X" else int(chrom)


def read_lod_tables(paths: list[Path]) -> list[LodRow]:
    """The rows of every table, without exact repeats, by chromosome and position."""
    names: dict[str, str] = {}
    rows = [row for path in paths for row in read_lod_table(path, names)]
    unique = dict.fromkeys(rows)
    return sorted(
        unique,
        key=lambda r: (r.kind, r.model, chromosome_order(r.chrom), r.cm),
    )


def peak(rows: list[LodRow]) -> LodRow | None:
    """The row with the highest LOD, or None when no row has a numeric LOD."""
    scored = [(lod_value(row), row) for row in rows]
    scored = [(value, row) for value, row in scored if value is not None]
    return max(scored, key=lambda pair: pair[0])[1] if scored else None


def lod_value(row: LodRow) -> float | None:
    """A row's LOD (the nonparametric LOD is the second value), if finite."""
    text = row.values[0] if row.kind == "parametric" else row.values[1]
    try:
        value = float(text)
    except ValueError:
        return None
    return value if math.isfinite(value) else None
