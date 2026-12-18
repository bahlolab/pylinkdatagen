"""BRLMM and CRLMM call matrices: Affymetrix calls and vcf2linkdatagen output.

BRLMM codes are -1 (missing), 0, 1, 2; CRLMM codes are one higher. Unlike r997, blank
lines are skipped, and a short row or a call outside the code set is an error rather
than being counted as homozygous.
"""

from collections.abc import Sequence
from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.compressed import csv_source, open_source, open_text
from pylinkdatagen.model import MISSING, CallTallies, Genotypes

AFFY_MARKER = "SNP_A"
CODES = (MISSING, 0, 1, 2)


def separator(source: Path | bytes) -> str:
    """Tab if the first non-blank line has one, else space."""
    with open_source(source) as handle:
        for line in handle:
            if line.strip():
                return "\t" if "\t" in line else " "
    return " "


def read_call_columns(
    source: Path | bytes, columns: Sequence[int], affy_only: bool
) -> tuple[list[str], np.ndarray] | None:
    """Marker IDs and the requested call columns as int16, or None if a row is irregular."""
    wanted = sorted(set(columns))
    schema = {"column_0": pl.String} | {f"column_{c}": pl.Int16 for c in wanted}
    try:
        frame = pl.read_csv(
            source,
            separator=separator(source),
            has_header=False,
            columns=[0, *wanted],
            schema_overrides=schema,
            ignore_errors=True,
            truncate_ragged_lines=True,
            quote_char=None,
        )
    except pl.exceptions.PolarsError:
        return None
    frame = frame.filter(~pl.all_horizontal(pl.all().is_null()))
    if affy_only:
        frame = frame.filter(pl.col("column_0").str.contains(AFFY_MARKER, literal=True))
    if frame.null_count().sum_horizontal().item():
        return None
    matrix = frame.drop("column_0").to_numpy()
    calls = matrix[:, [wanted.index(c) for c in columns]]
    return frame["column_0"].to_list(), calls


def read_call_lines(
    path: Path, columns: Sequence[int], affy_only: bool
) -> tuple[list[str], list[list[str]], list[int]]:
    """Marker IDs, text call columns (1-based after the ID) and each row's line number."""
    ids = []
    rows = []
    lines = []
    with open_text(path) as handle:
        for n, line in enumerate(handle, start=1):
            if affy_only and AFFY_MARKER not in line:
                continue
            fields = line.split()
            if not fields:
                continue
            try:
                rows.append([fields[c] for c in columns])
            except IndexError:
                raise InputError(
                    f"Line {n} of {path} has {len(fields) - 1} calls; sample column "
                    f"{max(columns)} was requested."
                ) from None
            ids.append(fields[0])
            lines.append(n)
    return ids, rows, lines


def valid_codes(calls: np.ndarray) -> bool:
    return bool(np.isin(calls, CODES).all())


def to_codes(
    rows: list[list[str]], lines: list[int], n_samples: int, shift: int, path: Path
) -> np.ndarray:
    """Convert text calls, less `shift`, to int8 BRLMM codes."""
    try:
        calls = np.array(rows, dtype=np.int16).reshape(len(rows), n_samples) - shift
    except (ValueError, OverflowError):
        calls = None
    if calls is None or not valid_codes(calls):
        n, call = first_invalid_call(rows, lines, shift)
        allowed = ", ".join(str(code + shift) for code in CODES)
        raise InputError(
            f"Line {n} of {path} has genotype call {call!r}; calls must be one of "
            f"{allowed}."
        )
    return calls.astype(np.int8)


def is_code(call: str, shift: int) -> bool:
    try:
        return int(call) - shift in CODES
    except ValueError:
        return False


def first_invalid_call(
    rows: list[list[str]], lines: list[int], shift: int
) -> tuple[int, str]:
    """Line number and text of the first call outside the code set."""
    return next(
        (n, call)
        for row, n in zip(rows, lines, strict=True)
        for call in row
        if not is_code(call, shift)
    )


def read_calls(
    path: Path, columns: Sequence[int], affy_only: bool, crlmm: bool
) -> tuple[list[str], np.ndarray]:
    """Marker IDs and int8 BRLMM codes, by Polars where it can, else line by line."""
    shift = int(crlmm)
    # The decompressed bytes are freed before the fallback, which streams the file.
    fast = read_call_columns(csv_source(path), columns, affy_only)
    if fast is not None:
        ids, calls = fast
        calls = calls - shift
        if valid_codes(calls):
            return ids, calls.astype(np.int8)
    ids, rows, lines = read_call_lines(path, columns, affy_only)
    return ids, to_codes(rows, lines, len(columns), shift, path)


def tally(calls: np.ndarray) -> CallTallies:
    """Per-sample hom, het and missing counts over every row read."""
    return CallTallies(
        hom=((calls == 0) | (calls == 2)).sum(axis=0),
        het=(calls == 1).sum(axis=0),
        miss=(calls == MISSING).sum(axis=0),
        total=np.full(calls.shape[1], calls.shape[0]),
    )


def last_occurrences(ids: list[str]) -> np.ndarray:
    """Row indices keeping the last row of each repeated marker ID, in row order."""
    last = {marker: i for i, marker in enumerate(ids)}
    return np.fromiter(sorted(last.values()), dtype=np.int64, count=len(last))


def read_brlmm(
    path: Path,
    columns: Sequence[int],
    sample_ids: tuple[tuple[str, str], ...],
    *,
    affy_only: bool = False,
    crlmm: bool = False,
) -> tuple[Genotypes, CallTallies]:
    """Read a call matrix for the given 1-based sample columns.

    Tallies count every row read. The last row of a duplicated marker wins.
    """
    ids, calls = read_calls(path, columns, affy_only, crlmm)
    keep = last_occurrences(ids)
    genotypes = Genotypes(
        marker_ids=pl.Series("id", ids, dtype=pl.String).gather(keep),
        sample_ids=sample_ids,
        calls=calls[keep],
    )
    return genotypes, tally(calls)
