"""BRLMM and CRLMM call matrices: Affymetrix calls and vcf2linkdatagen output.

Follows r997 `read_in_brlmm` (linkdatagen.pl L1940-2007). Each line is a marker ID
followed by one call per sample; whitespace separated, no header. BRLMM codes are
-1 (missing), 0, 1, 2; CRLMM codes are one higher. Differences from r997: blank lines
are skipped, and a short row or a call outside the code set is an error rather than
being counted as homozygous.
"""

from collections.abc import Sequence
from pathlib import Path

import numpy as np

from pylinkdatagen.errors import InputError
from pylinkdatagen.model import CallTallies, Genotypes

AFFY_MARKER = "SNP_A"
CODES = (-1, 0, 1, 2)


def read_call_lines(
    path: Path, columns: Sequence[int], affy_only: bool
) -> tuple[list[str], list[list[str]]]:
    """Marker IDs and the requested call columns (1-based after the ID), as text."""
    ids = []
    rows = []
    with path.open() as handle:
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
    return ids, rows


def to_codes(
    rows: list[list[str]], n_samples: int, crlmm: bool, path: Path
) -> np.ndarray:
    """Convert text calls to int8 BRLMM codes."""
    try:
        calls = np.array(rows, dtype=np.int16).reshape(len(rows), n_samples)
    except ValueError as err:
        raise InputError(f"Non-integer genotype call in {path}: {err}") from err
    if crlmm:
        calls -= 1
    if not np.isin(calls, CODES).all():
        bad = calls[~np.isin(calls, CODES)][0] + (1 if crlmm else 0)
        raise InputError(f"Genotype call {bad} in {path} is not a valid code.")
    return calls.astype(np.int8)


def tally(calls: np.ndarray) -> CallTallies:
    """Per-sample hom, het and missing counts over every row read."""
    return CallTallies(
        hom=((calls == 0) | (calls == 2)).sum(axis=0),
        het=(calls == 1).sum(axis=0),
        miss=(calls == -1).sum(axis=0),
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

    `affy_only` keeps only lines containing `SNP_A`, as r997 does for `-data a`.
    Tallies count every row read, before duplicate markers are collapsed; the last
    row of a duplicated marker wins.
    """
    ids, rows = read_call_lines(path, columns, affy_only)
    calls = to_codes(rows, len(columns), crlmm, path)
    keep = last_occurrences(ids)
    genotypes = Genotypes(
        marker_ids=np.array(ids, dtype=object)[keep],
        sample_ids=sample_ids,
        calls=calls[keep],
    )
    return genotypes, tally(calls)
