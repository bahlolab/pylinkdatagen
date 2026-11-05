"""PLINK text files: r997's `-prog pl` (linkdatagen.pl L5995-6141).

`plink.map` and `plink.ped` for every chromosome slot written, with X as chromosome
23. Fields are space-separated and every line ends with a space, as in r997. Allele 1
is allele A, so a call coded 0 prints as `1 1` and a missing call as `0 0`.

r997's `-plSim` (simulated founders drawn with Perl's `rand`) is not ported.
"""

from enum import StrEnum
from pathlib import Path

import numpy as np

from pylinkdatagen.io.output import write_lines
from pylinkdatagen.writers.common import LinkageData, individual_calls

CALL_TEXT = np.array(["0 0 ", "1 1 ", "1 2 ", "2 2 "])
"""Printed call by code + 1 (missing, AA, AB, BB)."""


class PlinkSamples(StrEnum):
    """Which pedigree rows `plink.ped` holds: r997's `-plOutput`."""

    GENOTYPED = "genotyped"
    """Genotyped rows only (r997's default)."""
    ALL = "allSamples"
    """Every row; ungenotyped rows have all calls missing."""
    FOUNDERS = "makeAllFounders"
    """Genotyped rows with parents set to 0, so all count as founders."""


def write_plink(
    directory: Path, data: LinkageData, samples: PlinkSamples = PlinkSamples.GENOTYPED
) -> None:
    """Write `plink.map` and `plink.ped` into `directory`."""
    directory.mkdir(parents=True, exist_ok=True)
    rows = data.written_rows()
    write_map(directory / "plink.map", data, rows)
    write_ped(directory / "plink.ped", data, rows, samples)


def write_map(path: Path, data: LinkageData, rows: np.ndarray) -> None:
    """`plink.map`: slot, rs name, position in cM (`%1.2f`) and in bp."""
    markers = data.markers[rows]
    write_lines(
        path,
        (
            f"{slot} {rsid} {cm:.2f} {pos} "
            for slot, rsid, cm, pos in markers.select(
                "slot", "rsid", "cm", "pos"
            ).iter_rows()
        ),
    )


def pedigree_fields(row: tuple[str, ...], samples: PlinkSamples) -> str:
    """The six pedigree columns, space-terminated, parents zeroed for FOUNDERS."""
    if samples is PlinkSamples.FOUNDERS:
        row = (row[0], row[1], "0", "0", row[4], row[5])
    return "".join(f"{field} " for field in row)


def write_ped(
    path: Path, data: LinkageData, rows: np.ndarray, samples: PlinkSamples
) -> None:
    """`plink.ped`: one line per included pedigree row, calls as allele pairs."""
    genotyped = set(data.genotyped)
    calls = individual_calls(data, rows, CALL_TEXT)
    write_lines(
        path,
        (
            pedigree_fields(row, samples) + text
            for i, (row, text) in enumerate(
                zip(data.pedigree.rows(), calls, strict=True)
            )
            if i in genotyped or samples is PlinkSamples.ALL
        ),
    )
