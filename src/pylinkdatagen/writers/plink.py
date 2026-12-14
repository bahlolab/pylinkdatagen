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
from pylinkdatagen.writers.common import (
    LinkageData,
    allele_one_frequency,
    individual_calls,
)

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
    fields = data.markers[rows].select("slot", "rsid", "cm", "pos")
    write_lines(
        path,
        (
            f"{slot} {rsid} {cm:.2f} {pos} "
            for slot, rsid, cm, pos in fields.iter_rows()
        ),
    )


def pedigree_fields(row: tuple[str, ...], samples: PlinkSamples) -> str:
    """The six pedigree columns, space-terminated, parents zeroed for FOUNDERS."""
    if samples is PlinkSamples.FOUNDERS:
        row = (*row[:2], "0", "0", *row[4:])
    return "".join(f"{field} " for field in row)


def write_ped(
    path: Path, data: LinkageData, rows: np.ndarray, samples: PlinkSamples
) -> None:
    """`plink.ped`: one line per included pedigree row, calls as allele pairs."""
    keep_all = samples is PlinkSamples.ALL
    genotyped = set(data.genotyped)
    calls = individual_calls(data, rows, CALL_TEXT)
    pairs = zip(data.pedigree.rows(), calls, strict=True)
    write_lines(
        path,
        (
            pedigree_fields(row, samples) + text
            for i, (row, text) in enumerate(pairs)
            if keep_all or i in genotyped
        ),
    )


FREQUENCY_FILE = "plink.frq"
FREQUENCY_HEADER = "CHR SNP A1 A2 MAF NCHROBS"
NO_OBSERVATIONS = 0
"""`NCHROBS` of every marker. The panel's sample size is not known, and PLINK 1.9 and
plink2 read the file with any value."""


def write_plink_frequencies(directory: Path, data: LinkageData) -> None:
    """`plink.frq`: the panel frequency of allele 1 of each marker in `plink.map`.

    The layout is that of PLINK 1.9 `--freq`, which PLINK 1.9 reads with `--read-freq`
    and plink2 reads once every marker has both allele codes (see docs/outputs.md). A1 and A2 are the allele codes of `plink.ped` (1 is allele A, 2 is
    B), and MAF is the frequency of A1, which may be above 0.5.
    """
    directory.mkdir(parents=True, exist_ok=True)
    markers = data.markers[data.written_rows()]
    freq = allele_one_frequency(markers["freq"].to_numpy(), data.freq_allele)
    write_lines(
        directory / FREQUENCY_FILE,
        (
            f"{slot} {rsid} 1 2 {p:.6g} {NO_OBSERVATIONS}"
            for slot, rsid, p in zip(
                markers["slot"], markers["rsid"], freq, strict=True
            )
        ),
        header=FREQUENCY_HEADER,
    )
