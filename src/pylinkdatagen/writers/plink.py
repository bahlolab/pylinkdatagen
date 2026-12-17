"""PLINK text files: r997's `-prog pl` (linkdatagen.pl L5995-6141).

X is chromosome 23, every line ends with a space and allele 1 is allele A. r997's
`-plSim` (Perl `rand` founders) is not ported.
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

# Printed call by code + 1 (missing, AA, AB, BB).
CALL_TEXT = np.array(["0 0 ", "1 1 ", "1 2 ", "2 2 "])


class PlinkSamples(StrEnum):
    """Which pedigree rows `plink.ped` holds: r997's `-plOutput`."""

    GENOTYPED = "genotyped"
    ALL = "allSamples"
    FOUNDERS = "makeAllFounders"  # genotyped rows with parents set to 0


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
# `NCHROBS`: the panel size is unknown and PLINK 1.9 and plink2 accept any value.
NO_OBSERVATIONS = 0


def write_plink_frequencies(directory: Path, data: LinkageData) -> None:
    """`plink.frq` in PLINK 1.9 `--freq` layout (see docs/outputs.md).

    MAF is the panel frequency of A1 (allele A), which may be above 0.5.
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
