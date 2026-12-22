"""MORGAN files: r997's `-prog mo` (linkdatagen.pl `print_MORGAN`).

Each chromosome gets a parameter file `morgan_<chr>_<stem>.par`, a pedigree file `.ped`
and a marker file `.mar`, and `runmorgan.sh` runs `lm_markers` on every parameter file.
The trait is a rare dominant one at every interval midpoint, so only the penetrances
and the disease allele frequency need an analysis-specific setting.
"""

import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.output import write_lines
from pylinkdatagen.writers.common import (
    LinkageData,
    allele_one_frequency,
    individual_calls,
)
from pylinkdatagen.writers.merlin import chromosome_label

SEED_FILE = "input.seeds"
RUN_SCRIPT = "runmorgan.sh"
SEEDS = (
    "set sampler seeds  0x46777249 0xcf3dbd61",
    "set sampler seeds  0xc28e1359 0x81239ee9",
    "set sampler seeds  0xc1cda0f9 0xc81f30ae",
)
FREQUENCY_FLOOR = 0.0001
# The extension of the pedigree file that MORGAN writes in its own order.
ORDERED_PEDIGREE = "oped"

# Printed call by code + 1 (missing, AA, AB, BB); each call ends in a tab.
CALL_TEXT = np.array(["0 0\t", "1 1\t", "1 2\t", "2 2\t"])
CALL_WIDTH = 4
# MORGAN 2.9 stops on a line of more than 2000 characters (MAXLINLEN in its
# Headers/limdefs.h) and reads a new line as a space, so long lines are broken.
LINE_WIDTH = 1000
# MORGAN 2.9 reads at most this many markers (MAX_MARK and MAX_LOC in limdefs.h).
MARKER_LIMIT = 500


@dataclass(frozen=True)
class MorganParameters:
    """The analysis settings of the `.par` files, r997's values by default.

    `penetrances` are the three genotype penetrances, as printed. `disease_freqs` are
    the two trait allele frequencies, as printed.
    """

    penetrances: str = "0.05 0.9 0.9"
    disease_freqs: str = "0.9999  0.0001"
    iterations: int = 30000
    burn_in: int = 1000
    l_sampler_probability: float = 0.2


def morgan_name(chrom: int, stem: str, ext: str) -> str:
    return f"morgan_{chrom}_{stem}.{ext}"


def parameter_lines(
    chrom: int,
    stem: str,
    pedigree_size: int,
    parameters: MorganParameters,
    r997: bool = False,
) -> list[str]:
    """One chromosome's `.par` file.

    The port names an output pedigree file, which r997 does not (divergence 73).
    MORGAN writes the pedigree there in its own order, and stops without the name,
    when the input lists a child before a parent. `overwrite` lets a second run
    replace the file, because MORGAN stops on an output file that exists.
    """
    ordered = (
        []
        if r997
        else [
            f"output overwrite pedigree file '{morgan_name(chrom, stem, ORDERED_PEDIGREE)}'"
        ]
    )
    return [
        f"input pedigree file '{morgan_name(chrom, stem, 'ped')}'",
        *ordered,
        f"input seed file '{SEED_FILE}'",
        f"input pedigree size {pedigree_size}",
        "input pedigree record names 3 integers 2",
        f"input marker data file '{morgan_name(chrom, stem, 'mar')}'",
        "map trait 1 all interval proportions 0.5",
        "set trait data discrete",
        f"set incomplete penetrances {parameters.penetrances}",
        "select all markers traits 1",
        "select all markers traits 1",
        f"set trait 1 freqs {parameters.disease_freqs}",
        "sample by scan",
        f"set L-sampler probability {parameters.l_sampler_probability:g}",
        f"set MC iterations {parameters.iterations}",
        f"set burn-in iterations {parameters.burn_in}",
    ]


def pedigree_lines(data: LinkageData) -> list[str]:
    """The `.ped` file: a rule line, then every pedigree row without the family."""
    return ["****************"] + [
        "".join(f"{field} " for field in row[1:6]) for row in data.pedigree.rows()
    ]


def frequency_pair(freq: float, r997: bool) -> tuple[str, str]:
    """Allele 1 and 2 frequencies as printed.

    r997 rounds to two decimals and prints 0.01 and 0.99 for a frequency of 0 (0.99 and
    0.01 for 1), so rare alleles print as 0.00 (divergence 6). The port prints four
    decimals, kept between 0.0001 and 0.9999.
    """
    if r997:
        if freq <= 0:
            return "0.01", "0.99"
        if freq >= 1:
            return "0.99", "0.01"
        first = float(f"{freq:.2f}")
        return f"{first:.2f}", f"{1 - first:.15g}"
    first = f"{min(max(freq, FREQUENCY_FLOOR), 1 - FREQUENCY_FLOOR):.4f}"
    return first, f"{1 - float(first):.4f}"


def r997_positions(cm: list[float]) -> list[str]:
    return [f"{value:.2f}" for value in cm]


def rising_positions(cm: list[float]) -> list[str]:
    """Positions as `%1.2f`, with more decimals where a neighbour prints the same.

    MORGAN reads equal neighbours as no recombination, so the written values rise.
    """
    texts: list[str] = []
    previous = float("-inf")
    for value in cm:
        text = f"{value:.2f}"
        for decimals in (4, 6, 8):
            if float(text) > previous:
                break
            text = f"{value:.{decimals}f}"
        if float(text) <= previous:
            text = f"{previous + 1e-8:.8f}"
        previous = float(text)
        texts.append(text)
    return texts


def broken_line(pieces: Sequence[str], width: int = LINE_WIDTH) -> list[str]:
    """`pieces` joined into lines of at most `width` characters, broken between pieces."""
    lines: list[str] = []
    current = ""
    for piece in pieces:
        if current and len(current) + len(piece) > width:
            lines.append(current)
            current = ""
        current += piece
    return [*lines, current]


def call_pieces(calls: str) -> list[str]:
    """One individual's calls of `individual_calls`, one piece for each marker."""
    return [calls[i : i + CALL_WIDTH] for i in range(0, len(calls), CALL_WIDTH)]


def marker_lines(data: LinkageData, chrom: int, r997: bool) -> list[str]:
    """The `.mar` file: map, frequencies, then the calls of each genotyped person.

    r997 writes the positions on one line and each person's calls on one line. The
    port breaks these lines, because MORGAN stops on a long line (divergence 72).
    """
    rows = data.slot_rows(chrom)
    markers = data.markers[rows]
    freq = allele_one_frequency(markers["freq"].to_numpy(), data.freq_allele)
    cm = markers["cm"].to_list()
    texts = r997_positions(cm) if r997 else rising_positions(cm)
    width = sys.maxsize if r997 else LINE_WIDTH
    lines = broken_line(["map marker positions ", *(f"{t} " for t in texts)], width)
    lines.append("")
    for number, p in enumerate(freq, start=1):
        first, second = frequency_pair(float(p), r997)
        lines.append(f"set markers {number} freq {first} {second}")
    lines += ["", "", f"set markers {len(rows)} data "]
    calls = individual_calls(data, rows, CALL_TEXT)
    genotyped = set(data.genotyped)
    for i, row in enumerate(data.pedigree.rows()):
        if i in genotyped:
            lines += broken_line([f"{row[1]} ", *call_pieces(calls[i])], width)
    return lines


def marker_limit_warning(data: LinkageData) -> str | None:
    """One warning naming the chromosomes with more markers than MORGAN 2.9 reads."""
    over = [
        f"{chromosome_label(c)} ({len(data.slot_rows(c))})"
        for c in data.chromosomes
        if len(data.slot_rows(c)) > MARKER_LIMIT
    ]
    if not over:
        return None
    return (
        f"MORGAN 2.9 reads at most {MARKER_LIMIT} markers on a chromosome, and more "
        f"were selected on {', '.join(over)}. Select fewer markers with a larger "
        "--binsize, or build MORGAN with larger MAX_MARK and MAX_LOC values in its "
        "Headers/limdefs.h"
    )


def check_unique_names(pedigree: pl.DataFrame) -> None:
    """Stop if one IID is in two families: the MORGAN files hold no family ID."""
    families: dict[str, str] = {}
    for fid, iid, *_ in pedigree.iter_rows():
        first = families.setdefault(iid, fid)
        if first != fid:
            raise InputError(
                f"individual {iid} is in families {first} and {fid}, and MORGAN files "
                "name individuals without a family. Give each individual a name that "
                "no other family uses, or leave out --prog morgan"
            )


MAX_NAME_LENGTH = 15
BAD_NAME_CHARACTERS = "'\"#,"


def check_name_characters(pedigree: pl.DataFrame) -> None:
    """Stop on an IID with a character that MORGAN cannot read in a name."""
    for iid in pedigree["iid"]:
        for character in BAD_NAME_CHARACTERS:
            if character in iid:
                raise InputError(
                    f"individual {iid} has the character {character} in its name, "
                    "which MORGAN cannot read. Rename the individual in the pedigree "
                    "file, or leave out --prog morgan"
                )


def check_truncated_names(pedigree: pl.DataFrame) -> None:
    """Stop if two IIDs share their first 15 characters, which MORGAN keeps."""
    seen: dict[str, str] = {}
    for iid in dict.fromkeys(pedigree["iid"]):
        first = seen.setdefault(iid[:MAX_NAME_LENGTH], iid)
        if first != iid:
            raise InputError(
                f"individuals {first} and {iid} have the same first "
                f"{MAX_NAME_LENGTH} characters, and MORGAN keeps only those. Give "
                "them names that differ within the first "
                f"{MAX_NAME_LENGTH} characters, or leave out --prog morgan"
            )


def check_morgan_names(pedigree: pl.DataFrame) -> None:
    """Every check of the names that the MORGAN files use."""
    check_unique_names(pedigree)
    check_name_characters(pedigree)
    check_truncated_names(pedigree)


def chromosomes_with_markers(data: LinkageData) -> tuple[int, ...]:
    return tuple(c for c in data.chromosomes if len(data.slot_rows(c)))


def remove_stale_files(
    directory: Path, data: LinkageData, written: Sequence[int]
) -> None:
    """Delete the files of an earlier run for each asked chromosome not written."""
    for chrom in data.asked:
        if chrom not in written:
            for ext in ("par", "ped", "mar", ORDERED_PEDIGREE):
                (directory / morgan_name(chrom, data.stem, ext)).unlink(missing_ok=True)


def write_morgan(
    directory: Path,
    data: LinkageData,
    parameters: MorganParameters | None = None,
    r997: bool = False,
) -> None:
    """Write `input.seeds`, `runmorgan.sh` and the three files of each chromosome.

    With `r997`, frequencies print as r997 does (divergence 6).
    """
    parameters = parameters or MorganParameters()
    check_morgan_names(data.pedigree)
    directory.mkdir(parents=True, exist_ok=True)
    written = data.chromosomes if r997 else chromosomes_with_markers(data)
    if not r997:
        remove_stale_files(directory, data, written)
    write_lines(directory / SEED_FILE, SEEDS)
    write_lines(
        directory / RUN_SCRIPT,
        (f"lm_markers {morgan_name(c, data.stem, 'par')}" for c in written),
    )
    for chrom in written:
        size = data.pedigree.height
        write_lines(
            directory / morgan_name(chrom, data.stem, "par"),
            parameter_lines(chrom, data.stem, size, parameters, r997),
        )
        write_lines(
            directory / morgan_name(chrom, data.stem, "ped"), pedigree_lines(data)
        )
        write_lines(
            directory / morgan_name(chrom, data.stem, "mar"),
            marker_lines(data, chrom, r997),
        )


def number_list(text: str, count: int, name: str) -> str:
    """`count` probabilities from `text`, separated by commas or spaces, as one string."""
    parts = text.replace(",", " ").split()
    try:
        values = [float(part) for part in parts]
    except ValueError:
        values = []
    if len(values) != count or not all(0 <= v <= 1 for v in values):
        raise InputError(
            f"{name} needs {count} numbers from 0 to 1, separated by commas; got {text!r}"
        )
    return " ".join(parts)


def morgan_parameters(
    penetrances: str | None = None,
    disease_freqs: str | None = None,
    iterations: int | None = None,
    burn_in: int | None = None,
) -> MorganParameters:
    """r997's settings, with those given replaced; a bad value stops the run."""
    default = MorganParameters()
    return MorganParameters(
        penetrances=default.penetrances
        if penetrances is None
        else number_list(penetrances, 3, "--morgan-penetrances"),
        disease_freqs=default.disease_freqs
        if disease_freqs is None
        else number_list(disease_freqs, 2, "--morgan-disease-freqs"),
        iterations=default.iterations if iterations is None else iterations,
        burn_in=default.burn_in if burn_in is None else burn_in,
    )
