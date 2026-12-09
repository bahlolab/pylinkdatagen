"""The MERLIN bit-complexity count, its warning and its record in run.json."""

import json
import shutil
import subprocess
from pathlib import Path

import polars as pl
import pytest
from test_run import PEDIGREE, make_inputs, run_args
from typer.testing import CliRunner

from pylinkdatagen.cli import app
from pylinkdatagen.io.pedigree import COLUMNS
from pylinkdatagen.run.complexity import MERLIN_MAX_BITS, bit_warnings, family_bits

needs_merlin = pytest.mark.skipif(
    shutil.which("merlin") is None, reason="needs merlin (MERLIN 1.1.2) on PATH"
)


def nuclear_rows(fid: str, children: int, grandchildren: int = 0) -> list[list[str]]:
    """Rows for a founder couple with `children`; child 0 marries in and has more."""
    rows = [
        [fid, "P1", "0", "0", "1", "1"],
        [fid, "P2", "0", "0", "2", "1"],
    ]
    rows += [[fid, f"C{i}", "P1", "P2", "1", "1"] for i in range(children)]
    if grandchildren:
        rows.append([fid, "S", "0", "0", "2", "1"])
        rows += [[fid, f"G{i}", "C0", "S", "1", "1"] for i in range(grandchildren)]
    return rows


def pedigree_frame(rows: list[list[str]]) -> pl.DataFrame:
    return pl.DataFrame(rows, schema=dict.fromkeys(COLUMNS, pl.String), orient="row")


def pedigree_text(rows: list[list[str]]) -> str:
    return "".join(" ".join(row) + "\n" for row in rows)


def test_bits_are_twice_the_non_founders_minus_the_founders() -> None:
    # Arrange: 13 non-founders and 2 founders in one family, 3 and 2 in another.
    frame = pedigree_frame(nuclear_rows("BIG", 13) + nuclear_rows("SMALL", 3))

    # Act
    bits = family_bits(frame)

    # Assert
    assert bits == {"BIG": 2 * 13 - 2, "SMALL": 2 * 3 - 2}


def test_only_families_above_the_limit_get_a_warning() -> None:
    # Arrange
    bits = {"AT": MERLIN_MAX_BITS, "OVER": MERLIN_MAX_BITS + 2, "SMALL": 4}

    # Act
    warnings = bit_warnings(bits)

    # Assert
    assert len(warnings) == 1
    assert warnings[0].startswith("family OVER needs up to 26 bits")
    assert "24 bits" in warnings[0]
    assert "--bits:<n>" in warnings[0]
    assert "troubleshooting" in warnings[0]


def test_run_warns_about_a_large_family_and_records_the_counts(
    tmp_path: Path,
) -> None:
    # Arrange: the test pedigree's two founders and two children, plus 12 children
    # without genotypes, is 2 * 14 - 2 = 26 bits.
    extra = [["F", f"U{i}", "P1", "P2", "1", "1"] for i in range(12)]
    inputs = make_inputs(tmp_path, pedigree=PEDIGREE + pedigree_text(extra))

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    summary = json.loads((inputs["out"] / "run.json").read_text())
    assert result.exit_code == 0, result.output
    assert "Warning: family F needs up to 26 bits" in result.stderr
    assert summary["merlin_bits"] == {"F": 26}


def test_run_with_a_small_family_does_not_warn(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, pedigree=PEDIGREE)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    summary = json.loads((inputs["out"] / "run.json").read_text())
    assert result.exit_code == 0, result.output
    assert "bits" not in result.stderr
    assert summary["merlin_bits"] == {"F": 2}


def run_merlin(directory: Path, *options: str) -> str:
    """The output of MERLIN on the family written to `directory`."""
    return subprocess.run(
        ["merlin", *options, "-d", "t.dat", "-p", "t.ped", "-m", "t.map"],
        cwd=directory,
        capture_output=True,
        text=True,
        check=True,
    ).stdout


def merlin_bits(directory: Path, rows: list[list[str]]) -> tuple[int, bool]:
    """MERLIN's own bit count for a family, and whether plain `merlin` skips it.

    MERLIN prints the count only for a family it skips, so it is read from a run with
    `--bits:1`, which skips every family.
    """
    (directory / "t.ped").write_text("".join(" ".join(row) + " 1/2\n" for row in rows))
    (directory / "t.dat").write_text("A pheno\nM m1\n")
    (directory / "t.map").write_text("CHROMOSOME MARKER POSITION\n1 m1 1\n")
    skipped = "SKIPPED: Maximum complexity set at 24 bits" in run_merlin(directory)
    counted = run_merlin(directory, "--bits:1")
    line = next(line for line in counted.splitlines() if "Bits:" in line)
    return int(line.rsplit("Bits:", 1)[1]), skipped


@needs_merlin
def test_merlin_skips_a_family_just_above_24_bits_and_not_just_below(
    tmp_path: Path,
) -> None:
    # Arrange: 2n - f is 24 for 13 children and 26 for 14.
    below, above = nuclear_rows("F", 13), nuclear_rows("F", 14)

    # Act
    bits_below, skipped_below = merlin_bits(tmp_path, below)
    bits_above, skipped_above = merlin_bits(tmp_path, above)

    # Assert
    assert family_bits(pedigree_frame(below)) == {"F": bits_below} == {"F": 24}
    assert family_bits(pedigree_frame(above)) == {"F": bits_above} == {"F": 26}
    assert not skipped_below
    assert skipped_above


@needs_merlin
def test_merlin_counts_one_bit_fewer_for_a_founder_couple_with_grandchildren(
    tmp_path: Path,
) -> None:
    # Arrange: 2n - f is 25, one above the limit, but MERLIN counts 24 and runs it.
    rows = nuclear_rows("F", 12, grandchildren=2)

    # Act
    bits, skipped = merlin_bits(tmp_path, rows)

    # Assert
    assert family_bits(pedigree_frame(rows)) == {"F": 25}
    assert bits == 24
    assert not skipped
