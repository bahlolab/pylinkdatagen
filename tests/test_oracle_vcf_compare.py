"""The `.in` scripts and READMEs are known divergence 61 in `oracle_vcf.py compare`."""

from pathlib import Path

import pytest
from oracle_vcf import compare_readme, compare_script

from pylinkdatagen.writers.merlin import (
    PASTE_NOTE,
    R997_PASTE_NOTE,
    R997_RUN_ADVICE,
    RUN_ADVICE,
)

R997_SCRIPT = (
    "mv param.tbl temp.tbl\n"
    "merlin -d m.dat -p m.ped -f m.freq -m m.map --prefix m --error\n"
    "pedwipe -d m.dat -p m.ped -e m.err\n"
    "mv wiped.dat m.dat\n"
    "mv wiped.ped m.ped\n"
    "mv temp.tbl param.tbl\n"
    "merlin -d m.dat -p m.ped -f m.freq -m m.map --model param.tbl --prefix m> m.out\n"
    "rm wiped.freq\n"
)


def write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


@pytest.mark.divergence(61)
def test_compare_script_accepts_the_port_script_as_a_known_divergence(
    tmp_path: Path,
) -> None:
    # Arrange
    perl = write(tmp_path / "perl.in", R997_SCRIPT)
    port = write(tmp_path / "port.in", port_text())

    # Act
    report = compare_script(perl, port, "m.in")

    # Assert
    assert report.startswith("known divergence: m.in (divergence 61")


def port_text() -> str:
    """The port's script for a chromosome whose files are named `m`."""
    return (
        "ls param.tbl > /dev/null\n"
        "rm -rf wipe_m\n"
        "mkdir wipe_m\n"
        "(cd wipe_m && merlin -d ../m.dat -p ../m.ped -f ../m.freq -m ../m.map "
        "--prefix ../m --error && pedwipe -d ../m.dat -p ../m.ped -e ../m.err)\n"
        "mv wipe_m/wiped.dat m.dat\n"
        "mv wipe_m/wiped.ped m.ped\n"
        "rm -r wipe_m\n"
        "merlin -d m.dat -p m.ped -f m.freq -m m.map --model param.tbl --prefix m> m.out\n"
    )


def test_compare_script_fails_when_the_analysis_line_differs(tmp_path: Path) -> None:
    # Arrange
    perl = write(tmp_path / "perl.in", R997_SCRIPT)
    port = write(
        tmp_path / "port.in", port_text().replace("--prefix m>", "--pdf --prefix m>")
    )

    # Act
    report = compare_script(perl, port, "m.in")

    # Assert
    assert report == "DIFF: m.in (analysis lines differ)"


def test_compare_script_fails_when_the_error_check_differs(tmp_path: Path) -> None:
    # Arrange
    perl = write(tmp_path / "perl.in", R997_SCRIPT)
    port = write(
        tmp_path / "port.in",
        port_text().replace("--prefix ../m --error", "--prefix ../m"),
    )

    # Act
    report = compare_script(perl, port, "m.in")

    # Assert
    assert report == "DIFF: m.in (error check lines differ)"


def test_compare_script_reports_identical_scripts_as_the_same(tmp_path: Path) -> None:
    # Arrange
    perl = write(tmp_path / "perl.in", R997_SCRIPT)
    port = write(tmp_path / "port.in", R997_SCRIPT)

    # Act
    report = compare_script(perl, port, "m.in")

    # Assert
    assert report == "same: m.in"


@pytest.mark.divergence(61)
def test_compare_readme_accepts_only_the_new_advice(tmp_path: Path) -> None:
    # Arrange
    old = f"top {R997_RUN_ADVICE}here\n{R997_PASTE_NOTE}bottom\n"
    new = f"top {RUN_ADVICE}here\n{PASTE_NOTE}bottom\n"
    perl = write(tmp_path / "perl.txt", old)
    port = write(tmp_path / "port.txt", new)
    other = write(tmp_path / "other.txt", new.replace("bottom", "changed"))

    # Act
    accepted = compare_readme(perl, port, "README.txt")
    rejected = compare_readme(perl, other, "README.txt")

    # Assert
    assert accepted is not None and "divergence 61" in accepted
    assert rejected is None


def test_compare_readme_reports_an_equal_readme_as_the_same(tmp_path: Path) -> None:
    # Arrange
    perl = write(tmp_path / "perl.txt", "same text\n")
    port = write(tmp_path / "port.txt", "same text\n")

    # Act
    report = compare_readme(perl, port, "genome/README.txt")

    # Assert
    assert report == "same: genome/README.txt"
