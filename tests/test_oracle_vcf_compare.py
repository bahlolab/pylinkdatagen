"""The `.in` scripts and READMEs are known divergence 61 in `oracle_vcf.py compare`."""

from pathlib import Path

import pytest
from oracle_vcf import compare_readme, compare_script

from pylinkdatagen.writers.merlin import PASTE_NOTE, R997_PASTE_NOTE

R997_SCRIPT = (
    "mv param.tbl temp.tbl\n"
    "merlin -d a.dat --error\n"
    "mv temp.tbl param.tbl\n"
    "merlin -d a.dat --model param.tbl --prefix a> a.out\n"
)


def write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


@pytest.mark.divergence(61)
def test_compare_script_accepts_a_new_check_step_with_the_same_analysis(
    tmp_path: Path,
) -> None:
    # Arrange
    perl = write(tmp_path / "perl.in", R997_SCRIPT)
    port = write(
        tmp_path / "port.in",
        "test -f param.tbl\nmkdir w\nmerlin -d a.dat --model param.tbl --prefix a> a.out\n",
    )

    # Act
    report = compare_script(perl, port, "a.in")

    # Assert
    assert report.startswith("known divergence: a.in (divergence 61")


def test_compare_script_fails_when_the_analysis_line_differs(tmp_path: Path) -> None:
    # Arrange
    perl = write(tmp_path / "perl.in", R997_SCRIPT)
    port = write(tmp_path / "port.in", "merlin -d a.dat --model param.tbl --pdf\n")

    # Act
    report = compare_script(perl, port, "a.in")

    # Assert
    assert report.startswith("DIFF: a.in")


@pytest.mark.divergence(61)
def test_compare_readme_accepts_only_the_new_paste_advice(tmp_path: Path) -> None:
    # Arrange
    perl = write(tmp_path / "perl.txt", f"top\n{R997_PASTE_NOTE}bottom\n")
    same = write(tmp_path / "same.txt", f"top\n{PASTE_NOTE}bottom\n")
    other = write(tmp_path / "other.txt", f"top\n{PASTE_NOTE}changed\n")

    # Act
    accepted = compare_readme(perl, same, "README.txt")
    rejected = compare_readme(perl, other, "README.txt")

    # Assert
    assert accepted is not None and "divergence 61" in accepted
    assert rejected is None
