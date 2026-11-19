"""`scripts/plink_check.py` on small synthetic trios, with PLINK 1.9 and plink2."""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parents[1] / "scripts" / "plink_check.py"

needs_plink = pytest.mark.skipif(
    shutil.which("plink") is None or shutil.which("plink2") is None,
    reason="needs plink (1.9) and plink2 on PATH",
)

MAP = """\
1 rs1 0.00 1000
1 rs2 1.00 2000
1 rs3 2.00 3000
23 rs4 0.00 4000
"""
FATHER = "F 1 0 0 1 1 1 2 1 1 2 2 2 2 "
MOTHER = "F 2 0 0 2 1 1 1 1 2 1 1 1 2 "


def write_files(directory: Path, child: str) -> Path:
    """`plink.ped` and `plink.map` for a trio whose son has the calls `child`."""
    directory.mkdir()
    (directory / "plink.map").write_text(MAP)
    lines = [FATHER, MOTHER, f"F 3 1 2 1 2 {child}"]
    (directory / "plink.ped").write_text("\n".join(lines) + "\n")
    return directory


def run_check(directory: Path, *flags: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-I", str(SCRIPT), "--plink", str(directory), *flags],
        check=False,
        capture_output=True,
        text=True,
    )


@needs_plink
def test_consistent_trio_passes(tmp_path):
    # Arrange
    directory = write_files(tmp_path / "plink", "1 2 1 2 1 2 2 2 ")

    # Act
    result = run_check(directory, "--mendel")

    # Assert
    assert result.returncode == 0, result.stdout
    assert "PLINK 1.9 --mendel: 0 errors: PASS" in result.stdout
    assert result.stdout.count("read as written") == 2


@needs_plink
def test_mendel_error_fails(tmp_path):
    # Arrange: rs1 is 1/1 x 1/1 in the parents but 2/2 in the son.
    directory = write_files(tmp_path / "plink", "2 2 1 2 1 2 2 2 ")

    # Act
    result = run_check(directory, "--mendel")

    # Assert
    assert result.returncode == 1
    assert "PLINK 1.9 --mendel: 1 errors: FAIL" in result.stdout


@needs_plink
def test_heterozygous_male_x_call_fails(tmp_path):
    # Arrange: the son is heterozygous at the X marker rs4.
    directory = write_files(tmp_path / "plink", "1 2 1 2 1 2 1 2 ")

    # Act
    result = run_check(directory)

    # Assert
    assert result.returncode == 1
    assert "PLINK 1.9 load: PLINK 1.9 `--file ...`: Warning" in result.stdout
