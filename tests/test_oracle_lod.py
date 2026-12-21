"""The LOD tier of scripts/oracle.py: MERLIN in the oracle image on r997 and port outputs.

The unit tests need nothing. The oracle test runs family A through the tier when
podman, an oracle image with MERLIN and the cached `_exact` run are present, and skips
otherwise.
"""

import shutil
import subprocess
from pathlib import Path

import lod_check
import oracle
import polars as pl
import pytest
from oracle_support import oracle_run_dir


def lods(markers: list[str], values: list[float]) -> pl.DataFrame:
    return pl.DataFrame({"chrom": "1", "marker": markers, "lod": values})


def test_lod_differences_ignores_equal_values_and_minus_infinity() -> None:
    # Arrange
    a = lods(["m1", "m2"], [1.5, float("-inf")])
    b = lods(["m1", "m2"], [1.5, float("-inf")])

    # Act
    differing = lod_check.lod_differences(a, b, 0.0)

    # Assert
    assert differing.height == 0


def test_lod_differences_reports_changed_and_missing_markers() -> None:
    # Arrange
    a = lods(["m1", "m2", "m3"], [1.0, 2.0, 3.0])
    b = lods(["m1", "m2", "m4"], [1.0, 2.5, 3.0])

    # Act
    differing = lod_check.lod_differences(a, b, 0.1)

    # Assert
    assert sorted(differing["marker"].to_list()) == ["m2", "m3", "m4"]


def test_lod_differences_accepts_a_difference_within_the_tolerance() -> None:
    # Arrange
    a = lods(["m1"], [1.0])
    b = lods(["m1"], [1.0005])

    # Act
    differing = lod_check.lod_differences(a, b, 0.001)

    # Assert
    assert differing.height == 0


def image_has_merlin() -> bool:
    if shutil.which("podman") is None:
        return False
    found = subprocess.run(
        ["podman", "run", "--rm", oracle.IMAGE, "which", "merlin"],
        capture_output=True,
        check=False,
    )
    return found.returncode == 0


@pytest.mark.oracle
def test_family_a_lods_agree_between_r997_and_the_port() -> None:
    # Arrange
    oracle_run_dir("illumina_famA_610_exact")
    if not image_has_merlin():
        pytest.skip("no oracle image with MERLIN; run scripts/oracle.py build")

    # Act
    agree = oracle.lod_family("A")

    # Assert
    assert agree


def test_differing_input_chromosomes_names_changed_and_missing_chromosomes(
    tmp_path: Path,
) -> None:
    # Arrange
    r997, port = tmp_path / "r997", tmp_path / "port"
    r997.mkdir()
    port.mkdir()
    for chrom in range(1, 23):
        for suffix in (".dat", ".map", ".ped", ".freq"):
            (r997 / f"merlin_{chrom}_famA{suffix}").write_text("same\n")
            if chrom != 3:
                text = "other\n" if (chrom == 5 and suffix == ".map") else "same\n"
                (port / f"merlin_{chrom}_famA{suffix}").write_text(text)

    # Act
    differing = oracle.differing_input_chromosomes(r997, port)

    # Assert
    assert differing == ["3", "5"]
