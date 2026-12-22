"""`scripts/morgan_check.py` on small synthetic inputs."""

import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parents[1] / "scripts" / "morgan_check.py"

FAMILY = """\
F 1 0 0 1 1
F 2 0 0 2 1
F 3 1 2 1 1
F 4 0 0 2 1
F 5 3 4 1 1
"""
TRAIT = """\
F 1 0 0 1 2
F 2 0 0 2 1
F 3 1 2 1 2
"""
MAP = """\
CHROMOSOME\tMARKER\tPOSITION
5\t5:100:A:G\t1.1000
5\t5:200:A:G\t1.4000
5\t5:300:C:T\t1.6000
"""
# The end of an lm_markers run (MORGAN 2.9) on three markers. Rows with a number are
# trait positions between the markers, and `marker-<n>` rows are the markers.
MONTE_CARLO = """\
 === MCMC sampling completed ===

 LodScore estimates by Rao-Blackwellized computation:

 Trait pos #     position (Haldane cM)
   or marker        male     female       LodScore    StdErr

           1     -80.472    -80.472        -0.4480    0.0010
    marker-1       0.000      0.000        -2.0935    0.0577
           2       0.150      0.150        -1.9600    0.1168
    marker-2       0.300      0.300         0.9013    0.0576
           3       0.400      0.400         0.8680    0.1091
    marker-3       0.500      0.500         0.2751    0.0464
           4     140.172    140.172        -0.0007    0.0005


     hostname:  node
"""
EXACT = MONTE_CARLO.replace(
    " LodScore estimates by Rao-Blackwellized computation:",
    " LodScore by exact computation:",
)


def run_script(*args: str | Path) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *map(str, args)],
        capture_output=True,
        text=True,
        check=False,
    )


def test_pedigree_takes_the_affection_of_the_trait_file(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "family.ped").write_text(FAMILY)
    (tmp_path / "trait.ped").write_text(TRAIT)
    out = tmp_path / "out.ped"

    # Act
    result = run_script(
        "pedigree",
        "--ped",
        tmp_path / "family.ped",
        "--trait",
        tmp_path / "trait.ped",
        "--out",
        out,
    )

    # Assert: members 4 and 5 are not in the trait file, so their status is unknown.
    assert result.returncode == 0, result.stderr
    assert out.read_text() == (
        "F 1 0 0 1 2\nF 2 0 0 2 1\nF 3 1 2 1 2\nF 4 0 0 2 0\nF 5 3 4 1 0\n"
    )
    assert "5 individuals, 3 with a known affection status" in result.stdout


def test_pedigree_stops_when_a_child_comes_before_a_parent(tmp_path: Path) -> None:
    # Arrange: the child 3 is on the first line.
    lines = FAMILY.splitlines()
    (tmp_path / "family.ped").write_text("\n".join([lines[2], *lines[:2]]) + "\n")
    (tmp_path / "trait.ped").write_text(TRAIT)
    out = tmp_path / "out.ped"

    # Act
    result = run_script(
        "pedigree",
        "--ped",
        tmp_path / "family.ped",
        "--trait",
        tmp_path / "trait.ped",
        "--out",
        out,
    )

    # Assert
    assert result.returncode == 1
    assert "3 comes before its parent 1" in result.stderr
    assert not out.exists()


@pytest.mark.parametrize("output", [MONTE_CARLO, EXACT], ids=["monte_carlo", "exact"])
def test_lods_gives_each_marker_its_lod(tmp_path: Path, output: str) -> None:
    # Arrange
    (tmp_path / "lm_markers.out").write_text(output)
    (tmp_path / "merlin.map").write_text(MAP)
    out = tmp_path / "lods.tsv"

    # Act
    result = run_script(
        "lods",
        "--output",
        tmp_path / "lm_markers.out",
        "--map",
        tmp_path / "merlin.map",
        "--out",
        out,
    )

    # Assert: the rows of the trait positions between the markers are left out.
    assert result.returncode == 0, result.stderr
    assert out.read_text() == (
        "chrom\tcm\tmarker\tlod\n"
        "5\t1.1000\t5:100:A:G\t-2.0935\n"
        "5\t1.4000\t5:200:A:G\t0.9013\n"
        "5\t1.6000\t5:300:C:T\t0.2751\n"
    )
    assert "3 markers, maximum LOD 0.901" in result.stdout


def test_lods_stops_when_the_map_has_another_marker_count(tmp_path: Path) -> None:
    # Arrange: the map has two of the three markers.
    (tmp_path / "lm_markers.out").write_text(MONTE_CARLO)
    (tmp_path / "merlin.map").write_text("".join(MAP.splitlines(keepends=True)[:3]))

    # Act
    result = run_script(
        "lods",
        "--output",
        tmp_path / "lm_markers.out",
        "--map",
        tmp_path / "merlin.map",
        "--out",
        tmp_path / "lods.tsv",
    )

    # Assert
    assert result.returncode == 1
    assert "a LOD for 3 markers" in result.stderr
    assert "has 2 markers" in result.stderr


def test_lods_stops_when_lm_markers_printed_no_lod_table(tmp_path: Path) -> None:
    # Arrange: lm_markers stopped before the LOD table.
    (tmp_path / "lm_markers.out").write_text(" Program quitting\n")
    (tmp_path / "merlin.map").write_text(MAP)

    # Act
    result = run_script(
        "lods",
        "--output",
        tmp_path / "lm_markers.out",
        "--map",
        tmp_path / "merlin.map",
        "--out",
        tmp_path / "lods.tsv",
    )

    # Assert
    assert result.returncode == 1
    assert "expected one LOD table" in result.stderr
