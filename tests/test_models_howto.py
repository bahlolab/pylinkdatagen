"""docs/models.md: its marked shell blocks run with MERLIN on the simulated family.

Each shell block on the page that has a comment above it, `<!-- models: run -->`, is
run as written, in order, in one shell in the `merlin/` folder that `linkdatagen run`
writes for the dominant simulated family (the folder the tutorial leaves behind). The
test checks that every block exits 0 and that the expected files appear. It does not
check LOD values: the models on the page are placeholders.

The run skips unless `merlin`, `minx` and `pedwipe` (MERLIN 1.1.2) are on PATH.
"""

import re
import shutil
import subprocess
from pathlib import Path

import pytest
from simulate_family import pedigree_text, simulate
from typer.testing import CliRunner

from pylinkdatagen.cli import app

ROOT = Path(__file__).parents[1]
PAGE = ROOT / "docs" / "models.md"
BLOCK = re.compile(
    r"<!-- models: (?P<kind>[\w-]+) -->\n```(?:sh|bash)\n(?P<code>.*?)```",
    re.DOTALL,
)
BLOCK_DONE = "BLOCK_DONE"

EXPECTED_FILES = (
    "param.tbl",
    "merlin_1_dominant.err",
    "merlin_1_dominant-parametric.tbl",
    "model1-parametric.tbl",
    "sexclasses-parametric.tbl",
    "liability-parametric.tbl",
    "models-parametric.tbl",
    "affected_only-parametric.tbl",
    "nonparametric/np-nonparametric.tbl",
    "merlin-00000077-00001-parametric.tbl",
    "merlin-00000077-00005-parametric.tbl",
)

needs_merlin = pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in ("merlin", "minx", "pedwipe")),
    reason="needs merlin, minx and pedwipe (MERLIN 1.1.2) on PATH",
)


def page_blocks() -> list[str]:
    """The code of every block marked `run`, in page order."""
    return [m["code"] for m in BLOCK.finditer(PAGE.read_text()) if m["kind"] == "run"]


def test_every_shell_block_is_marked_run() -> None:
    # Arrange
    text = PAGE.read_text()
    fences = len(re.findall(r"^```(?:sh|bash|shell|console|zsh)$", text, re.MULTILINE))

    # Act
    marked = len(page_blocks())

    # Assert
    assert fences > 0
    assert marked == fences


def test_page_has_no_em_dashes() -> None:
    # Arrange
    text = PAGE.read_text()

    # Act
    found = "—" in text

    # Assert
    assert not found


@pytest.fixture(scope="module")
def merlin_folder(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The `merlin/` folder of a `linkdatagen run` on the dominant family."""
    directory = tmp_path_factory.mktemp("models_howto")
    sim = simulate(directory)
    ped = directory / "dominant.ped"
    ped.write_text(pedigree_text(sim.status["dominant"]))
    out = directory / "run"
    args = [
        "run",
        "--ped", str(ped),
        "--vcf", str(sim.vcf),
        "--annot", str(sim.annot),
        "--pop", "ALL",
        "--out", str(out),
    ]  # fmt: skip
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, result.output
    return out


@pytest.fixture(scope="module")
def page_run(merlin_folder: Path) -> subprocess.CompletedProcess[str]:
    """Run the page's blocks once, from the folder above `run/merlin`."""
    parts = []
    for code in page_blocks():
        parts.append(code)
        parts.append(f"echo {BLOCK_DONE}\n")
    script = "set -euo pipefail\n" + "".join(parts)
    return subprocess.run(
        ["bash", "-c", script],
        cwd=merlin_folder.parent,
        capture_output=True,
        text=True,
        check=False,
    )


@needs_merlin
def test_every_block_exits_zero(page_run: subprocess.CompletedProcess[str]) -> None:
    # Arrange
    expected = len(page_blocks())

    # Act
    done = page_run.stdout.count(BLOCK_DONE)

    # Assert
    assert page_run.returncode == 0, page_run.stderr[-3000:]
    assert done == expected


@needs_merlin
def test_expected_output_files_appear(
    page_run: subprocess.CompletedProcess[str], merlin_folder: Path
) -> None:
    # Arrange
    merlin = merlin_folder / "merlin"

    # Act
    missing = [name for name in EXPECTED_FILES if not (merlin / name).is_file()]

    # Assert
    assert page_run.returncode == 0, page_run.stderr[-3000:]
    assert missing == []


@needs_merlin
def test_every_model_file_was_recognised(
    page_run: subprocess.CompletedProcess[str],
) -> None:
    # Arrange
    out = page_run.stdout

    # Act
    counts = re.findall(r"(\d+) models recognized", out)

    # Assert
    assert counts == ["1", "1", "1", "3", "1"]


@needs_merlin
def test_error_check_ran_once_and_nonparametric_folder_has_no_parametric_table(
    page_run: subprocess.CompletedProcess[str], merlin_folder: Path
) -> None:
    # Arrange
    merlin = merlin_folder / "merlin"

    # Act
    error_files = sorted(p.name for p in merlin.glob("*.err"))
    parametric = list((merlin / "nonparametric").glob("*-parametric.tbl"))

    # Assert
    assert page_run.returncode == 0, page_run.stderr[-3000:]
    assert error_files == ["merlin_1_dominant.err"]
    assert parametric == []
