"""docs/tutorial.md: its shell blocks run as written and reach the planted LOD peak.

Each ```sh or ```bash block on the page has a comment above it, `<!-- tutorial: KIND -->`:

- `run`: run as written, in order, in one shell in a temporary directory.
- `install`: run with the local checkout in place of the GitHub URL.
- `skip-network`: needs the network, GitHub credentials or a downloaded file.
- `skip-external`: needs software that the test does not install (somalier).
- `skip-hpc`: a Slurm script or command; only checked to parse with `bash -n`.

The run needs MERLIN on PATH and skips without it, as tests/test_merlin_scripts.py does.
The clone in the page is replaced by a link to the checkout, which holds the same
scripts.
"""

import os
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
from simulate_family import (
    DOMINANT,
    SEED,
    SITE_CM,
    planted_segment,
    simulate_inheritance,
)

ROOT = Path(__file__).parents[1]
PAGE = ROOT / "docs" / "tutorial.md"

KINDS = {"run", "install", "skip-network", "skip-external", "skip-hpc"}
BLOCK = re.compile(
    r"(?:<!-- tutorial: (?P<kind>[\w-]+) -->\n)?```(?P<lang>sh|bash)\n(?P<code>.*?)```",
    re.DOTALL,
)
INSTALL_URL = re.compile(r"git\+(?:https|ssh)://\S+?(?=\")")

needs_tools = pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in ("uv", "merlin", "minx", "pedwipe")),
    reason="needs uv, merlin, minx and pedwipe (MERLIN 1.1.2) on PATH",
)


def tutorial_blocks() -> list[tuple[str | None, str]]:
    """Every shell block on the page as (kind, code); kind is None if unmarked."""
    text = PAGE.read_text()
    return [(m["kind"], m["code"]) for m in BLOCK.finditer(text)]


def test_every_shell_block_has_a_known_marker() -> None:
    # Arrange
    blocks = tutorial_blocks()

    # Act
    bad = [code.splitlines()[0] for kind, code in blocks if kind not in KINDS]

    # Assert
    assert blocks
    assert bad == []


def test_skipped_blocks_parse_as_shell() -> None:
    # Arrange
    skipped = [code for kind, code in tutorial_blocks() if kind and "skip" in kind]

    # Act
    failed = [
        code.splitlines()[0]
        for code in skipped
        if subprocess.run(["bash", "-n"], input=code, text=True, check=False).returncode
        != 0
    ]

    # Assert
    assert skipped
    assert failed == []


def test_page_has_no_em_dashes() -> None:
    # Arrange
    text = PAGE.read_text()

    # Act
    found = "\u2014" in text

    # Assert
    assert not found


def tutorial_script() -> str:
    """The runnable blocks as one script, with the local checkout for the install."""
    parts = []
    for kind, code in tutorial_blocks():
        if kind == "install":
            code = INSTALL_URL.sub(str(ROOT), code)
            assert str(ROOT) in code, "the install block has no git+ URL to replace"
        if kind in {"run", "install"}:
            parts.append(code)
    return "set -euo pipefail\n" + "\n".join(parts)


@needs_tools
def test_tutorial_commands_run_and_find_the_planted_peak(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "pylinkdatagen").symlink_to(ROOT, target_is_directory=True)
    bin_dir = tmp_path / "tool-bin"
    env = {k: v for k, v in os.environ.items() if k != "VIRTUAL_ENV"}
    env["UV_TOOL_DIR"] = str(tmp_path / "tools")
    env["UV_TOOL_BIN_DIR"] = str(bin_dir)
    env["PATH"] = f"{bin_dir}{os.pathsep}{env['PATH']}"

    # Act
    result = subprocess.run(
        ["bash", "-c", tutorial_script()],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )

    # Assert
    assert result.returncode == 0, result.stderr[-3000:]
    assert "linkdatagen" in result.stdout
    peaks = {
        fields[0]: (float(fields[1]), float(fields[2]))
        for line in result.stdout.splitlines()
        if len(fields := line.split()) == 3 and fields[0].endswith("-parametric.tbl")
    }
    top_lod, top_cm = peaks["merlin_1_dominant-parametric.tbl"]
    left, right = planted_segment(
        simulate_inheritance(np.random.default_rng(SEED)), DOMINANT
    )
    assert top_lod > 1.5
    assert left - SITE_CM <= top_cm <= right + SITE_CM
    assert all(lod < 0.5 for name, (lod, _) in peaks.items() if "_1_" not in name)
