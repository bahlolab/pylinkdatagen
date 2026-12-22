"""docs/tutorial.md: its shell blocks run as written and reach the planted LOD peak.

Each shell block on the page (a fence tagged sh, bash, shell, console or zsh) has a
comment above it, `<!-- tutorial: KIND -->`:

- `run`: run as written, in order, in one shell in a temporary directory.
- `install`: run with the local checkout in place of the GitHub URL.
- `skip-network`: needs the network, GitHub credentials or a downloaded file.
- `skip-external`: needs software that the test does not install (somalier).
- `skip-hpc`: a Slurm script or command; only checked to parse with `bash -n`.

The run needs MERLIN on PATH and the network (PyPI, for the install and for the inline
dependencies of the scripts), and skips without them. The install uses the versions in
uv.lock and is always rebuilt from the current source. The clone in the page is
replaced by a link to the checkout, which holds the same scripts.
"""

import os
import re
import shlex
import shutil
import socket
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

pytestmark = [pytest.mark.docs, pytest.mark.xdist_group("tutorial")]

ROOT = Path(__file__).parents[1]
PAGE = ROOT / "docs" / "tutorial.md"

KINDS = {"run", "install", "skip-network", "skip-external", "skip-hpc"}
BLOCK = re.compile(
    r"(?:<!-- tutorial: (?P<kind>[\w-]+) -->\n)?```(?P<lang>sh|bash|shell|console|zsh)\n(?P<code>.*?)```",
    re.DOTALL,
)
INSTALL_URL = re.compile(r"pylinkdatagen==[\w.]+")


def network_available(host: str = "pypi.org", port: int = 443) -> bool:
    """Whether a TCP connection to PyPI opens within a few seconds."""
    try:
        with socket.create_connection((host, port), timeout=5):
            return True
    except OSError:
        return False


def tutorial_run_skip_reason() -> str | None:
    """Why the end-to-end run cannot happen here, or None if it can."""
    if any(shutil.which(tool) is None for tool in ("uv", "merlin", "minx", "pedwipe")):
        return "needs uv, merlin, minx and pedwipe (MERLIN 1.1.2) on PATH"
    if not network_available():
        return "needs the network (PyPI) to install the tool and its dependencies"
    return None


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


def tutorial_script(constraints: Path) -> str:
    """The runnable blocks as one script, with the local checkout for the install.

    The install is rebuilt every time (`uv` reuses a cached build of a local directory
    unless `pyproject.toml` changed) and pinned to the versions in `uv.lock`.
    """
    pinned = (
        f"uv tool install --reinstall --constraints {shlex.quote(str(constraints))}"
    )
    parts = []
    for kind, code in tutorial_blocks():
        if kind == "install":
            code = INSTALL_URL.sub(str(ROOT), code)
            assert str(ROOT) in code, (
                "the install block has no pinned package to replace"
            )
            assert "uv tool install" in code
            code = code.replace("uv tool install", pinned)
        if kind in {"run", "install"}:
            parts.append(code)
    return "set -euo pipefail\n" + "\n".join(parts)


@pytest.fixture(scope="module")
def tutorial_run(
    tmp_path_factory: pytest.TempPathFactory,
) -> subprocess.CompletedProcess[str]:
    """Run the tutorial's commands once in a temporary directory."""
    reason = tutorial_run_skip_reason()
    if reason:
        pytest.skip(reason)
    work = tmp_path_factory.mktemp("tutorial")
    constraints = work / "constraints.txt"
    subprocess.run(
        [
            "uv",
            "export",
            "--no-hashes",
            "--no-dev",
            "--no-emit-project",
            "--format",
            "requirements-txt",
            "--output-file",
            str(constraints),
        ],
        cwd=ROOT,
        check=True,
        capture_output=True,
    )
    (work / "pylinkdatagen").symlink_to(ROOT, target_is_directory=True)
    bin_dir = work / "tool-bin"
    env = {k: v for k, v in os.environ.items() if k != "VIRTUAL_ENV"}
    env["UV_TOOL_DIR"] = str(work / "tools")
    env["UV_TOOL_BIN_DIR"] = str(bin_dir)
    env["PATH"] = f"{bin_dir}{os.pathsep}{env['PATH']}"
    return subprocess.run(
        ["bash", "-c", tutorial_script(constraints)],
        cwd=work,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


def test_tutorial_commands_succeed(
    tutorial_run: subprocess.CompletedProcess[str],
) -> None:
    # Arrange
    result = tutorial_run

    # Act
    stdout, code = result.stdout, result.returncode

    # Assert
    assert code == 0, result.stderr[-3000:]
    assert "linkdatagen" in stdout


def test_tutorial_finds_the_planted_peak(
    tutorial_run: subprocess.CompletedProcess[str],
) -> None:
    # Arrange
    left, right = planted_segment(
        simulate_inheritance(np.random.default_rng(SEED)), DOMINANT
    )

    # Act
    peaks = {
        fields[0]: (float(fields[1]), float(fields[2]))
        for line in tutorial_run.stdout.splitlines()
        if len(fields := line.split()) == 3 and fields[0].endswith("-parametric.tbl")
    }

    # Assert
    top_lod, top_cm = peaks["merlin_1_dominant-parametric.tbl"]
    assert top_lod > 1.5
    assert left - SITE_CM <= top_cm <= right + SITE_CM
    assert all(lod < 0.5 for name, (lod, _) in peaks.items() if "_1_" not in name)
