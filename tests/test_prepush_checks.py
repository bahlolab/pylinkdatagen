"""The pre-push script picks the docs path only when every changed path is Markdown."""

import os
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parents[1] / "scripts" / "prepush_checks.sh"


def git(repo: Path, *args: str) -> str:
    return subprocess.run(
        ["git", "-C", str(repo), *args], check=True, capture_output=True, text=True
    ).stdout.strip()


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    git(tmp_path, "init", "-q")
    git(tmp_path, "config", "user.email", "t@example.org")
    git(tmp_path, "config", "user.name", "t")
    (tmp_path / "a.md").write_text("a\n")
    (tmp_path / "old.py").write_text("x = 1\n")
    git(tmp_path, "add", ".")
    git(tmp_path, "commit", "-qm", "base")
    return tmp_path


def mode(repo: Path, refs: dict[str, str]) -> str:
    env = {k: v for k, v in os.environ.items() if not k.startswith("PRE_COMMIT_")}
    env |= {"PREPUSH_PRINT_MODE": "1", **refs}
    out = subprocess.run(
        ["bash", str(SCRIPT)],
        cwd=repo,
        env=env,
        check=True,
        capture_output=True,
        text=True,
    )
    return out.stdout.strip()


def push_refs(repo: Path) -> dict[str, str]:
    git(repo, "add", "-A")
    git(repo, "commit", "-qm", "change")
    return {
        "PRE_COMMIT_FROM_REF": git(repo, "rev-parse", "HEAD~1"),
        "PRE_COMMIT_TO_REF": "HEAD",
    }


def test_markdown_only_runs_docs(repo: Path) -> None:
    # Arrange
    (repo / "a.md").write_text("b\n")

    # Act
    result = mode(repo, push_refs(repo))

    # Assert
    assert result == "docs"


def test_deleted_python_file_runs_full(repo: Path) -> None:
    (repo / "a.md").write_text("b\n")
    (repo / "old.py").unlink()

    assert mode(repo, push_refs(repo)) == "full"


def test_code_only_runs_full(repo: Path) -> None:
    (repo / "old.py").write_text("x = 2\n")

    assert mode(repo, push_refs(repo)) == "full"


def test_unset_refs_run_full(repo: Path) -> None:
    assert mode(repo, {}) == "full"
