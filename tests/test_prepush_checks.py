"""The pre-push script picks the docs path only when every changed path is Markdown.

The tests build a small git repository in a temporary folder. Every git command gets an
environment without the `GIT_*` variables. A git hook exports `GIT_DIR` and
`GIT_INDEX_FILE`, and with them a command meant for the temporary repository would write
to the repository that runs the hook.
"""

import os
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parents[1] / "scripts" / "prepush_checks.sh"


def isolated_env(extra: dict[str, str] | None = None) -> dict[str, str]:
    """The environment without git and pre-commit variables, and without user git config."""
    env = {
        name: value
        for name, value in os.environ.items()
        if not name.startswith(("GIT_", "PRE_COMMIT_"))
    }
    env |= {"GIT_CONFIG_GLOBAL": os.devnull, "GIT_CONFIG_NOSYSTEM": "1"}
    return env | (extra or {})


def git(repo: Path, *args: str) -> str:
    done = subprocess.run(
        ["git", "-C", str(repo), *args],
        env=isolated_env(),
        check=True,
        capture_output=True,
        text=True,
    )
    return done.stdout.strip()


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    git(tmp_path, "init", "-q")
    top = Path(git(tmp_path, "rev-parse", "--show-toplevel")).resolve()
    assert top == tmp_path.resolve(), (
        "git did not create the repository in the temporary folder"
    )
    git(tmp_path, "config", "user.email", "t@example.org")
    git(tmp_path, "config", "user.name", "t")
    (tmp_path / "a.md").write_text("a\n")
    (tmp_path / "old.py").write_text("x = 1\n")
    git(tmp_path, "add", ".")
    git(tmp_path, "commit", "-qm", "base")
    return tmp_path


def mode(repo: Path, refs: dict[str, str]) -> str:
    done = subprocess.run(
        ["bash", str(SCRIPT), "--print-mode"],
        cwd=repo,
        env=isolated_env(refs),
        check=True,
        capture_output=True,
        text=True,
    )
    return done.stdout.strip()


def commit_all(repo: Path) -> None:
    git(repo, "add", "-A")
    git(repo, "commit", "-qm", "change")


def last_commit_refs(repo: Path) -> dict[str, str]:
    """The variables that pre-commit sets for a push of the last commit."""
    return {
        "PRE_COMMIT_FROM_REF": git(repo, "rev-parse", "HEAD~1"),
        "PRE_COMMIT_TO_REF": git(repo, "rev-parse", "HEAD"),
    }


def test_markdown_only_runs_docs(repo: Path) -> None:
    # Arrange
    (repo / "a.md").write_text("b\n")
    commit_all(repo)
    refs = last_commit_refs(repo)

    # Act
    result = mode(repo, refs)

    # Assert
    assert result == "docs"


def test_deleted_python_file_runs_full(repo: Path) -> None:
    # Arrange
    (repo / "a.md").write_text("b\n")
    (repo / "old.py").unlink()
    commit_all(repo)
    refs = last_commit_refs(repo)

    # Act
    result = mode(repo, refs)

    # Assert
    assert result == "full"


def test_code_only_runs_full(repo: Path) -> None:
    # Arrange
    (repo / "old.py").write_text("x = 2\n")
    commit_all(repo)
    refs = last_commit_refs(repo)

    # Act
    result = mode(repo, refs)

    # Assert
    assert result == "full"


def test_file_renamed_to_markdown_runs_full(repo: Path) -> None:
    # Arrange: the old name of a renamed file is a changed path too.
    git(repo, "mv", "old.py", "old.md")
    commit_all(repo)
    refs = last_commit_refs(repo)

    # Act
    result = mode(repo, refs)

    # Assert
    assert result == "full"


def test_markdown_under_tests_runs_full(repo: Path) -> None:
    # Arrange: a Markdown file under tests/ can be test data.
    (repo / "tests").mkdir()
    (repo / "tests" / "expected.md").write_text("report\n")
    commit_all(repo)
    refs = last_commit_refs(repo)

    # Act
    result = mode(repo, refs)

    # Assert
    assert result == "full"


def test_markdown_under_src_runs_full(repo: Path) -> None:
    # Arrange: a Markdown file under src/ can be package data.
    (repo / "src").mkdir()
    (repo / "src" / "notes.md").write_text("text\n")
    commit_all(repo)
    refs = last_commit_refs(repo)

    # Act
    result = mode(repo, refs)

    # Assert
    assert result == "full"


def test_markdown_name_with_other_letters_runs_docs(repo: Path) -> None:
    # Arrange: git prints such a name in quotes unless core.quotePath is off.
    (repo / "café.md").write_text("text\n")
    commit_all(repo)
    refs = last_commit_refs(repo)

    # Act
    result = mode(repo, refs)

    # Assert
    assert result == "docs"


def test_markdown_push_with_a_staged_change_runs_full(repo: Path) -> None:
    # Arrange: the checks would read the staged page, not the pushed one.
    (repo / "a.md").write_text("b\n")
    commit_all(repo)
    refs = last_commit_refs(repo)
    (repo / "a.md").write_text("c\n")
    git(repo, "add", "a.md")

    # Act
    result = mode(repo, refs)

    # Assert
    assert result == "full"


def test_markdown_push_of_another_commit_runs_full(repo: Path) -> None:
    # Arrange: the pushed commit changes only Markdown, but the checked-out commit is a
    # later one, so the checks cannot read the pushed files.
    (repo / "a.md").write_text("b\n")
    commit_all(repo)
    refs = last_commit_refs(repo)
    (repo / "a.md").write_text("c\n")
    commit_all(repo)

    # Act
    result = mode(repo, refs)

    # Assert
    assert result == "full"


def test_unset_refs_run_full(repo: Path) -> None:
    # Act
    result = mode(repo, {})

    # Assert
    assert result == "full"


def test_unknown_commit_runs_full(repo: Path) -> None:
    # Arrange: the diff fails, because the first commit does not exist.
    refs = {"PRE_COMMIT_FROM_REF": "0" * 39 + "1", "PRE_COMMIT_TO_REF": "HEAD"}

    # Act
    result = mode(repo, refs)

    # Assert
    assert result == "full"


def test_empty_range_runs_full(repo: Path) -> None:
    # Arrange
    head = git(repo, "rev-parse", "HEAD")
    refs = {"PRE_COMMIT_FROM_REF": head, "PRE_COMMIT_TO_REF": head}

    # Act
    result = mode(repo, refs)

    # Assert
    assert result == "full"


def test_print_mode_needs_the_argument(
    repo: Path, tmp_path_factory: pytest.TempPathFactory
) -> None:
    # Arrange: an environment variable alone must not switch the checks off. A stand-in
    # `uv` that fails comes first on the PATH, so the real checks start and stop at once.
    bin_dir = tmp_path_factory.mktemp("bin")
    fake_uv = bin_dir / "uv"
    fake_uv.write_text("#!/bin/sh\nexit 3\n")
    fake_uv.chmod(0o755)
    env = isolated_env({"PREPUSH_PRINT_MODE": "1", "PATH": f"{bin_dir}:/usr/bin:/bin"})

    # Act
    done = subprocess.run(
        ["bash", str(SCRIPT)],
        check=False,
        cwd=repo,
        env=env,
        capture_output=True,
        text=True,
    )

    # Assert
    assert done.returncode == 3
    assert "prepush: full suite" in done.stdout


def test_git_commands_ignore_the_variables_of_a_hook(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange: a second repository stands in for the one that runs the hook.
    outer = tmp_path / "outer"
    inner = tmp_path / "inner"
    outer.mkdir()
    inner.mkdir()
    git(outer, "init", "-q")
    before = (outer / ".git" / "config").read_text()
    monkeypatch.setenv("GIT_DIR", str(outer / ".git"))
    monkeypatch.setenv("GIT_INDEX_FILE", str(outer / ".git" / "index"))
    monkeypatch.setenv("GIT_WORK_TREE", str(outer))

    # Act
    git(inner, "init", "-q")
    git(inner, "config", "user.name", "t")

    # Assert
    assert (inner / ".git").is_dir()
    assert (outer / ".git" / "config").read_text() == before
