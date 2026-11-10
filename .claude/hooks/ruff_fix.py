#!/usr/bin/env -S uv run --no-project --quiet python
"""PostToolUse hook for Edit and Write: format and lint-fix an edited Python file.

Runs `ruff format` and `ruff check --fix` on the file when it is a `.py` file
inside the project. Remaining lint errors go to stderr with exit code 2, which
Claude Code feeds back to Claude. Silent (exit 0) otherwise.
"""

import json
import os
import subprocess
import sys
from pathlib import Path


def read_payload() -> dict:
    """Return the hook payload from stdin, or an empty dict if it is not JSON."""
    try:
        return json.load(sys.stdin)
    except json.JSONDecodeError:
        return {}


def project_dir(payload: dict) -> Path:
    """Locate the project root from the environment, falling back to the session cwd."""
    root = os.environ.get("CLAUDE_PROJECT_DIR") or payload.get("cwd") or os.getcwd()
    return Path(root).resolve()


def target_file(payload: dict, root: Path) -> Path | None:
    """Return the edited file when it is an existing .py file under root."""
    raw = payload.get("tool_input", {}).get("file_path")
    if not raw:
        return None
    path = Path(raw).resolve()
    if path.suffix != ".py" or not path.is_file() or not path.is_relative_to(root):
        return None
    return path


def ruff(root: Path, *args: str) -> subprocess.CompletedProcess[str]:
    """Run ruff through the project environment from the project root."""
    command = ["uv", "run", "--quiet", "ruff", *args]
    return subprocess.run(
        command, cwd=root, capture_output=True, text=True, check=False
    )


def main() -> int:
    """Format and fix the file; exit 2 with ruff's report if errors remain."""
    payload = read_payload()
    root = project_dir(payload)
    path = target_file(payload, root)
    if path is None:
        return 0
    formatted = ruff(root, "format", "--force-exclude", "--quiet", str(path))
    checked = ruff(
        root,
        "check",
        "--fix",
        "--force-exclude",
        "--output-format=concise",
        "--quiet",
        str(path),
    )
    failures = [result for result in (formatted, checked) if result.returncode != 0]
    if not failures:
        return 0
    report = "\n".join((result.stdout + result.stderr).strip() for result in failures)
    print(
        f"ruff reports problems in {path.relative_to(root)}:\n{report}", file=sys.stderr
    )
    return 2


if __name__ == "__main__":
    sys.exit(main())
