"""Keep docs/divergences.md and the divergence tests in step.

Every register entry marked Done needs at least one test marked
`@pytest.mark.divergence(n)`, and every such marker must name a Done entry. Tests
are found by reading the source, so the check holds when only some tests run.
"""

import ast
import re
from pathlib import Path

import pytest

pytestmark = pytest.mark.docs

ROOT = Path(__file__).parent.parent
REGISTER = ROOT / "docs" / "divergences.md"
STATUSES = {"Done", "Planned"}


def register_statuses(path: Path) -> dict[int, str]:
    """Entry number to Status, from the register's table rows."""
    rows = re.findall(r"^\| (\d+) \|.*\| (\w+) \|$", path.read_text(), re.MULTILINE)
    return {int(n): status for n, status in rows}


def is_divergence_mark(node: ast.expr) -> bool:
    return (
        isinstance(node, ast.Call)
        and isinstance(node.func, ast.Attribute)
        and node.func.attr == "divergence"
        and ast.unparse(node.func.value) == "pytest.mark"
    )


def marked_divergences(tests: Path) -> dict[int, list[str]]:
    """Entry number to the tests marked with it, across every test module."""
    marked: dict[int, list[str]] = {}
    for module in sorted(tests.rglob("test_*.py")):
        for node in ast.walk(ast.parse(module.read_text())):
            if not isinstance(node, ast.FunctionDef):
                continue
            for mark in filter(is_divergence_mark, node.decorator_list):
                assert isinstance(mark, ast.Call)
                for arg in mark.args:
                    number = ast.literal_eval(arg)
                    marked.setdefault(number, []).append(f"{module.name}::{node.name}")
    return marked


def test_register_statuses_are_known():
    # Act
    statuses = register_statuses(REGISTER)

    # Assert
    assert statuses
    assert set(statuses.values()) <= STATUSES


def test_done_entries_have_tests():
    # Arrange
    done = {n for n, s in register_statuses(REGISTER).items() if s == "Done"}

    # Act
    marked = marked_divergences(ROOT / "tests")

    # Assert
    assert sorted(done - marked.keys()) == []


def test_marked_tests_name_done_entries():
    # Arrange
    done = {n for n, s in register_statuses(REGISTER).items() if s == "Done"}

    # Act
    marked = marked_divergences(ROOT / "tests")

    # Assert
    assert {n: t for n, t in marked.items() if n not in done} == {}
