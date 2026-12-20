"""Tests of the mkdocs hook that renders command options as tables."""

import importlib.util
from pathlib import Path
from types import ModuleType

import pytest

HOOK = Path(__file__).resolve().parents[1] / "hooks" / "cli_docs.py"


@pytest.fixture(scope="module")
def cli_docs() -> ModuleType:
    spec = importlib.util.spec_from_file_location("cli_docs_hook", HOOK)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_escape_cell_shows_angle_brackets_as_text(cli_docs: ModuleType) -> None:
    # Arrange
    cell = "<CN0> and <DEL> alleles"

    # Act
    escaped = cli_docs.escape_cell(cell)

    # Assert
    assert escaped == "&lt;CN0&gt; and &lt;DEL&gt; alleles"


def test_escape_cell_leaves_code_spans_for_markdown_to_escape(
    cli_docs: ModuleType,
) -> None:
    # Arrange
    cell = "`<DEL>` or <NON_REF> with `a|b`"

    # Act
    escaped = cli_docs.escape_cell(cell)

    # Assert
    assert escaped == "`<DEL>` or &lt;NON_REF&gt; with `a\\|b`"


def test_table_escapes_angle_brackets_in_option_help(cli_docs: ModuleType) -> None:
    # Arrange
    rows = [["`--x`", "<CN0> alleles"]]

    # Act
    lines = cli_docs.table(None, ["Name", "Description"], rows)

    # Assert
    assert lines[2] == "| `--x` | &lt;CN0&gt; alleles |"
