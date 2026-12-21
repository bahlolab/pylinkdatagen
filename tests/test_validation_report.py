"""The validation table of docs/credits.md is the one scripts/validation_report.py writes."""

import importlib
import json
from pathlib import Path

import pytest

validation_report = importlib.import_module("validation_report")

pytestmark = pytest.mark.docs

ROOT = Path(__file__).parents[1]


def test_committed_validation_table_is_current() -> None:
    # Arrange
    page = (ROOT / "docs" / "credits.md").read_text()

    # Act
    expected = validation_report.splice(page, validation_report.section())

    # Assert
    assert page == expected, (
        "The validation table in docs/credits.md is out of date. "
        f"Regenerate it with: {validation_report.REGENERATE}"
    )


def test_every_scenario_has_a_row_and_a_result() -> None:
    # Arrange
    names = [s["name"] for s in validation_report.load_scenarios()]

    # Act
    text = validation_report.render()

    # Assert
    assert all(f"| `{name}` |" in text for name in names)


def test_scenario_without_a_test_says_so() -> None:
    # Arrange
    name = "scenario_nobody_tests"

    # Act
    result = validation_report.result_for(name, [])

    # Assert
    assert "no test compares the port" in result


def test_exact_scenario_with_a_finalreport_test_is_byte_for_byte() -> None:
    # Arrange
    stages = ["`run --finalreport`"]

    # Act
    result = validation_report.result_for("some_scenario_exact", stages)

    # Assert
    assert result.startswith("Whole run byte for byte")


def test_golden_file_records_its_date() -> None:
    # Arrange
    golden = json.loads((ROOT / "tests" / "oracle" / "golden.json").read_text())

    # Assert
    assert len(golden["created"]) == 10


def test_writer_stage_names_only_the_programs_the_test_writes() -> None:
    # Arrange
    sources = {m: (ROOT / "tests" / m).read_text() for m in validation_report.STAGES}
    runs = validation_report.oracle_runs_keys()

    # Act
    merlin_only = validation_report.stages_for("affy_wfhbs", sources, runs)
    both = validation_report.stages_for("affy_all", sources, runs)

    # Assert
    assert "MERLIN files" in merlin_only
    assert "MERLIN and PLINK files" not in merlin_only
    assert "MERLIN and PLINK files" in both


def test_writer_label_for_each_program_set() -> None:
    # Act
    labels = [
        validation_report.writer_label(p)
        for p in (("merlin",), ("plink",), ("merlin", "plink"))
    ]

    # Assert
    assert labels == ["MERLIN files", "PLINK files", "MERLIN and PLINK files"]


def test_options_cover_every_linkdatagen_step() -> None:
    # Arrange
    scenarios = {s["name"]: s for s in validation_report.load_scenarios()}
    scenario = scenarios["illumina_famT_610_pophet_exact"]

    # Act
    options = validation_report.describe_all_options(scenario)

    # Assert
    for mode in ("summary", "verbose", "perChr ", "perChrVerbose"):
        assert f"-popHetTest {mode.strip()}" in options
