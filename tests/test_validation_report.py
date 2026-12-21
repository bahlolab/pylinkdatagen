"""The validation table of docs/credits.md is the one scripts/validation_report.py writes."""

import importlib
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


def test_writer_stage_names_only_the_programs_the_test_writes() -> None:
    # Arrange

    # Act
    merlin_only = validation_report.stages_for("affy_wfhbs")
    both = validation_report.stages_for("affy_all")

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


def test_scenario_a_test_only_names_gets_no_readers_stage() -> None:
    # Arrange
    name = "illumina_famT_hapmap2u"

    # Act
    stages = validation_report.stages_for(name)

    # Assert
    assert stages == []
    assert "readers" in validation_report.stages_for("affy_all")


def test_probe_id_scenario_is_not_a_readers_comparison() -> None:
    # Act
    stages = validation_report.stages_for("illumina_famT_probe_ids")

    # Assert
    assert "readers" not in stages
    assert "allele frequencies" not in stages


def test_shell_syntax_after_the_command_is_not_an_option() -> None:
    # Arrange
    command = "{ldg} -data i -pop CEU -outputDir out; echo $? > ldg_exit.txt"

    # Act
    options = validation_report.option_list(command)

    # Assert
    assert options == ["-pop CEU"]


def test_a_scenario_named_by_an_unlisted_module_is_a_problem() -> None:
    # Arrange
    stages = {"edge_base": [], "affy_all": ["readers"]}
    sources = {"test_edge_cases_oracle.py": 'run = oracle_run_dir(f"edge_{case}")'}

    # Act
    problems = validation_report.coverage_problems(stages, sources)

    # Assert
    assert any("no entry in SCENARIO_LISTS" in p for p in problems)
    assert any("edge_base" in p and "SCENARIO_LISTS" in p for p in problems)


def test_a_scenario_named_by_a_listed_module_without_a_stage_is_a_problem() -> None:
    # Arrange
    stages = {"affy_new": []}
    sources = {"test_readers_oracle.py": 'oracle_run_dir("affy_new")'}

    # Act
    problems = validation_report.coverage_problems(stages, sources)

    # Assert
    assert len(problems) == 1
    assert "affy_new" in problems[0]


def test_the_committed_scenarios_have_no_coverage_problem() -> None:
    # Arrange
    stages = {
        s["name"]: validation_report.stages_for(s["name"])
        for s in validation_report.load_scenarios()
    }
    sources = {
        m: (ROOT / "tests" / m).read_text() for m in validation_report.oracle_modules()
    }

    # Act
    problems = validation_report.coverage_problems(stages, sources)

    # Assert
    assert problems == []


def test_writer_programs_read_a_wrapped_entry_and_a_named_tuple() -> None:
    # Arrange
    source = (
        'BOTH = ("merlin", "plink")\nONLY = ("plink",)\n'
        "WRITER_PROGRAMS = {\n"
        '    "a": BOTH,\n'
        '    "b": (\n        "merlin",\n    ),\n'
        '    "c": ONLY,\n'
        "}\n"
    )

    # Act
    programs = validation_report.writer_programs(source)

    # Assert
    assert programs == {
        "a": ("merlin", "plink"),
        "b": ("merlin",),
        "c": ("plink",),
    }


def test_writer_programs_refuse_an_unknown_constant() -> None:
    # Arrange
    source = 'WRITER_PROGRAMS = {\n    "a": MISSING,\n}\n'

    # Act and Assert
    with pytest.raises(ValueError, match="cannot read"):
        validation_report.writer_programs(source)


def test_data_column_names_only_the_data_type_and_chip() -> None:
    # Arrange
    scenarios = {s["name"]: s for s in validation_report.load_scenarios()}

    # Act
    rows = {
        name: validation_report.describe_input(scenarios[name])
        for name in ("illumina_famT_hapmap2u", "mps_famA", "illumina_famA_610_exact")
    }

    # Assert
    assert rows == {
        "illumina_famT_hapmap2u": "Illumina, chip 7",
        "mps_famA": "sequencing VCF, chip 1",
        "illumina_famA_610_exact": "Illumina, chip 2",
    }
