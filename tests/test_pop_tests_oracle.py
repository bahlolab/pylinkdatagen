"""`--pop-het-test` and `--best-pop-test` compared with r997-tiebreak.

The scenarios are the Smith et al. (2011) families A and T on the Illumina 610 chip,
read from FinalReports (`-data i`). Each has one typed individual: T-1, a male, and
A-7, a female. They give r997 the annotation that `exact_annot.pl` derives, so both
programs test the same markers, with `-binsize 0 -MendelErrors keep` so that r997 has
removed no marker and wiped no genotype before its test (divergences 2 and 14). The
`bestpop` scenarios also drop the markers that lack a frequency for some population,
because `run` tests only markers that have a frequency for `--pop`.

Each table must match r997's byte for byte except for these differences:

- r997's file has no final newline; the port's has one.
- The first line of `bestPopTest.txt` names the option, `-bestPopTest` in r997 and
  `--best-pop-test` in the port.
- The details table ends with notes. The port leaves out the one about male X
  heterozygous counts, which it has none to show (it counts them as missing), and
  names its own options in the other.
"""

from dataclasses import dataclass
from functools import cache
from pathlib import Path

import pytest
from oracle_support import SMITH, oracle_run_dir, r997_text

from pylinkdatagen.io.genotypes.illumina import find_final_reports
from pylinkdatagen.options import (
    MendelAction,
    PopHetMode,
    RelatednessCheckPolicy,
    SexCheckPolicy,
)
from pylinkdatagen.pop_test_tables import (
    BEST_POP_TABLE,
    POP_HET_DETAILS,
    POP_HET_TABLE,
    write_best_pop_table,
    write_pop_het_tables,
)
from pylinkdatagen.run.output import write_population_tests
from pylinkdatagen.run.pipeline import RunConfig, RunResult, run_pipeline

pytestmark = pytest.mark.oracle

NOTES = ("For males,", "Using ")
"""Starts of the notes at the end of the details table that the port words differently."""


@dataclass(frozen=True)
class Case:
    scenario: str
    typed: str
    ped: str
    pop: str
    folders: dict[PopHetMode, str]
    """The r997 output folder of each `-popHetTest` mode the scenario runs."""
    best: bool = False


CASES = [
    Case(
        "illumina_famT_610_pophet_exact",
        "T-1",
        "famT.ped",
        "CEU",
        {
            PopHetMode.SUMMARY: "out_summary",
            PopHetMode.VERBOSE: "out_verbose",
            PopHetMode.PER_CHR: "out_perchr",
            PopHetMode.PER_CHR_VERBOSE: "out_perchrverbose",
        },
    ),
    Case(
        "illumina_famA_610_pophet_exact",
        "A-7",
        "famA.ped",
        "TSI",
        {PopHetMode.PER_CHR_VERBOSE: "out"},
    ),
    Case("illumina_famT_610_bestpop_exact", "T-1", "famT.ped", "CEU", {}, best=True),
    Case("illumina_famA_610_bestpop_exact", "A-7", "famA.ped", "CEU", {}, best=True),
]


def run_case(case: Case) -> tuple[Path, RunResult]:
    """The oracle run's folder and the port's result on the same inputs."""
    return run_scenario(case.scenario)


@cache
def run_scenario(name: str) -> tuple[Path, RunResult]:
    case = next(c for c in CASES if c.scenario == name)
    run = oracle_run_dir(case.scenario)
    config = RunConfig(
        ped=run / case.ped,
        vcfs=(),
        final_reports=tuple(find_final_reports(f"{SMITH}/{case.typed}")),
        annotation=run / "annot" / "annot610.txt",
        pop=case.pop,
        binsize=0,
        mendel=MendelAction.KEEP,
        sex_check=SexCheckPolicy.OFF,
        relatedness_check=RelatednessCheckPolicy.OFF,
        pop_het_test=PopHetMode.SUMMARY if case.folders else None,
        best_pop_test=case.best,
    )
    return run, run_pipeline(config)


def without_notes(text: str) -> list[str]:
    """The lines of a details table, less the notes worded differently."""
    return [line for line in text.splitlines() if not line.startswith(NOTES)]


@pytest.mark.parametrize(
    "case", [c for c in CASES if c.folders], ids=lambda c: c.scenario
)
def test_pop_het_tables_match_r997(case: Case, tmp_path: Path) -> None:
    # Arrange
    run, result = run_case(case)
    assert result.pop_het is not None

    for mode, folder in case.folders.items():
        # Act
        out = tmp_path / folder
        out.mkdir()
        write_pop_het_tables(out, result.pop_het, mode, None)

        # Assert
        theirs = run / f"{folder}_tables"
        assert (out / POP_HET_TABLE).read_text().rstrip("\n") == r997_text(
            theirs / POP_HET_TABLE
        ).rstrip("\n"), mode
        details_exist = (theirs / POP_HET_DETAILS).exists()
        assert (out / POP_HET_DETAILS).exists() is details_exist
        if details_exist:
            assert without_notes((out / POP_HET_DETAILS).read_text()) == without_notes(
                r997_text(theirs / POP_HET_DETAILS)
            ), mode


@pytest.mark.parametrize("case", [c for c in CASES if c.best], ids=lambda c: c.scenario)
def test_best_pop_table_matches_r997(case: Case, tmp_path: Path) -> None:
    # Arrange
    run, result = run_case(case)
    assert result.best_pop is not None

    # Act
    write_best_pop_table(tmp_path, result.best_pop)

    # Assert
    ours = (tmp_path / BEST_POP_TABLE).read_text().rstrip("\n").splitlines()
    theirs = r997_text(run / "out_tables" / BEST_POP_TABLE).rstrip("\n").splitlines()
    assert ours[1:] == theirs[1:]
    assert ours[0].replace("--best-pop-test", "-bestPopTest") == theirs[0]
    assert len(theirs) == 10


@pytest.mark.parametrize("case", [c for c in CASES if c.best], ids=lambda c: c.scenario)
def test_best_pop_test_alone_leaves_no_pop_het_table(
    case: Case, tmp_path: Path
) -> None:
    # Arrange: r997's -bestPopTest leaves a popHetTest.txt, and the port does not.
    run, result = run_case(case)
    config = RunConfig(
        ped=run / case.ped,
        vcfs=(),
        annotation=run / "annot" / "annot610.txt",
        pop=case.pop,
        best_pop_test=True,
    )
    (tmp_path / POP_HET_TABLE).write_text("left by an earlier run\n")

    # Act
    write_population_tests(tmp_path, result, config)

    # Assert
    assert (run / "out_tables" / POP_HET_TABLE).exists()
    assert (tmp_path / BEST_POP_TABLE).exists()
    assert not (tmp_path / POP_HET_TABLE).exists()
    assert (run / "out_tables" / POP_HET_TABLE).exists()
