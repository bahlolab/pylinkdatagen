"""Sex check and Mendel outputs compared with the r997-tiebreak oracle.

Each run's inputs are read as in `test_readers_oracle`, then the sex check, Mendel
check, `-MendelErrors` action and `-removeWFHBS` run as r997 runs them.
"""

import re
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import polars as pl
import pytest
from oracle_support import (
    ORACLE_RUNS,
    PROBE_ID_RUNS,
    PROBE_NAME,
    ReaderRun,
    Scenario,
    apply_qc_actions,
    check_mendel,
    oracle_run_dir,
    r997_bytes,
    r997_text,
    scenario_regions,
)

from pylinkdatagen.options import MendelAction
from pylinkdatagen.qc import (
    MendelCheck,
    chromosome_classes,
    qc_inputs,
    sex_check,
)
from pylinkdatagen.qc_tables import (
    write_mendel_errors,
    write_mendel_errors_per_chromosome,
    write_mendel_errors_per_sample,
    write_mendel_errors_per_snp,
    write_wiped_genotypes,
    write_x_het_rates,
    write_y_call_rates,
)
from pylinkdatagen.tables import Table

pytestmark = pytest.mark.oracle

TABLES = (
    Table.X_HET_RATES,
    Table.Y_CALL_RATES,
    Table.MENDEL_ERRORS,
    Table.MENDEL_PER_SAMPLE,
    Table.MENDEL_PER_SNP,
    Table.MENDEL_PER_CHROMOSOME,
)


@dataclass(frozen=True)
class QcRun:
    """Expected and actual table directories, and the markers kept."""

    expected: Path
    actual: Path
    action: MendelAction
    kept_ids: set[str]


def run_qc(
    scenario: Scenario, action: MendelAction, read: ReaderRun, out: Path
) -> MendelCheck:
    """Run the sex and Mendel checks; write their tables to `out`."""
    frame = read.pedigree.frame
    regions = scenario_regions(scenario)
    sexes = sex_check(
        qc_inputs(read.markers, read.genotypes, read.pedigree, read.samples)
    )
    write_x_het_rates(out / Table.X_HET_RATES, frame, sexes)
    write_y_call_rates(out / Table.Y_CALL_RATES, frame, sexes)
    check = check_mendel(read)
    write_mendel_errors(out / Table.MENDEL_ERRORS, read.markers, check, regions)
    write_mendel_errors_per_sample(out / Table.MENDEL_PER_SAMPLE, frame, check, regions)
    write_mendel_errors_per_snp(out / Table.MENDEL_PER_SNP, check, frame.height)
    write_mendel_errors_per_chromosome(
        out / Table.MENDEL_PER_CHROMOSOME, check, regions
    )
    if action is MendelAction.REMOVE_GPF:
        write_wiped_genotypes(out / Table.WIPED_GENOTYPES, read.markers, check)
    return check


GPF_RUNS = [n for n, r in ORACLE_RUNS.items() if r.action is MendelAction.REMOVE_GPF]
PROBE_RUNS = [n for n in ORACLE_RUNS if n in PROBE_ID_RUNS]
_qc_runs: dict[str, QcRun] = {}


def qc_run_for(
    name: str,
    tmp_path_factory: pytest.TempPathFactory,
    oracle_readers: Callable[[str, Path], ReaderRun],
) -> QcRun:
    """Run the port's QC for an oracle run once per session."""
    if name not in _qc_runs:
        _qc_runs[name] = build_qc_run(name, tmp_path_factory, oracle_readers)
    return _qc_runs[name]


@pytest.fixture(scope="module", params=list(ORACLE_RUNS))
def qc_run(
    request: pytest.FixtureRequest,
    tmp_path_factory: pytest.TempPathFactory,
    oracle_readers: Callable[[str, Path], ReaderRun],
) -> QcRun:
    return qc_run_for(request.param, tmp_path_factory, oracle_readers)


@pytest.fixture(scope="module", params=GPF_RUNS)
def gpf_qc_run(
    request: pytest.FixtureRequest,
    tmp_path_factory: pytest.TempPathFactory,
    oracle_readers: Callable[[str, Path], ReaderRun],
) -> QcRun:
    return qc_run_for(request.param, tmp_path_factory, oracle_readers)


@pytest.fixture(scope="module", params=PROBE_RUNS)
def probe_qc_run(
    request: pytest.FixtureRequest,
    tmp_path_factory: pytest.TempPathFactory,
    oracle_readers: Callable[[str, Path], ReaderRun],
) -> QcRun:
    return qc_run_for(request.param, tmp_path_factory, oracle_readers)


def build_qc_run(
    name: str,
    tmp_path_factory: pytest.TempPathFactory,
    oracle_readers: Callable[[str, Path], ReaderRun],
) -> QcRun:
    run = oracle_run_dir(name)
    oracle = ORACLE_RUNS[name]
    read = oracle_readers(oracle.inputs, run)
    out = tmp_path_factory.mktemp(name)
    check = run_qc(oracle.scenario, oracle.action, read, out)
    markers, _ = apply_qc_actions(oracle, read.markers, check)
    # orderedSNPs.txt lists chromosomes 1-22 and those ending in X only.
    listed = chromosome_classes(markers).group >= 0
    kept_ids = set(markers.frame.filter(pl.Series(listed))["id"].to_list())
    return QcRun(run / "out_tables", out, oracle.action, kept_ids)


def ordered_snp_ids(path: Path) -> set[str]:
    """SNP IDs listed in r997's `orderedSNPs.txt` (rows with ten fields)."""
    rows = (line.split("\t") for line in r997_text(path).splitlines()[1:])
    return {fields[1] for fields in rows if len(fields) == 10}


@pytest.mark.parametrize("table", TABLES)
def test_qc_tables_match_oracle(qc_run: QcRun, table: str) -> None:
    # Act
    actual = (qc_run.actual / table).read_bytes()
    expected = r997_bytes(qc_run.expected / table)

    # Assert
    assert actual == expected


def test_wiped_genotypes_match_oracle(gpf_qc_run: QcRun) -> None:
    # Act
    actual = (gpf_qc_run.actual / Table.WIPED_GENOTYPES).read_text().splitlines()
    expected = r997_text(gpf_qc_run.expected / Table.WIPED_GENOTYPES).splitlines()

    # Assert: r997 writes the rows in hash order
    assert actual[0] == expected[0]
    assert sorted(actual[1:]) == sorted(expected[1:])


def test_kept_markers_match_oracle(qc_run: QcRun) -> None:
    # Act
    expected = ordered_snp_ids(qc_run.expected / Table.ORDERED_SNPS)

    # Assert
    assert qc_run.kept_ids == expected


@pytest.mark.divergence(48)
def test_tables_name_markers_by_rs_name_when_probe_ids_differ(
    probe_qc_run: QcRun,
) -> None:
    # Bug 48: r997 prints Probe_set_ID in MendelErrors.txt but the rs name in the
    # wiped-genotype table; the port prints the rs name in both.
    # Arrange
    qc_run = probe_qc_run
    table = (
        Table.WIPED_GENOTYPES
        if qc_run.action is MendelAction.REMOVE_GPF
        else Table.MENDEL_ERRORS
    )

    # Act
    r997 = (qc_run.expected / table).read_bytes()
    ours = (qc_run.actual / table).read_bytes()

    # Assert
    assert bool(PROBE_NAME.search(r997)) == (table == Table.MENDEL_ERRORS)
    assert not PROBE_NAME.search(ours)
    assert re.search(rb"\trs\d+$", ours, re.MULTILINE)
