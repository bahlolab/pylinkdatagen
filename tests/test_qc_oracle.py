"""Sex check and Mendel outputs compared with the r997-tiebreak oracle.

Each run's inputs are read as in `test_readers_oracle`, then the sex check, Mendel
check and `-MendelErrors` action run as r997 runs them.
"""

from dataclasses import dataclass
from pathlib import Path

import polars as pl
import pytest
from oracle_support import (
    ORACLE_RUNS,
    ReaderRun,
    Scenario,
    check_mendel,
    oracle_run_dir,
    scenario_regions,
)

from pylinkdatagen.model import Genotypes, Markers
from pylinkdatagen.options import MendelAction
from pylinkdatagen.qc import (
    MendelCheck,
    apply_mendel_action,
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
    wfhbs: bool


def run_qc(
    scenario: Scenario, action: MendelAction, read: ReaderRun, out: Path
) -> tuple[Markers, Genotypes, MendelCheck]:
    """Run the sex and Mendel checks and the action; write their tables to `out`."""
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
    markers, genotypes = apply_mendel_action(read.markers, check, action)
    return markers, genotypes, check


@pytest.fixture(scope="module", params=list(ORACLE_RUNS))
def qc_run(request, tmp_path_factory, oracle_readers):
    name = request.param
    run = oracle_run_dir(name)
    oracle = ORACLE_RUNS[name]
    read = oracle_readers(oracle.inputs, run)
    out = tmp_path_factory.mktemp(name)
    markers, _, _ = run_qc(oracle.scenario, oracle.action, read, out)
    # orderedSNPs.txt lists chromosomes 1-22 and those ending in X only.
    listed = chromosome_classes(markers).group >= 0
    kept_ids = set(markers.frame.filter(pl.Series(listed))["id"].to_list())
    return QcRun(run / "out_tables", out, oracle.action, kept_ids, oracle.wfhbs)


def ordered_snp_ids(path: Path) -> set[str]:
    """SNP IDs listed in r997's `orderedSNPs.txt` (rows with ten fields)."""
    rows = (line.split("\t") for line in path.read_text().splitlines()[1:])
    return {fields[1] for fields in rows if len(fields) == 10}


@pytest.mark.parametrize("table", TABLES)
def test_qc_tables_match_oracle(qc_run, table):
    # Act
    actual = (qc_run.actual / table).read_text()
    expected = (qc_run.expected / table).read_text()

    # Assert
    assert actual == expected


def test_wiped_genotypes_match_oracle(qc_run):
    # Arrange
    if qc_run.action is not MendelAction.REMOVE_GPF:
        pytest.skip("only removeGPF writes the wiped-genotype table")

    # Act
    actual = (qc_run.actual / Table.WIPED_GENOTYPES).read_text().splitlines()
    expected = (qc_run.expected / Table.WIPED_GENOTYPES).read_text().splitlines()

    # Assert: r997 writes the rows in hash order
    assert actual[0] == expected[0]
    assert sorted(actual[1:]) == sorted(expected[1:])


def test_kept_markers_match_oracle(qc_run):
    # Arrange
    if qc_run.wfhbs:
        pytest.skip("WFHBS removal is not ported")

    # Act
    expected = ordered_snp_ids(qc_run.expected / Table.ORDERED_SNPS)

    # Assert
    assert qc_run.kept_ids == expected
