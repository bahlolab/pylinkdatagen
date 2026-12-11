"""Reader outputs compared with the r997-tiebreak oracle's first tables.

Each scenario reads the same inputs as the oracle run and writes `pedigree.txt`,
`genotypeCallRateHomHetMiss.txt` and the sex-chromosome SNP tables. Sequencing
scenarios read the `calls.brlmm` that the oracle's vcf2linkdatagen step wrote.
"""

from pathlib import Path

import pytest
from oracle_support import (
    HAPMAP2U,
    SCENARIOS,
    Scenario,
    oracle_run_dir,
    probe_id,
    run_readers,
)

from pylinkdatagen.io import annotation
from pylinkdatagen.tables import Table

pytestmark = pytest.mark.oracle

READER_SCENARIOS = (
    "affy_all",
    "affy_regions_maf",
    "affy_freq_pophet",
    "mps_famA",
    "mps_famM",
    "mps_famM_hapmap3",
    "illumina_famA_610",
    "illumina_famT_610",
)
"""Oracle runs whose reader inputs share their name."""
TABLES = (Table.PEDIGREE, Table.CALL_RATES, Table.X_SNPS, Table.Y_SNPS, Table.MT_SNPS)


@pytest.fixture(scope="module", params=READER_SCENARIOS)
def reader_run(request, tmp_path_factory):
    name = request.param
    run = oracle_run_dir(name)
    out = tmp_path_factory.mktemp(name)
    counts = run_readers(SCENARIOS[name], run, out).counts
    return SCENARIOS[name], run / "out_tables", out, counts


@pytest.mark.parametrize("table", TABLES)
def test_tables_match_oracle(reader_run, table):
    # Arrange
    _, expected, actual, _ = reader_run

    # Act
    actual_lines = (actual / table).read_text().splitlines(keepends=True)
    expected_lines = (expected / table).read_text().splitlines(keepends=True)

    # Assert
    assert actual_lines == expected_lines


def test_counts_match_oracle_log(reader_run):
    # Arrange
    scenario, _, _, counts = reader_run

    # Assert
    assert {k: counts[k] for k in scenario.log} == scenario.log


@pytest.mark.divergence(28)
def test_universal_annotation_works_with_final_reports(tmp_path):
    # Bug 28: r997 reads 0 usable SNPs from HapMap2U with -data i -chip 7.
    # Arrange
    run = oracle_run_dir("illumina_famT_hapmap2u")
    scenario = Scenario(
        "i", "famT.ped", "famT.wsl", annotation.annotation_path("i", 7, HAPMAP2U.parent)
    )

    # Act
    counts = run_readers(scenario, run, tmp_path).counts

    # Assert
    assert counts["matched"] > 500_000


def prefix_row(row: str) -> str:
    """A sex-chromosome table row as the probe ID annotation gives it.

    Its name fields (1 and 7) are probe IDs. The cM and position (fields 4 and 8) are
    dropped, because the scenario moves every seventh marker onto its neighbour.
    """
    fields = row.split("\t")
    for index in (0, 6):
        fields[index] = probe_id(fields[index])
    return "\t".join(f for i, f in enumerate(fields) if i not in (3, 7))


def with_cm_and_position_dropped(row: str) -> str:
    fields = row.split("\t")
    return "\t".join(f for i, f in enumerate(fields) if i not in (3, 7))


@pytest.fixture(scope="module")
def probe_id_tables(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The tables the port writes for the prefixed annotation, read once."""
    run = oracle_run_dir("illumina_famT_probe_ids")
    out = tmp_path_factory.mktemp("probe_ids")
    run_readers(SCENARIOS["illumina_famT_probe_ids"], run, out)
    return out


@pytest.mark.divergence(9)
@pytest.mark.parametrize("table", [Table.X_SNPS, Table.Y_SNPS, Table.MT_SNPS])
def test_sex_chromosome_tables_are_filled_when_probe_ids_differ_from_rs_names(
    probe_id_tables: Path, table: Table
) -> None:
    # Bug 9: r997 stores a legacy Illumina row under its rs name but looks it up by
    # its probe ID, so its X, Y and MT tables are empty when the two differ.
    # Arrange
    run = oracle_run_dir("illumina_famT_probe_ids")
    plain = oracle_run_dir("illumina_famT_610")
    r997_table = (run / "out_tables" / table).read_text()
    r997_plain = (plain / "out_tables" / table).read_text().splitlines()

    # Act
    actual = (probe_id_tables / table).read_text().splitlines()

    # Assert
    assert r997_table == ""
    assert [with_cm_and_position_dropped(row) for row in actual] == [
        prefix_row(row) for row in r997_plain
    ]
