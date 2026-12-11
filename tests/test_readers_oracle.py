"""Reader outputs compared with the r997-tiebreak oracle's first tables.

Each scenario reads the same inputs as the oracle run and writes `pedigree.txt`,
`genotypeCallRateHomHetMiss.txt` and the sex-chromosome SNP tables. Sequencing
scenarios read the `calls.brlmm` that the oracle's vcf2linkdatagen step wrote.
"""

import dataclasses

import pytest
from oracle_support import (
    HAPMAP2U,
    ILLUMINA_610,
    SCENARIOS,
    Scenario,
    oracle_run_dir,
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
    """A sex-chromosome table row with "P_" put before its name fields (1 and 7)."""
    fields = row.split("\t")
    for index in (0, 6):
        fields[index] = f"P_{fields[index]}"
    return "\t".join(fields)


@pytest.mark.divergence(9)
@pytest.mark.parametrize("table", [Table.X_SNPS, Table.Y_SNPS, Table.MT_SNPS])
def test_sex_chromosome_tables_are_filled_when_probe_ids_differ_from_rs_names(
    tmp_path, table
):
    # Bug 9: r997 stores a legacy Illumina row under its rs name but looks it up by
    # its probe ID, so its X, Y and MT tables are empty when the two differ.
    # Arrange
    run = oracle_run_dir("illumina_famT_probe_ids")
    plain = oracle_run_dir("illumina_famT_610")
    annot_file = tmp_path / "annot610.txt"
    header, *rows = ILLUMINA_610.read_text().splitlines(keepends=True)
    annot_file.write_text(header + "".join(f"P_{row}" for row in rows))
    scenario = dataclasses.replace(SCENARIOS["illumina_famT_610"], annot=annot_file)
    out = tmp_path / "out"
    out.mkdir()
    r997_table = (run / "out_tables" / table).read_text()
    r997_plain = (plain / "out_tables" / table).read_text().splitlines()

    # Act
    run_readers(scenario, run, out)
    actual = (out / table).read_text().splitlines()

    # Assert
    assert r997_table == ""
    assert actual == [prefix_row(row) for row in r997_plain]
