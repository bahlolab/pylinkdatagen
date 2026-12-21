"""`alleleFreqs.txt` (r997 `-freq`) compared with the r997-tiebreak oracle.

Each run's inputs are read as in `test_readers_oracle.py` and its Mendel action applied
as in `test_qc_oracle.py`. The markers are sorted as `test_selection_oracle.py` sorts
them, and the founder counts are the package's own.
"""

from collections.abc import Callable
from pathlib import Path

import pytest
from oracle_support import (
    ORACLE_RUNS,
    PROBE_NAME,
    ReaderRun,
    checked_markers,
    oracle_run_dir,
    r997_bytes,
    scenario_regions,
)

from pylinkdatagen.founder_freqs import (
    founder_counts,
    on_x_chromosome,
    write_allele_freqs,
)
from pylinkdatagen.selection import sort_markers
from pylinkdatagen.tables import Table

pytestmark = pytest.mark.oracle

FREQ_RUNS = (
    "affy_freq_keep",
    "affy_freq_regions",
    "affy_freq_pophet",
)
"""Oracle runs that gave r997 `-freq`."""
PROBE_ID_FREQ_RUN = "illumina_famT_probe_ids_freq"
"""The `-freq` run on the prefixed annotation, compared with r997 on its own."""
FOUNDER_RUNS = FREQ_RUNS[:2]
"""Runs whose pedigree has genotyped founders, so the counts are not all zero."""


@pytest.fixture(scope="module", params=FREQ_RUNS)
def freq_run(
    request: pytest.FixtureRequest,
    tmp_path_factory: pytest.TempPathFactory,
    oracle_readers: Callable[[str, Path], ReaderRun],
) -> tuple[str, Path, Path]:
    name = request.param
    run = oracle_run_dir(name)
    oracle = ORACLE_RUNS[name]
    read = oracle_readers(oracle.inputs, run)
    markers, genotypes = checked_markers(oracle, read)
    ordered = sort_markers(markers, scenario_regions(oracle.scenario))
    counts = founder_counts(
        genotypes, read.pedigree, read.samples, on_x_chromosome(markers)
    )
    out = tmp_path_factory.mktemp(name) / Table.ALLELE_FREQS
    write_allele_freqs(
        out, ordered, counts.take(ordered.source_rows), oracle.scenario.pop
    )
    return name, run / "out_tables" / Table.ALLELE_FREQS, out


def test_allele_freqs_match_oracle(freq_run: tuple[str, Path, Path]) -> None:
    # Arrange
    _, expected, actual = freq_run

    # Act
    actual_bytes = actual.read_bytes()
    expected_bytes = r997_bytes(expected)

    # Assert
    assert actual_bytes == expected_bytes


def test_oracle_counts_founders_where_the_pedigree_has_them(
    freq_run: tuple[str, Path, Path],
) -> None:
    # Arrange
    name, _, actual = freq_run
    rows = [line.split("\t") for line in actual.read_text().splitlines()[1:]]

    # Act
    estimated = [row for row in rows if row[5] != "NA"]

    # Assert
    assert bool(estimated) == (name in FOUNDER_RUNS)


def probe_id_tables(
    tmp_path_factory: pytest.TempPathFactory,
    oracle_readers: Callable[[str, Path], ReaderRun],
) -> tuple[bytes, list[list[str]], list[list[str]], bytes]:
    """r997's raw `alleleFreqs.txt`, its rows, the port's rows and the port's bytes.

    The port writes the table from the same inputs as the `-freq` probe ID scenario.
    """
    name = PROBE_ID_FREQ_RUN
    run = oracle_run_dir(name)
    oracle = ORACLE_RUNS[name]
    read = oracle_readers(oracle.inputs, run)
    markers, genotypes = checked_markers(oracle, read)
    ordered = sort_markers(markers, scenario_regions(oracle.scenario))
    counts = founder_counts(
        genotypes, read.pedigree, read.samples, on_x_chromosome(markers)
    )
    out = tmp_path_factory.mktemp(name) / Table.ALLELE_FREQS
    write_allele_freqs(
        out, ordered, counts.take(ordered.source_rows), oracle.scenario.pop
    )
    expected = run / "out_tables" / Table.ALLELE_FREQS
    r997 = [row.split("\t") for row in r997_bytes(expected).decode().splitlines()]
    ours = [row.split("\t") for row in out.read_text().splitlines()]
    return expected.read_bytes(), r997, ours, out.read_bytes()


@pytest.mark.divergence(48)
def test_allele_freqs_name_markers_by_rs_name_with_probe_ids(
    tmp_path_factory: pytest.TempPathFactory,
    oracle_readers: Callable[[str, Path], ReaderRun],
) -> None:
    # Bug 48: r997 prints Probe_set_ID in alleleFreqs.txt; the port prints the rs name.
    # Arrange: the table of r997 and the port from the same inputs

    # Act
    raw, r997, ours, written = probe_id_tables(tmp_path_factory, oracle_readers)

    # Assert
    assert PROBE_NAME.search(raw)
    assert not PROBE_NAME.search(written)
    assert [row[:5] + row[10:] for row in r997] == [row[:5] + row[10:] for row in ours]


@pytest.mark.divergence(48)
def test_allele_freqs_count_founders_with_probe_ids(
    tmp_path_factory: pytest.TempPathFactory,
    oracle_readers: Callable[[str, Path], ReaderRun],
) -> None:
    # Bug 48: r997 looks the founder counts up by probe ID in a table keyed by rs
    # name, so every count is empty and every founder frequency NA. The port prints
    # the counts (all zero here, because no founder of famT is genotyped).
    # Arrange: the table of r997 and the port from the same inputs

    # Act
    _, r997, ours, _ = probe_id_tables(tmp_path_factory, oracle_readers)

    # Assert
    assert all(row[5] == "NA" and not any(row[6:10]) for row in r997[1:])
    assert all(row[6:10] == ["0"] * 4 for row in ours[1:])
