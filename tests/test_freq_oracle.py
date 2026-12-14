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

FREQ_RUNS = ("affy_freq_keep", "affy_freq_regions", "affy_freq_pophet")
"""Oracle runs that gave r997 `-freq`."""
FOUNDER_RUNS = FREQ_RUNS[:2]
"""Runs whose pedigree has genotyped founders, so the counts are not all zero."""


@pytest.fixture(scope="module", params=FREQ_RUNS)
def freq_run(
    request, tmp_path_factory, oracle_readers: Callable[[str, Path], ReaderRun]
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
