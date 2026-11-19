"""Marker sorting and selection compared with the r997-tiebreak oracle.

Each run's inputs are read as in `test_readers_oracle.py`, then the Mendel check
and action run as in `test_qc_oracle.py`, so the markers sorted are the package's
own. WFHBS removal is not ported, so its run takes its marker set from the
oracle's `orderedSNPs.txt`. Selection reproduces r997's binning, with the last
marker of each chromosome binned alone (bug 4), and random runs draw from Perl's
`rand` replayed by `PerlRand`.
"""

from collections.abc import Callable
from pathlib import Path

import polars as pl
import pytest
from oracle_support import (
    ORACLE_RUNS,
    OracleRun,
    ReaderRun,
    check_mendel,
    oracle_run_dir,
    scenario_regions,
)

from pylinkdatagen.legacy.drand48 import PerlRand
from pylinkdatagen.model import Markers
from pylinkdatagen.qc import apply_mendel_action
from pylinkdatagen.selection import (
    OrderedMarkers,
    Selection,
    default_min_dist,
    select_markers,
    sort_markers,
)
from pylinkdatagen.selection_tables import (
    write_missing_markers,
    write_ordered_snps,
    write_selected_counts,
    write_selected_snps,
    write_total_counts,
)
from pylinkdatagen.tables import Table

pytestmark = pytest.mark.oracle

TABLES = (
    Table.TOTAL_COUNTS,
    Table.ORDERED_SNPS,
    Table.MISSING_MARKERS,
    Table.SELECTED_COUNTS,
)


def oracle_marker_ids(tables: Path) -> pl.Series:
    """IDs r997 listed in `orderedSNPs.txt`, after its Mendel and WFHBS removal."""
    lines = (tables / Table.ORDERED_SNPS).read_text().splitlines()[1:]
    return pl.Series([line.split("\t")[1] for line in lines if "\t" in line])


def keep_oracle_markers(markers: Markers, tables: Path) -> Markers:
    """Markers that r997 still held when it sorted them (for unported steps)."""
    keep = markers.frame["id"].is_in(oracle_marker_ids(tables).implode())
    return markers.with_frame(markers.frame.filter(keep))


def checked_markers(oracle: OracleRun, read: ReaderRun, tables: Path) -> Markers:
    """The markers r997 sorts: after the Mendel action, and WFHBS from the oracle."""
    markers, _ = apply_mendel_action(read.markers, check_mendel(read), oracle.action)
    return keep_oracle_markers(markers, tables) if oracle.wfhbs else markers


def run_selection(
    oracle: OracleRun, markers: Markers, out: Path
) -> tuple[OrderedMarkers, Selection]:
    """Sort and select markers as an oracle run did and write its tables to `out`."""
    pop = oracle.scenario.pop
    ordered = sort_markers(markers, scenario_regions(oracle.scenario))
    min_dist = (
        default_min_dist(oracle.binsize) if oracle.min_dist is None else oracle.min_dist
    )
    rng = PerlRand(oracle.seed) if oracle.seed is not None else None
    selection = select_markers(
        ordered, pop, oracle.binsize, min_dist, rng, last_marker_alone=True
    )
    write_total_counts(out / Table.TOTAL_COUNTS, ordered)
    write_ordered_snps(out / Table.ORDERED_SNPS, ordered, pop)
    write_missing_markers(out / Table.MISSING_MARKERS, ordered, selection)
    write_selected_snps(out / Table.SELECTED_SNPS, ordered, selection)
    if oracle.binsize != 0:
        write_selected_counts(out / Table.SELECTED_COUNTS, ordered, selection)
    return ordered, selection


@pytest.fixture(scope="module", params=list(ORACLE_RUNS))
def selection_run(
    request, tmp_path_factory, oracle_readers: Callable[[str, Path], ReaderRun]
):
    name = request.param
    run = oracle_run_dir(name)
    oracle = ORACLE_RUNS[name]
    tables = run / "out_tables"
    markers = checked_markers(oracle, oracle_readers(oracle.inputs, run), tables)
    out = tmp_path_factory.mktemp(name)
    run_selection(oracle, markers, out)
    return tables, out


@pytest.mark.parametrize("table", TABLES)
def test_tables_match_oracle(selection_run, table):
    # Arrange
    expected, actual = selection_run
    if not (expected / table).exists():
        assert not (actual / table).exists()
        return

    # Act
    actual_lines = (actual / table).read_text().splitlines(keepends=True)
    expected_lines = (expected / table).read_text().splitlines(keepends=True)

    # Assert
    assert actual_lines == expected_lines


def test_selected_snps_match_oracle(selection_run):
    # r997 writes selectedSNPs.txt in hash order, so lines are compared as sets.
    # Arrange
    expected, actual = selection_run

    # Act
    actual_ids = (actual / Table.SELECTED_SNPS).read_text().splitlines()
    expected_ids = (expected / Table.SELECTED_SNPS).read_text().splitlines()

    # Assert
    assert len(actual_ids) == len(set(actual_ids))
    assert sorted(actual_ids) == sorted(expected_ids)
