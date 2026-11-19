"""Marker sorting and selection compared with the r997-tiebreak oracle.

Each run's inputs are read as in `test_readers_oracle.py`, then the Mendel check
and action run as in `test_qc_oracle.py`, so the markers sorted are the package's
own. WFHBS removal is not ported, so its run takes its marker set from the
oracle's `orderedSNPs.txt`.

Selection runs with the package's defaults, so divergence 4 applies: r997 holds
back each chromosome's last marker and bins it alone, which splits the port's final
bin on that chromosome in two. Every bin before it is the same in both walks, so
the tables are compared in full up to each chromosome's final bin, and within it
only in what the split cannot change. In random mode the port draws from NumPy, not
Perl's `rand`, so only the bin walk is compared, and the selection is checked
against the rules it must follow.
"""

import re
from collections.abc import Callable
from dataclasses import dataclass
from itertools import pairwise
from pathlib import Path

import numpy as np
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

from pylinkdatagen.model import Markers
from pylinkdatagen.qc import apply_mendel_action
from pylinkdatagen.selection import (
    OrderedMarkers,
    Selection,
    default_min_dist,
    map_positions,
    select_markers,
    sort_markers,
)
from pylinkdatagen.selection_tables import (
    missing_marker_text,
    write_missing_markers,
    write_ordered_snps,
    write_selected_counts,
    write_selected_snps,
    write_total_counts,
)
from pylinkdatagen.tables import Table

pytestmark = pytest.mark.oracle

UNSELECTED_TABLES = (Table.TOTAL_COUNTS, Table.ORDERED_SNPS)
"""Tables written before selection, which divergence 4 cannot change."""

SUMMARY = re.compile(
    r"# of Snps chosen from chromosome (\d+) is (\d+)\n"
    r"Average heterozygosity of chosen snps = (\S+)\n\n"
)
"""The summary closing each chromosome's section of `missingMarkers.txt`."""


class NumpyUniform:
    """Perl-style `rand(n)` from NumPy's default generator."""

    def __init__(self, seed: int) -> None:
        self.rng = np.random.default_rng(seed)

    def rand(self, n: float = 1.0) -> float:
        return float(self.rng.random()) * n


@dataclass(frozen=True)
class SelectionRun:
    """An oracle run's tables, the port's tables, and the port's selection."""

    oracle: OracleRun
    expected: Path
    actual: Path
    ordered: OrderedMarkers
    selection: Selection

    @property
    def random(self) -> bool:
        return self.selection.random

    def chromosome_of(self) -> dict[str, int]:
        """Chromosome number of each marker ID."""
        ids = self.ordered.markers.frame["id"].to_list()
        return dict(zip(ids, self.ordered.chromosome.tolist(), strict=True))

    def final_bin_ids(self) -> dict[int, set[str]]:
        """IDs of the candidates in the port's final bin on each chromosome."""
        ids = self.ordered.markers.frame["id"]
        final = {b.chrom: b for b in self.selection.bins}
        return {c: set(ids.gather(list(b.rows)).to_list()) for c, b in final.items()}

    def text_before_final_bin(self) -> dict[int, str]:
        """`missingMarkers.txt` text of each chromosome's bins but the last."""
        by_chrom: dict[int, list] = {}
        for b in self.selection.bins:
            by_chrom.setdefault(b.chrom, []).append(b)
        return {
            c: "".join(missing_marker_text(b, self.selection) for b in bins[:-1])
            for c, bins in by_chrom.items()
        }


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


def min_distance(oracle: OracleRun) -> float:
    """The run's `-minDist`, or r997's default for its bin size."""
    if oracle.min_dist is None:
        return default_min_dist(oracle.binsize)
    return oracle.min_dist


def run_selection(
    oracle: OracleRun, markers: Markers, out: Path
) -> tuple[OrderedMarkers, Selection]:
    """Sort and select markers with an oracle run's options; write its tables to `out`."""
    pop = oracle.scenario.pop
    ordered = sort_markers(markers, scenario_regions(oracle.scenario))
    rng = NumpyUniform(oracle.seed) if oracle.seed is not None else None
    selection = select_markers(ordered, pop, oracle.binsize, min_distance(oracle), rng)
    write_total_counts(out / Table.TOTAL_COUNTS, ordered)
    write_ordered_snps(out / Table.ORDERED_SNPS, ordered, pop)
    write_missing_markers(out / Table.MISSING_MARKERS, ordered, selection)
    write_selected_snps(out / Table.SELECTED_SNPS, ordered, selection)
    if oracle.binsize != 0:
        write_selected_counts(out / Table.SELECTED_COUNTS, ordered, selection)
    return ordered, selection


def selected_ids(tables: Path) -> set[str]:
    return set((tables / Table.SELECTED_SNPS).read_text().split())


def selected_counts(tables: Path) -> dict[int, tuple[int, str]]:
    """Count and mean heterozygosity of the selected markers on each chromosome."""
    lines = (tables / Table.SELECTED_COUNTS).read_text().splitlines()[1:]
    rows = (line.split("\t") for line in lines)
    return {int(c): (int(n), het) for c, n, het in rows}


def missing_sections(tables: Path) -> dict[int, tuple[str, int, str]]:
    """Each chromosome's bin text, selected count and mean heterozygosity."""
    text = (tables / Table.MISSING_MARKERS).read_text()
    body = text.partition("\n")[2]
    parts = SUMMARY.split(body)
    return {
        int(chrom): (bins, int(count), het)
        for bins, chrom, count, het in zip(
            parts[0::4], parts[1::4], parts[2::4], parts[3::4], strict=False
        )
    }


Counts = dict[int, tuple[int, str | None]]
"""Per chromosome: selected count, and mean heterozygosity when comparable."""


def counts_outside_final_bins(
    run: SelectionRun, counts: dict[int, tuple[int, str]], ids: set[str]
) -> Counts:
    """Each chromosome's count less its final-bin selections among `ids`.

    The mean heterozygosity is kept only when those selections are the port's.
    """
    final = run.final_bin_ids()
    chrom = run.chromosome_of()
    port = selected_ids(run.actual)
    out = {}
    for c, (n, het) in counts.items():
        in_final = {i for i in ids if chrom.get(i) == c} & final.get(c, set())
        port_final = {i for i in port if chrom.get(i) == c} & final.get(c, set())
        out[c] = (n - len(in_final), het if in_final == port_final else None)
    return out


def masked_het(expected: Counts, actual: Counts) -> tuple[Counts, Counts]:
    """Both sides' counts, keeping heterozygosity only where both sides have it."""
    both = {
        c
        for c in expected.keys() & actual.keys()
        if expected[c][1] is not None and actual[c][1] is not None
    }

    def mask(counts: Counts) -> Counts:
        return {c: (n, het if c in both else None) for c, (n, het) in counts.items()}

    return mask(expected), mask(actual)


@pytest.fixture(scope="module", params=list(ORACLE_RUNS))
def selection_run(
    request, tmp_path_factory, oracle_readers: Callable[[str, Path], ReaderRun]
) -> SelectionRun:
    name = request.param
    run = oracle_run_dir(name)
    oracle = ORACLE_RUNS[name]
    tables = run / "out_tables"
    markers = checked_markers(oracle, oracle_readers(oracle.inputs, run), tables)
    out = tmp_path_factory.mktemp(name)
    ordered, selection = run_selection(oracle, markers, out)
    return SelectionRun(oracle, tables, out, ordered, selection)


@pytest.mark.parametrize("table", UNSELECTED_TABLES)
def test_unselected_tables_match_oracle(selection_run: SelectionRun, table: str):
    # Arrange
    run = selection_run

    # Act
    actual_lines = (run.actual / table).read_text().splitlines(keepends=True)
    expected_lines = (run.expected / table).read_text().splitlines(keepends=True)

    # Assert
    assert actual_lines == expected_lines


@pytest.mark.divergence(4)
def test_selected_snps_match_oracle_before_final_bins(selection_run: SelectionRun):
    # r997 writes selectedSNPs.txt in hash order, so IDs are compared as sets.
    # Arrange
    run = selection_run
    if run.random:
        pytest.skip("random selection draws from NumPy, not Perl's rand")
    final = set().union(*run.final_bin_ids().values())
    chrom = run.chromosome_of()

    # Act
    actual_list = (run.actual / Table.SELECTED_SNPS).read_text().split()
    expected = selected_ids(run.expected)
    actual = set(actual_list)

    # Assert
    assert len(actual_list) == len(actual)
    assert actual - final == expected - final
    for c, ids in run.final_bin_ids().items():
        assert len({i for i in actual & ids if chrom[i] == c}) <= 1
        assert len({i for i in expected & ids if chrom[i] == c}) <= 2


@pytest.mark.divergence(4)
def test_selected_counts_match_oracle_before_final_bins(selection_run: SelectionRun):
    # Arrange
    run = selection_run
    if run.random:
        pytest.skip("random selection draws from NumPy, not Perl's rand")
    if run.oracle.binsize == 0:
        assert not (run.expected / Table.SELECTED_COUNTS).exists()
        assert not (run.actual / Table.SELECTED_COUNTS).exists()
        return

    # Act
    expected = counts_outside_final_bins(
        run, selected_counts(run.expected), selected_ids(run.expected)
    )
    actual = counts_outside_final_bins(
        run, selected_counts(run.actual), selected_ids(run.actual)
    )

    # Assert
    masked_expected, masked_actual = masked_het(expected, actual)
    assert masked_actual == masked_expected


@pytest.mark.divergence(4)
def test_missing_markers_match_oracle_before_final_bins(selection_run: SelectionRun):
    # Arrange
    run = selection_run
    prefixes = run.text_before_final_bin()

    # Act
    expected = missing_sections(run.expected)
    actual = missing_sections(run.actual)

    # Assert
    assert actual.keys() == expected.keys()
    assert expected or run.oracle.binsize == 0
    for c, (bins, _, _) in expected.items():
        assert bins.startswith(prefixes.get(c, ""))
        assert actual[c][0].startswith(prefixes.get(c, ""))
    if run.random or run.oracle.binsize == 0:
        return
    ids = selected_ids(run.expected), selected_ids(run.actual)
    counts = [
        counts_outside_final_bins(
            run, {c: (n, het) for c, (_, n, het) in side.items()}, side_ids
        )
        for side, side_ids in zip((expected, actual), ids, strict=True)
    ]
    masked_expected, masked_actual = masked_het(*counts)
    assert masked_actual == masked_expected


def test_random_selection_follows_bin_and_distance_rules(
    selection_run: SelectionRun,
):
    # Arrange
    run = selection_run
    if not run.random:
        pytest.skip("not a random-selection run")
    cm = map_positions(run.ordered.markers)
    min_dist = min_distance(run.oracle)

    # Act
    chosen: list[tuple[int, int, range]] = []
    for b in run.selection.bins:
        if b.chosen is not None:
            chosen.append((b.chrom, b.chosen, b.rows))
    gaps = [cm[j] - cm[i] for (ci, i, _), (cj, j, _) in pairwise(chosen) if ci == cj]

    # Assert
    assert chosen
    assert all(row in rows for _, row, rows in chosen)
    assert min(gaps) >= min_dist - 1e-12
