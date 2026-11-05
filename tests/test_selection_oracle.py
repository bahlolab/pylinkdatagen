"""Marker sorting and selection compared with the r997-tiebreak oracle.

Each scenario's inputs are read as in `test_readers_oracle.py`. Mendelian error
removal and WFHBS removal are not yet ported, so where a scenario removes SNPs the
marker set is taken from the oracle's own `orderedSNPs.txt`, which r997 writes after
those steps; sorting and selection are then checked in isolation. Selection runs as
compat mode would, with the last marker of each chromosome binned alone (bug 4).
"""

from dataclasses import dataclass
from pathlib import Path

import polars as pl
import pytest
from test_readers_oracle import (
    DATA,
    HAPMAP2U,
    RUNS,
    SCENARIOS,
    Scenario,
    run_readers,
)

from pylinkdatagen.io import annotation
from pylinkdatagen.legacy.drand48 import PerlRand
from pylinkdatagen.model import Markers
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

pytestmark = pytest.mark.oracle


@dataclass(frozen=True)
class Run:
    """How an oracle scenario reads its inputs and selects markers."""

    reader: Scenario
    binsize: float = 0.3
    min_dist: float | None = None
    seed: int | None = None
    removes_snps: bool = True


SELECTION_RUNS = {
    "affy_all": Run(SCENARIOS["affy_all"]),
    "affy_keep_bin0": Run(SCENARIOS["affy_all"], binsize=0, removes_snps=False),
    "affy_gpf_random": Run(SCENARIOS["affy_all"], seed=12345),
    "affy_wfhbs": Run(SCENARIOS["affy_all"]),
    "affy_freq_pophet": Run(SCENARIOS["affy_freq_pophet"]),
    "affy_regions_maf": Run(SCENARIOS["affy_regions_maf"], binsize=0.5, min_dist=0.3),
    "mps_famA": Run(SCENARIOS["mps_famA"]),
    "mps_famT": Run(Scenario("m", "famT.ped", "famT.ws", HAPMAP2U)),
    "mps_famM": Run(SCENARIOS["mps_famM"]),
    "mps_famM_hapmap3": Run(SCENARIOS["mps_famM_hapmap3"]),
    "illumina_famA_610": Run(SCENARIOS["illumina_famA_610"]),
    "illumina_famT_610": Run(SCENARIOS["illumina_famT_610"]),
    "affy_random_seed7_bin05": Run(
        SCENARIOS["affy_all"], binsize=0.5, min_dist=0.1, seed=7
    ),
    "affy_random_default_seed_regions": Run(
        Scenario(
            "a",
            "ped1.ped",
            "wsf",
            SCENARIOS["affy_all"].annot,
            calls=SCENARIOS["affy_all"].calls,
            regions="2,7,X",
        ),
        seed=12345,
    ),
    "mps_famM_random": Run(
        SCENARIOS["mps_famM"], binsize=0.2, min_dist=0.05, seed=2026
    ),
}
TABLES = (
    "SNP_TotalCountPerChromosome.txt",
    "orderedSNPs.txt",
    "missingMarkers.txt",
    "SNP_SelectedCountPerChromosome.txt",
)


def oracle_marker_ids(tables: Path) -> pl.Series:
    """IDs r997 listed in `orderedSNPs.txt`, after its Mendel and WFHBS removal."""
    lines = (tables / "orderedSNPs.txt").read_text().splitlines()[1:]
    return pl.Series([line.split("\t")[1] for line in lines if "\t" in line])


def keep_oracle_markers(markers: Markers, tables: Path) -> Markers:
    """Markers that r997 still held when it sorted them."""
    keep = markers.frame["id"].is_in(oracle_marker_ids(tables).implode())
    return Markers(markers.frame.filter(keep), markers.format, markers.freq_allele)


def run_selection(
    run: Run, tables: Path, out: Path
) -> tuple[OrderedMarkers, Selection]:
    """Sort and select a scenario's markers and write the five tables to `out`."""
    markers = run_readers(run.reader, tables.parent, out).markers
    if run.removes_snps:
        markers = keep_oracle_markers(markers, tables)
    regions = (
        annotation.parse_regions(run.reader.regions) if run.reader.regions else None
    )
    ordered = sort_markers(markers, regions)
    min_dist = default_min_dist(run.binsize) if run.min_dist is None else run.min_dist
    rng = PerlRand(run.seed) if run.seed is not None else None
    selection = select_markers(
        ordered, run.reader.pop, run.binsize, min_dist, rng, last_marker_alone=True
    )
    write_total_counts(out / "SNP_TotalCountPerChromosome.txt", ordered)
    write_ordered_snps(out / "orderedSNPs.txt", ordered, run.reader.pop)
    write_missing_markers(out / "missingMarkers.txt", ordered, selection)
    write_selected_snps(out / "selectedSNPs.txt", ordered, selection)
    if run.binsize != 0:
        write_selected_counts(
            out / "SNP_SelectedCountPerChromosome.txt", ordered, selection
        )
    return ordered, selection


@pytest.fixture(scope="module", params=list(SELECTION_RUNS))
def selection_run(request, tmp_path_factory):
    name = request.param
    run = RUNS / name
    if not (run / "manifest.json").exists() or not DATA.exists():
        pytest.skip(f"no oracle run at {run}; see docs/testing.md")
    out = tmp_path_factory.mktemp(name)
    run_selection(SELECTION_RUNS[name], run / "out_tables", out)
    return run / "out_tables", out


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
    actual_ids = (actual / "selectedSNPs.txt").read_text().splitlines()
    expected_ids = (expected / "selectedSNPs.txt").read_text().splitlines()

    # Assert
    assert len(actual_ids) == len(set(actual_ids))
    assert sorted(actual_ids) == sorted(expected_ids)
