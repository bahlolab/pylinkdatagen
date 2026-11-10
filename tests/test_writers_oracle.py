"""MERLIN and PLINK writer outputs compared with the r997-tiebreak oracle.

Each run's inputs are read as in `test_readers_oracle.py` and its Mendel action
applied as in `test_qc_oracle.py`, which also wipes heterozygous male X calls. To
test the writers on their own, the selected markers come from the oracle's
`selectedSNPs.txt` and the chromosomes holding markers before selection from its
`orderedSNPs.txt`; `test_selection_oracle.py` checks selection itself.
"""

from collections.abc import Callable
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from oracle_support import (
    ORACLE_RUNS,
    ReaderRun,
    check_mendel,
    oracle_run_dir,
    scenario_regions,
)

from pylinkdatagen.io import pedigree
from pylinkdatagen.model import Markers
from pylinkdatagen.qc import apply_mendel_action
from pylinkdatagen.tables import Table
from pylinkdatagen.writers.common import (
    LinkageData,
    linkage_chromosome,
    linkage_data,
    output_chromosomes,
)
from pylinkdatagen.writers.merlin import write_merlin
from pylinkdatagen.writers.plink import write_plink

pytestmark = pytest.mark.oracle

BOTH = ("merlin", "plink")
WRITER_PROGRAMS = {
    "affy_keep_bin0": BOTH,
    "affy_all": BOTH,
    "affy_regions_maf": BOTH,
    "affy_random_seed7_bin05": ("merlin",),
    "mps_famA": BOTH,
    "mps_famM": BOTH,
    "mps_famM_hapmap3": BOTH,
    "illumina_famA_610": BOTH,
    "illumina_famT_610": BOTH,
}
"""Oracle runs with writer outputs, and which programs each wrote."""


def oracle_selection(markers: Markers, tables: Path) -> np.ndarray:
    """Rows of the oracle's selected markers, by slot, position and ID."""
    selected = set((tables / Table.SELECTED_SNPS).read_text().split())
    order = (
        markers.frame.with_row_index("row")
        .with_columns(linkage_chromosome(pl.col("chrom")).alias("slot"))
        .filter(pl.col("id").is_in(list(selected)))
        .sort("slot", "pos", "id")
    )
    return order["row"].to_numpy()


def oracle_present_slots(tables: Path) -> set[int]:
    """Slots with markers before selection, from `orderedSNPs.txt`."""
    lines = (tables / Table.ORDERED_SNPS).read_text().splitlines()[1:]
    return {int(f[0]) for f in (line.split("\t") for line in lines) if len(f) > 2}


def oracle_linkage_data(name: str, run: Path, read: ReaderRun) -> LinkageData:
    """The writers' input for an oracle run, with the oracle's marker selection."""
    oracle = ORACLE_RUNS[name]
    markers, genotypes = apply_mendel_action(
        read.markers, check_mendel(read), oracle.action
    )
    tables = run / "out_tables"
    return linkage_data(
        markers,
        genotypes,
        oracle_selection(markers, tables),
        read.pedigree.frame,
        read.samples,
        oracle.scenario.pop,
        output_chromosomes(
            oracle_present_slots(tables), scenario_regions(oracle.scenario)
        ),
        pedigree.output_stem(Path(oracle.scenario.ped), compat=True),
    )


def relative_files(directory: Path) -> list[Path]:
    return sorted(p.relative_to(directory) for p in directory.rglob("*") if p.is_file())


@pytest.fixture(scope="module", params=list(WRITER_PROGRAMS))
def writer_run(
    request, tmp_path_factory, oracle_readers: Callable[[str, Path], ReaderRun]
):
    name = request.param
    run = oracle_run_dir(name)
    programs = WRITER_PROGRAMS[name]
    out = tmp_path_factory.mktemp(name)
    read = oracle_readers(ORACLE_RUNS[name].inputs, run)
    data = oracle_linkage_data(name, run, read)
    if "merlin" in programs:
        write_merlin(out / "out_merlin", data, compat=True)
    if "plink" in programs:
        write_plink(out / "out_plink", data)
    return run, out, programs


@pytest.mark.parametrize("program", ["merlin", "plink"])
def test_writer_matches_oracle(writer_run, program):
    # Arrange
    run, out, programs = writer_run
    if program not in programs:
        pytest.skip(f"scenario does not write {program}")
    expected_dir, actual_dir = run / f"out_{program}", out / f"out_{program}"

    # Act
    expected_files = relative_files(expected_dir)
    actual_files = relative_files(actual_dir)
    differing = [
        str(f)
        for f in expected_files
        if f in actual_files
        and (expected_dir / f).read_bytes() != (actual_dir / f).read_bytes()
    ]

    # Assert
    assert expected_files
    assert actual_files == expected_files
    assert differing == []
