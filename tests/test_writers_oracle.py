"""MERLIN and PLINK writer outputs compared with the r997-tiebreak oracle.

Each run's inputs are read as in `test_readers_oracle.py` and its Mendel action and
WFHBS removal applied as in `test_qc_oracle.py`, which also wipes heterozygous male
X calls. To test the writers on their own, the selected markers come from the
oracle's `selectedSNPs.txt` and the chromosomes holding markers before selection
from its `orderedSNPs.txt`; `test_selection_oracle.py` checks selection itself.
"""

import shutil
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from oracle_support import (
    ORACLE_RUNS,
    ReaderRun,
    checked_markers,
    oracle_run_dir,
    r997_bytes,
    r997_text,
    scenario_regions,
)
from test_qc_oracle import qc_run_for

from pylinkdatagen.io import pedigree
from pylinkdatagen.model import Markers
from pylinkdatagen.options import MendelAction
from pylinkdatagen.tables import Table
from pylinkdatagen.writers.common import (
    LinkageData,
    linkage_chromosome,
    linkage_data,
    output_chromosomes,
)
from pylinkdatagen.writers.merlin import (
    analysis_lines,
    dat_halves,
    is_genome_script,
    r997_readme,
    script_difference,
    script_stem,
    write_merlin,
)
from pylinkdatagen.writers.morgan import write_morgan
from pylinkdatagen.writers.plink import write_plink

pytestmark = pytest.mark.oracle

BOTH = ("merlin", "plink")
WITH_MORGAN = ("merlin", "plink", "morgan")
WRITER_PROGRAMS = {
    "affy_keep_bin0": BOTH,
    "affy_all": WITH_MORGAN,
    "affy_regions_maf": BOTH,
    "affy_random_seed7_bin05": ("merlin",),
    "affy_wfhbs": ("merlin", "morgan"),
    "affy_wfhbs_union_fams": ("merlin",),
    "affy_wfhbs_inter_fams": ("merlin",),
    "mps_famA": WITH_MORGAN,
    "mps_famM": WITH_MORGAN,
    "mps_famM_hapmap3": BOTH,
    "illumina_famA_610": BOTH,
    "illumina_famT_610": BOTH,
    "illumina_famT_probe_ids": BOTH,
    "illumina_famT_probe_ids_gpf": BOTH,
}
"""Oracle runs with writer outputs, and which programs each wrote."""
LOST_GENOTYPES = ("illumina_famT_probe_ids", "illumina_famT_probe_ids_gpf")
"""Runs whose r997 `.ped` files hold every genotype as AA (divergence 47)."""


def oracle_selection(markers: Markers, tables: Path) -> np.ndarray:
    """Rows of the oracle's selected markers, by slot, position and ID."""
    selected = set(r997_text(tables / Table.SELECTED_SNPS).split())
    order = (
        markers.frame.with_row_index("row")
        .with_columns(linkage_chromosome(pl.col("chrom")).alias("slot"))
        .filter(pl.col("id").is_in(list(selected)))
        .sort("slot", "pos", "id")
    )
    return order["row"].to_numpy()


def oracle_present_slots(tables: Path) -> set[int]:
    """Slots with markers before selection, from `orderedSNPs.txt`."""
    lines = r997_text(tables / Table.ORDERED_SNPS).splitlines()[1:]
    return {int(f[0]) for f in (line.split("\t") for line in lines) if len(f) > 2}


def oracle_linkage_data(name: str, run: Path, read: ReaderRun) -> LinkageData:
    """The writers' input for an oracle run, with the oracle's marker selection."""
    oracle = ORACLE_RUNS[name]
    markers, genotypes = checked_markers(oracle, read)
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
        pedigree.output_stem(Path(oracle.scenario.ped), r997=True),
    )


def relative_files(directory: Path) -> list[Path]:
    return sorted(p.relative_to(directory) for p in directory.rglob("*") if p.is_file())


MERLIN_RUNS = [n for n, programs in WRITER_PROGRAMS.items() if "merlin" in programs]
PLINK_RUNS = [n for n, programs in WRITER_PROGRAMS.items() if "plink" in programs]
MORGAN_RUNS = [n for n, programs in WRITER_PROGRAMS.items() if "morgan" in programs]
PROBE_RUNS = [n for n in WRITER_PROGRAMS if n in LOST_GENOTYPES]
WriterRun = tuple[str, Path, Path]
"""An oracle run's name, its cached directory, and the port's output directory."""
_written: dict[str, WriterRun] = {}


def written_run(
    name: str,
    tmp_path_factory: pytest.TempPathFactory,
    oracle_readers: Callable[[str, Path], ReaderRun],
) -> WriterRun:
    """Write the port's MERLIN and PLINK files for a run once per session."""
    if name not in _written:
        run = oracle_run_dir(name)
        programs = WRITER_PROGRAMS[name]
        out = tmp_path_factory.mktemp(name)
        read = oracle_readers(ORACLE_RUNS[name].inputs, run)
        data = oracle_linkage_data(name, run, read)
        if "merlin" in programs:
            write_merlin(out / "out_merlin", data, r997=True)
        if "plink" in programs:
            write_plink(out / "out_plink", data)
        if "morgan" in programs:
            write_morgan(out / "out_morgan", data, r997=True)
        _written[name] = (name, run, out)
    return _written[name]


@pytest.fixture(scope="module", params=MERLIN_RUNS)
def merlin_run(
    request: pytest.FixtureRequest,
    tmp_path_factory: pytest.TempPathFactory,
    oracle_readers: Callable[[str, Path], ReaderRun],
) -> WriterRun:
    return written_run(request.param, tmp_path_factory, oracle_readers)


@pytest.fixture(scope="module", params=PLINK_RUNS)
def plink_run(
    request: pytest.FixtureRequest,
    tmp_path_factory: pytest.TempPathFactory,
    oracle_readers: Callable[[str, Path], ReaderRun],
) -> WriterRun:
    return written_run(request.param, tmp_path_factory, oracle_readers)


@pytest.fixture(scope="module", params=MORGAN_RUNS)
def morgan_run(
    request: pytest.FixtureRequest,
    tmp_path_factory: pytest.TempPathFactory,
    oracle_readers: Callable[[str, Path], ReaderRun],
) -> WriterRun:
    return written_run(request.param, tmp_path_factory, oracle_readers)


@pytest.fixture(scope="module", params=PROBE_RUNS)
def probe_run(
    request: pytest.FixtureRequest,
    tmp_path_factory: pytest.TempPathFactory,
    oracle_readers: Callable[[str, Path], ReaderRun],
) -> WriterRun:
    return written_run(request.param, tmp_path_factory, oracle_readers)


def test_merlin_writer_matches_oracle(merlin_run: WriterRun) -> None:
    check_writer(merlin_run, "merlin")


def test_plink_writer_matches_oracle(plink_run: WriterRun) -> None:
    check_writer(plink_run, "plink")


def test_morgan_writer_matches_oracle(morgan_run: WriterRun) -> None:
    check_writer(morgan_run, "morgan")


def check_writer(written: WriterRun, program: str) -> None:
    # Arrange
    name, run, out = written
    expected_dir, actual_dir = run / f"out_{program}", out / f"out_{program}"

    # Act
    expected_files = relative_files(expected_dir)
    actual_files = relative_files(actual_dir)
    differing = [
        str(f)
        for f in expected_files
        if f in actual_files
        and r997_bytes(expected_dir / f) != (actual_dir / f).read_bytes()
        # r997 loses the genotypes in these files (divergence 47), tested below.
        and not (name in LOST_GENOTYPES and f.suffix == ".ped")
        # The run scripts differ by design (divergence 61), tested below.
        and f.suffix != ".in"
        and f.name != "README.txt"
    ]

    # Assert
    assert expected_files
    assert actual_files == expected_files
    assert differing == []


@pytest.mark.divergence(61)
def test_merlin_scripts_differ_from_r997_only_in_the_folder_handling(
    merlin_run: WriterRun,
) -> None:
    # Bug 61: r997 moves param.tbl and shares wiped.* between scripts.
    # Arrange
    _, run, out = merlin_run
    expected = sorted((run / "out_merlin").rglob("*.in"))
    ports = [out / "out_merlin" / p.relative_to(run / "out_merlin") for p in expected]

    # Act
    r997 = [r997_text(p) for p in expected]
    port = [p.read_text() for p in ports]

    # Assert
    assert expected
    for path, theirs, ours in zip(ports, r997, port, strict=True):
        assert "mv param.tbl temp.tbl" in theirs
        assert "temp.tbl" not in ours
        stem = script_stem(path.name)
        halves = dat_halves(path.parent, stem) if is_genome_script(path.name) else None
        assert script_difference(theirs, ours, halves, stem) is None
        # The analysis follows the last error check, as in r997.
        lines = ours.splitlines()
        last_check = max(i for i, line in enumerate(lines) if "--error" in line)
        assert lines.index(analysis_lines(ours)[0]) > last_check


@pytest.mark.divergence(61)
def test_merlin_readmes_differ_from_r997_only_in_the_advice_on_running_scripts(
    merlin_run: WriterRun,
) -> None:
    # Arrange
    _, run, out = merlin_run
    expected = sorted((run / "out_merlin").rglob("README.txt"))

    # Act
    differing = [
        p
        for p in expected
        if r997_text(p)
        != r997_readme(
            (out / "out_merlin" / p.relative_to(run / "out_merlin")).read_text()
        )
    ]

    # Assert
    assert expected
    assert differing == []


def has_allele_b(path: Path) -> bool:
    """Whether a `.ped` file has a genotype with allele 2 (PLINK or MERLIN)."""
    for line in path.read_text().splitlines():
        fields = line.split()
        if path.name.startswith("plink"):
            genotypes = fields[6:]
        else:
            genotypes = [f for f in fields if "/" in f]
        if any("2" in genotype for genotype in genotypes):
            return True
    return False


@pytest.mark.divergence(48)
def test_map_files_name_markers_by_rs_name_when_probe_ids_differ(
    probe_run: WriterRun,
) -> None:
    # Bug 48: r997 prints Probe_set_ID in the MERLIN and PLINK files.
    # Arrange
    _, run, out = probe_run
    maps = [
        Path(folder) / f
        for folder in ("out_plink", "out_merlin")
        for f in relative_files(run / folder)
        if f.suffix == ".map"
    ]

    # Act
    r997 = [(run / m).read_text() for m in maps]
    ours = [(out / m).read_text() for m in maps]

    # Assert
    assert maps
    assert all("P_rs" in text for text in r997)
    assert not any("P_rs" in text for text in ours)


@pytest.mark.divergence(47)
def test_ped_files_keep_genotypes_when_probe_ids_differ_from_rs_names(
    probe_run: WriterRun,
) -> None:
    # Bug 47: r997 writes every genotype as AA when the probe ID is not the rs name.
    # Arrange
    _, run, out = probe_run
    peds = [
        Path(folder) / f
        for folder in ("out_plink", "out_merlin")
        for f in relative_files(run / folder)
        if f.suffix == ".ped"
    ]

    # Act
    r997_has_b = [p for p in peds if has_allele_b(run / p)]
    port_lacks_b = [p for p in peds if not has_allele_b(out / p)]

    # Assert
    assert peds
    assert r997_has_b == []
    assert port_lacks_b == []


READ_RS_NAMES = "illumina_famT_610"
"""The run that reads the same FinalReports with annotation names equal to rs names."""


def families_in_order(directory: Path, program: str) -> list[str]:
    """The family ID of each individual, in the order of the `.ped` rows."""
    ped = (
        directory / "plink.ped"
        if program == "plink"
        else next(iter(sorted(directory.glob("merlin_*.ped"))))
    )
    return [line.split()[0] for line in ped.read_text().splitlines()]


def genotypes_by_marker(directory: Path, program: str) -> dict[str, tuple[str, ...]]:
    """Each marker's genotypes over the individuals, from the `.map` and `.ped` files."""
    found: dict[str, tuple[str, ...]] = {}
    if program == "plink":
        names = [
            m.split()[1] for m in (directory / "plink.map").read_text().splitlines()
        ]
        rows = [
            line.split()[6:]
            for line in (directory / "plink.ped").read_text().splitlines()
        ]
        pairs = [[" ".join(r[i : i + 2]) for i in range(0, len(r), 2)] for r in rows]
        return {n: tuple(p[i] for p in pairs) for i, n in enumerate(names)}
    for ped in sorted(directory.glob("merlin_*.ped")):
        names = [
            m.split("\t")[1]
            for m in ped.with_suffix(".map").read_text().splitlines()[1:]
        ]
        rows = [line.split()[5:] for line in ped.read_text().splitlines()]
        found |= {n: tuple(r[i] for r in rows) for i, n in enumerate(names)}
    return found


@pytest.mark.divergence(47)
@pytest.mark.parametrize("program", BOTH)
def test_ped_genotypes_match_the_run_that_reads_rs_names(
    program: str,
    probe_run: WriterRun,
    tmp_path_factory: pytest.TempPathFactory,
    oracle_readers: Callable[[str, Path], ReaderRun],
) -> None:
    # Arrange: r997's famT run on the public annotation has no probe IDs, so its
    # genotypes are right. The probe ID annotation only renames markers and moves some.
    name, _, out = probe_run
    reference = oracle_run_dir(READ_RS_NAMES) / f"out_{program}"
    wiped = {"plink": "0 0", "merlin": "0/0"}[program]

    wiped_pairs = set()
    if name.endswith("_gpf"):
        qc = qc_run_for(name, tmp_path_factory, oracle_readers)
        table = (qc.actual / Table.WIPED_GENOTYPES).read_text().splitlines()[1:]
        wiped_pairs = {(f[0], f[3]) for f in (row.split("\t") for row in table)}

    # Act
    ours = genotypes_by_marker(out / f"out_{program}", program)
    theirs = genotypes_by_marker(reference, program)
    families = families_in_order(out / f"out_{program}", program)
    shared = ours.keys() & theirs.keys()
    differing = [
        m
        for m in shared
        for family, a, b in zip(families, ours[m], theirs[m], strict=True)
        # -MendelErrors removeGPF wipes a family's calls at the markers that the port's
        # own wiped-genotype table lists for it, and nowhere else.
        if a != b and not (a == wiped and (family, m) in wiped_pairs)
    ]

    # Assert
    assert len(shared) > 0.9 * len(ours)
    assert wiped_pairs or not name.endswith("_gpf")
    assert differing == []


PLINK_CHECK = Path(__file__).parents[1] / "scripts" / "plink_check.py"


@pytest.mark.skipif(
    shutil.which("plink") is None or shutil.which("plink2") is None,
    reason="needs plink (1.9) and plink2 on PATH",
)
def test_plink_reads_writer_output(plink_run: WriterRun) -> None:
    # Arrange
    name, _, out = plink_run
    mendel = (
        ["--mendel"] if ORACLE_RUNS[name].action is MendelAction.REMOVE_SNPS else []
    )
    command = [
        sys.executable,
        "-I",
        str(PLINK_CHECK),
        "--plink",
        str(out / "out_plink"),
    ]

    # Act
    result = subprocess.run(
        command + mendel, check=False, capture_output=True, text=True
    )

    # Assert
    assert result.returncode == 0, result.stdout + result.stderr
