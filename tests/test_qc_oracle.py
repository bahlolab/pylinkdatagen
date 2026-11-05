"""Sex check and Mendel outputs compared with the r997-tiebreak oracle.

Each scenario is read with the reader pipeline from `test_readers_oracle`, then the
sex check, Mendel check and `-MendelErrors` action run as r997 runs them.
"""

import dataclasses
from dataclasses import dataclass
from pathlib import Path

import polars as pl
import pytest
from test_readers_oracle import (
    DATA,
    HAPMAP2U,
    RUNS,
    SCENARIOS,
    ReaderRun,
    Scenario,
    run_readers,
)

from pylinkdatagen.io import annotation
from pylinkdatagen.qc import (
    MendelAction,
    apply_mendel_action,
    chromosome_classes,
    mendel_errors,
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

pytestmark = pytest.mark.oracle

TABLES = (
    "chrX_HetRatePerSample.txt",
    "chrY_CallRatePerSample.txt",
    "MendelErrors.txt",
    "MendelErrorsPerSample.txt",
    "MendelErrorsPerSNP.txt",
    "MendelErrorsPerChromosome.txt",
)
WIPED = "familySpecificMendelianErrorGenotypesWiped.txt"

INPUTS = SCENARIOS | {
    "mps_famT": Scenario("m", "famT.ped", "famT.ws", HAPMAP2U),
    "affy_regions_x": dataclasses.replace(SCENARIOS["affy_all"], regions="2,7,X"),
}


@dataclass(frozen=True)
class QcScenario:
    """An oracle run: which reader inputs it uses and its Mendel action."""

    inputs: str
    action: MendelAction


QC_SCENARIOS = {
    "affy_all": QcScenario("affy_all", MendelAction.REMOVE_SNPS),
    "affy_keep_bin0": QcScenario("affy_all", MendelAction.KEEP),
    "affy_gpf_random": QcScenario("affy_all", MendelAction.REMOVE_GPF),
    "affy_regions_maf": QcScenario("affy_regions_maf", MendelAction.REMOVE_SNPS),
    "affy_freq_pophet": QcScenario("affy_freq_pophet", MendelAction.REMOVE_SNPS),
    "affy_random_default_seed_regions": QcScenario(
        "affy_regions_x", MendelAction.REMOVE_SNPS
    ),
    "mps_famA": QcScenario("mps_famA", MendelAction.REMOVE_SNPS),
    "mps_famM": QcScenario("mps_famM", MendelAction.REMOVE_SNPS),
    "mps_famM_hapmap3": QcScenario("mps_famM_hapmap3", MendelAction.REMOVE_SNPS),
    "mps_famT": QcScenario("mps_famT", MendelAction.REMOVE_SNPS),
    "illumina_famA_610": QcScenario("illumina_famA_610", MendelAction.REMOVE_SNPS),
    "illumina_famT_610": QcScenario("illumina_famT_610", MendelAction.REMOVE_SNPS),
}


@dataclass(frozen=True)
class QcRun:
    """Expected and actual table directories, and the markers kept."""

    expected: Path
    actual: Path
    action: MendelAction
    kept_ids: set[str]


def run_qc(scenario: Scenario, action: MendelAction, read: ReaderRun, out: Path):
    """Run the sex and Mendel checks and the action; write their tables to `out`."""
    frame = read.pedigree.frame
    regions = annotation.parse_regions(scenario.regions) if scenario.regions else None
    sexes = sex_check(read.markers, read.genotypes, read.pedigree, read.samples)
    write_x_het_rates(out / "chrX_HetRatePerSample.txt", frame, sexes)
    write_y_call_rates(out / "chrY_CallRatePerSample.txt", frame, sexes)
    check = mendel_errors(read.markers, read.genotypes, read.pedigree, read.samples)
    write_mendel_errors(out / "MendelErrors.txt", read.markers, check, regions)
    write_mendel_errors_per_sample(
        out / "MendelErrorsPerSample.txt", frame, check, regions
    )
    write_mendel_errors_per_snp(out / "MendelErrorsPerSNP.txt", check, frame.height)
    write_mendel_errors_per_chromosome(
        out / "MendelErrorsPerChromosome.txt", read.markers, check, regions
    )
    if action is MendelAction.REMOVE_GPF:
        write_wiped_genotypes(
            out / WIPED, read.markers, check, read.pedigree, read.samples
        )
    return apply_mendel_action(read.markers, check, read.pedigree, read.samples, action)


@pytest.fixture(scope="module")
def reader_cache():
    return {}


@pytest.fixture(scope="module", params=list(QC_SCENARIOS))
def qc_run(request, tmp_path_factory, reader_cache):
    name = request.param
    run = RUNS / name
    if not (run / "manifest.json").exists() or not DATA.exists():
        pytest.skip(f"no oracle run at {run}; see docs/testing.md")
    qc = QC_SCENARIOS[name]
    scenario = INPUTS[qc.inputs]
    if qc.inputs not in reader_cache:
        reader_cache[qc.inputs] = run_readers(
            scenario, run, tmp_path_factory.mktemp(f"{qc.inputs}_readers")
        )
    out = tmp_path_factory.mktemp(name)
    markers, _ = run_qc(scenario, qc.action, reader_cache[qc.inputs], out)
    # orderedSNPs.txt lists chromosomes 1-22 and those ending in X only.
    listed = chromosome_classes(markers).group >= 0
    kept = set(markers.frame.filter(pl.Series(listed))["id"].to_list())
    return QcRun(run / "out_tables", out, qc.action, kept)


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
    actual = (qc_run.actual / WIPED).read_text().splitlines()
    expected = (qc_run.expected / WIPED).read_text().splitlines()

    # Assert: r997 writes the rows in hash order
    assert actual[0] == expected[0]
    assert sorted(actual[1:]) == sorted(expected[1:])


def test_kept_markers_match_oracle(qc_run):
    # Act
    expected = ordered_snp_ids(qc_run.expected / "orderedSNPs.txt")

    # Assert
    assert qc_run.kept_ids == expected
