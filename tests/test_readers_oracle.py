"""Reader outputs compared with the r997-tiebreak oracle's first tables.

Each scenario reads the same inputs as the oracle run and writes `pedigree.txt`,
`genotypeCallRateHomHetMiss.txt` and the sex-chromosome SNP tables. Sequencing
scenarios read the `calls.brlmm` that the oracle's vcf2linkdatagen step wrote.
"""

import os
from dataclasses import dataclass, field
from pathlib import Path

import pytest

from pylinkdatagen.io import annotation, pedigree
from pylinkdatagen.io.genotypes import brlmm, illumina
from pylinkdatagen.match import intersect, recode_illumina
from pylinkdatagen.model import Genotypes, SampleMap
from pylinkdatagen.tables import (
    write_call_rates,
    write_pedigree_table,
    write_sex_chromosome_tables,
)

pytestmark = pytest.mark.oracle

CACHE = Path(
    os.environ.get("PYLINKDATAGEN_CACHE", Path.home() / ".cache" / "pylinkdatagen")
)
DATA = CACHE / "data"
RUNS = CACHE / "oracle" / "r997-tiebreak" / "seed0"
SMITH = DATA / "smith" / "smith_kr_et_al_2011_test_data"
AFFY_ANNOT = DATA / "annot" / "mappingfiles_affy_build37" / "annot6.txt"
HAPMAP2U = DATA / "annot" / "mps" / "annotHapMap2U.txt"
HAPMAP3U = DATA / "annot" / "mps" / "annotHapMap3U.txt"
ILLUMINA_610 = DATA / "annot" / "annotIllumina" / "annot610.txt"
EXACT_TABLES = ("pedigree.txt", "genotypeCallRateHomHetMiss.txt")
NUMERIC_TABLES = ("chrX_SNPs.txt", "chrY_SNPs.txt", "chrMT_SNPs.txt")
MISSING_TOKENS = {"NA", "-", "---"}


@dataclass(frozen=True)
class Scenario:
    """Inputs of one oracle scenario, in r997 terms."""

    data: str
    ped: str
    samples: str
    annot: Path
    pop: str = "CEU"
    calls: Path | None = None
    regions: str | None = None
    min_maf: float | None = None
    pop_het_test: bool = False
    log: dict[str, int] = field(default_factory=dict)


AFFY_CALLS = DATA / "affy" / "testdata" / "calls.txt"
SCENARIOS = {
    "affy_all": Scenario(
        "a",
        "ped1.ped",
        "wsf",
        AFFY_ANNOT,
        calls=AFFY_CALLS,
        log={
            "total": 934088,
            "usable": 931888,
            "absent_annot": 1933,
            "matched": 904667,
        },
    ),
    "affy_regions_maf": Scenario(
        "a",
        "ped1.ped",
        "wsf",
        AFFY_ANNOT,
        calls=AFFY_CALLS,
        regions="1,5,22",
        min_maf=0.1,
    ),
    "affy_freq_pophet": Scenario(
        "a",
        "ped1.ped",
        "wsf",
        AFFY_ANNOT,
        calls=AFFY_CALLS,
        pop="YRI",
        pop_het_test=True,
    ),
    "mps_famA": Scenario("m", "famA.ped", "famA.ws", HAPMAP2U),
    "mps_famM": Scenario("m", "famM.ped", "famM.ws", HAPMAP2U),
    "mps_famM_hapmap3": Scenario(
        "m", "famM.ped", "famM.ws", HAPMAP3U, pop="TSI", log={"usable": 1380879}
    ),
    "illumina_famA_610": Scenario("i", "famA.ped", "famA.wsl", ILLUMINA_610),
    "illumina_famT_610": Scenario(
        "i",
        "famT.ped",
        "famT.wsl",
        ILLUMINA_610,
        log={
            "usable": 578249,
            "absent_annot": 16506,
            "matched": 575837,
            "unrecoded": 0,
        },
    ),
}


def read_samples(path: Path) -> SampleMap:
    if path.suffix == ".wsl":
        return pedigree.read_which_samples_list(path)
    return pedigree.read_which_samples_file(path)


def run_readers(scenario: Scenario, run: Path, out: Path) -> dict[str, int]:
    """Read a scenario's inputs as r997 does and write the early tables to `out`."""
    frame = pedigree.read_pedigree(run / scenario.ped, header="legacy")
    samples = read_samples(run / scenario.samples)
    pedigree.check_sample_count(frame, samples)
    write_pedigree_table(out / "pedigree.txt", frame, samples)
    pedigree.build_pedigree(frame)
    ids = pedigree.sample_ids(frame, samples)

    markers, annot_report = annotation.read_annotation(scenario.annot)
    markers = annotation.filter_annotation(
        markers,
        scenario.pop,
        regions=annotation.parse_regions(scenario.regions)
        if scenario.regions
        else None,
        min_maf=scenario.min_maf,
        pop_het_test=scenario.pop_het_test,
    )
    write_sex_chromosome_tables(out, markers, scenario.pop)
    counts = {"total": annot_report.total_lines, "usable": markers.frame.height}
    markers = annotation.dedupe_last(markers)

    if scenario.data == "i":
        paths = illumina.final_report_paths(f"{SMITH}/", samples)
        reports = [illumina.read_final_report(p) for p in paths]
        allele_calls, tallies = illumina.combine_final_reports(reports, ids)
        markers, allele_calls, match = intersect(markers, allele_calls)
        markers, genotypes, counts["unrecoded"] = recode_illumina(markers, allele_calls)
    else:
        columns = [samples.columns[i] for i in samples.genotyped()]
        calls = scenario.calls or run / "calls.brlmm"
        geno, tallies = brlmm.read_brlmm(
            calls, columns, ids, affy_only=scenario.data == "a"
        )
        markers, genotypes, match = intersect(markers, geno)
    assert isinstance(genotypes, Genotypes)
    write_call_rates(out / "genotypeCallRateHomHetMiss.txt", ids, tallies)
    counts["absent_annot"] = match.absent_from_annotation
    counts["matched"] = match.matched
    return counts


def fields_match(actual: str, expected: str) -> bool:
    """Numbers equal as floats, missing tokens equal, text exact."""
    try:
        return float(actual) == float(expected)
    except ValueError:
        return actual == expected or {actual, expected} <= MISSING_TOKENS


def assert_tables_match(actual: Path, expected: Path) -> None:
    actual_lines = actual.read_text().splitlines()
    expected_lines = expected.read_text().splitlines()
    assert len(actual_lines) == len(expected_lines)
    for n, (a, e) in enumerate(zip(actual_lines, expected_lines, strict=True), start=1):
        a_fields, e_fields = a.split("\t"), e.split("\t")
        assert len(a_fields) == len(e_fields), f"line {n}: {a!r} != {e!r}"
        assert all(map(fields_match, a_fields, e_fields)), f"line {n}: {a!r} != {e!r}"


@pytest.fixture(scope="module", params=list(SCENARIOS))
def reader_run(request, tmp_path_factory):
    name = request.param
    run = RUNS / name
    if not (run / "manifest.json").exists() or not DATA.exists():
        pytest.skip(f"no oracle run at {run}; see docs/testing.md")
    out = tmp_path_factory.mktemp(name)
    counts = run_readers(SCENARIOS[name], run, out)
    return SCENARIOS[name], run / "out_tables", out, counts


def test_exact_tables_match_oracle(reader_run):
    # Arrange
    _, expected, actual, _ = reader_run

    # Act
    mismatched = [
        t
        for t in EXACT_TABLES
        if (actual / t).read_bytes() != (expected / t).read_bytes()
    ]

    # Assert
    assert mismatched == []


@pytest.mark.parametrize("table", NUMERIC_TABLES)
def test_sex_chromosome_tables_match_oracle(reader_run, table):
    # Arrange
    _, expected, actual, _ = reader_run

    # Act and assert
    assert_tables_match(actual / table, expected / table)


def test_counts_match_oracle_log(reader_run):
    # Arrange
    scenario, _, _, counts = reader_run

    # Assert
    assert {k: counts[k] for k in scenario.log} == scenario.log


@pytest.mark.divergence(28)
def test_universal_annotation_works_with_final_reports(tmp_path):
    # Bug 28: r997 reads 0 usable SNPs from HapMap2U with -data i -chip 7.
    # Arrange
    run = RUNS / "illumina_famT_hapmap2u"
    if not (run / "manifest.json").exists():
        pytest.skip(f"no oracle run at {run}; see docs/testing.md")
    scenario = Scenario(
        "i", "famT.ped", "famT.wsl", annotation.annotation_path("i", 7, HAPMAP2U.parent)
    )

    # Act
    counts = run_readers(scenario, run, tmp_path)

    # Assert
    assert counts["matched"] > 500_000
