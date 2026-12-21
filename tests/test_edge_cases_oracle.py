"""Synthetic edge cases through r997-tiebreak and `linkdatagen run --finalreport`.

Each case is a folder under `tests/oracle/edge/` made by `generate.py`, with a legacy
Illumina annotation, a pedigree, a sample list for r997 and FinalReports. The
`edge_<case>` scenarios of `tests/oracle/scenarios.toml` run r997 on them. A case
either gives the same outputs from both programs, or it is one where r997 stops with a
Perl error or carries on with nothing, and the port stops with a clear message
(entries 8, 68 and 69 of the differences page). The tests that do not read r997's
outputs run without the oracle cache.
"""

from pathlib import Path

import pytest
from oracle_support import oracle_run_dir, r997_bytes
from typer.testing import CliRunner

from pylinkdatagen.cli import app

EDGE = Path(__file__).parent / "oracle" / "edge"
TABLES = (
    "orderedSNPs.txt",
    "pedigree.txt",
    "MendelErrors.txt",
    "MendelErrorsPerChromosome.txt",
    "MendelErrorsPerSample.txt",
    "MendelErrorsPerSNP.txt",
    "SNP_SelectedCountPerChromosome.txt",
    "SNP_TotalCountPerChromosome.txt",
    "genotypeCallRateHomHetMiss.txt",
    "missingMarkers.txt",
)
"""r997 tables that `run` writes with the same bytes when no divergence reaches them."""
MERLIN_SUFFIXES = (".dat", ".freq", ".map", ".ped")
"""Per-chromosome MERLIN files compared byte for byte (the scripts differ by entry 45)."""
OUTPUT_SCENARIOS = (
    "edge_base",
    "edge_one_sample",
    "edge_no_typed_parents",
    "edge_empty_chrom",
    "edge_all_missing_child",
    "edge_crlf_calls",
    "edge_crlf_annot",
    "edge_crlf_ped",
    "edge_gz_calls",
    "edge_bz2_calls",
    "edge_dup_annot",
    "edge_equal_cm_bins",
    "edge_one_snp_chrom",
)
"""Scenarios whose outputs the port is compared with, file by file. The last has
the documented difference of entry 64."""
STOP_SCENARIOS = (
    "edge_all_missing_all",
    "edge_empty_report",
    "edge_header_only_report",
    "edge_empty_annot",
    "edge_header_only_annot",
    "edge_dup_report_same",
    "edge_dup_report_conflict",
    "edge_empty_ped",
)
"""Scenarios where r997 stops or carries on with nothing, and the test compares that
with the port's stop (entries 8, 68 and 69, or both programs stopping)."""
SAME_AS_R997 = tuple(
    n.removeprefix("edge_") for n in OUTPUT_SCENARIOS if n != "edge_one_snp_chrom"
)
SAME_AS_BASE = ("crlf_calls", "crlf_annot", "crlf_ped", "gz_calls", "bz2_calls")
"""Cases that hold the base data in another form, so their outputs equal the base's."""


def run_port(case: str, out: Path) -> tuple[int, str, Path]:
    """Run `linkdatagen run --finalreport` on a case; return exit code, text and `out`."""
    folder = EDGE / case
    result = CliRunner().invoke(
        app,
        [
            "run",
            "--ped", str(folder / "fam.ped"),
            "--finalreport", f"{folder}/",
            "--annot", str(folder / "annot610.txt"),
            "--pop", "CEU",
            "--out", str(out),
            "--sex-check", "off",
            "--relatedness-check", "off",
        ],
    )  # fmt: skip
    return result.exit_code, result.output + str(result.exception or ""), out


def r997_exit_status(run: Path) -> int:
    """The exit status of r997 in a scenario that stops, from `ldg_exit.txt`."""
    return int((run / "ldg_exit.txt").read_text())


def r997_log(run: Path) -> str:
    return (run / "step1.log").read_text()


def chromosome_files(directory: Path) -> list[Path]:
    return sorted(
        p
        for p in directory.glob("merlin_*_fam.*")
        if p.suffix in MERLIN_SUFFIXES and p.parent == directory
    )


@pytest.fixture(scope="module")
def port_runs(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Path]:
    """The port's output folder for every case that it can run."""
    runs: dict[str, Path] = {}
    for case in dict.fromkeys((*SAME_AS_R997, "one_snp_chrom")):
        code, text, out = run_port(case, tmp_path_factory.mktemp(case))
        assert code == 0, f"{case}: {text}"
        runs[case] = out
    return runs


@pytest.mark.oracle
@pytest.mark.parametrize("case", SAME_AS_R997)
def test_outputs_match_r997(case: str, port_runs: dict[str, Path]) -> None:
    # Arrange
    run = oracle_run_dir(f"edge_{case}")
    out = port_runs[case]

    # Act
    tables = [
        name
        for name in TABLES
        if r997_bytes(run / "out_tables" / name) != (out / name).read_bytes()
    ]
    theirs = set((run / "out_tables" / "selectedSNPs.txt").read_text().split())
    ours = set((out / "selectedSNPs.txt").read_text().split())
    merlin = [
        p.name
        for p in chromosome_files(run / "out_merlin")
        if p.read_bytes() != (out / "merlin" / p.name).read_bytes()
    ]
    plink = [
        name
        for name in ("plink.map", "plink.ped")
        if (run / "out_plink" / name).read_bytes()
        != (out / "plink" / name).read_bytes()
    ]

    # Assert
    assert tables == []
    assert ours == theirs
    assert len(ours) > 0
    assert merlin == []
    assert plink == []


@pytest.mark.oracle
@pytest.mark.divergence(64)
def test_chromosome_with_one_snp_has_no_merlin_files_in_the_port(
    port_runs: dict[str, Path],
) -> None:
    # Arrange: chromosome 2 has one annotation SNP, which neither program selects.
    run = oracle_run_dir("edge_one_snp_chrom")
    out = port_runs["one_snp_chrom"]
    theirs = {p.name for p in chromosome_files(run / "out_merlin")}
    ours = {p.name for p in chromosome_files(out / "merlin")}

    # Act
    tables = [
        name
        for name in TABLES
        if r997_bytes(run / "out_tables" / name) != (out / name).read_bytes()
    ]
    r997_map = (run / "out_merlin" / "merlin_2_fam.map").read_text()

    # Assert
    assert tables == []
    assert r997_map == "CHROMOSOME\tMARKER\tPOSITION\n"
    assert theirs - ours == {f"merlin_2_fam{s}" for s in MERLIN_SUFFIXES}
    assert ours <= theirs


@pytest.mark.parametrize("case", SAME_AS_BASE)
def test_other_forms_of_the_base_data_give_the_base_outputs(
    case: str, port_runs: dict[str, Path]
) -> None:
    # Arrange
    base, other = port_runs["base"], port_runs[case]
    names = sorted(p.relative_to(base) for p in base.rglob("*") if p.is_file())

    # Act
    different = [
        str(n)
        for n in names
        if n.name != "run.json" and (base / n).read_bytes() != (other / n).read_bytes()
    ]

    # Assert
    assert len(names) > 20
    assert different == []


@pytest.mark.oracle
@pytest.mark.divergence(68)
def test_run_without_any_call_stops_where_r997_carries_on(tmp_path: Path) -> None:
    # Arrange: every sample is missing at every SNP.
    run = oracle_run_dir("edge_all_missing_all")

    # Act
    code, text, _ = run_port("all_missing_all", tmp_path / "out")
    selected = (run / "out_tables" / "selectedSNPs.txt").read_text().split()
    log = r997_log(run)

    # Assert
    assert "Finished at" in log
    assert len(selected) > 0
    assert code == 1
    assert "no annotation site has a genotype call in the FinalReports" in text


@pytest.mark.oracle
@pytest.mark.divergence(69)
@pytest.mark.parametrize("case", ["empty_report", "header_only_report"])
def test_empty_final_report_stops_where_r997_divides_by_zero(
    case: str, tmp_path: Path
) -> None:
    # Arrange
    run = oracle_run_dir(f"edge_{case}")

    # Act
    code, text, _ = run_port(case, tmp_path / "out")

    # Assert
    assert r997_exit_status(run) == 255
    assert "Illegal division by zero" in r997_log(run)
    assert code == 1
    assert "C1.FinalReport.txt" in text
    assert "is not readable" in text


@pytest.mark.oracle
@pytest.mark.divergence(8)
@pytest.mark.parametrize("case", ["empty_annot", "header_only_annot"])
def test_empty_annotation_stops_where_r997_selects_nothing(
    case: str, tmp_path: Path
) -> None:
    # Arrange
    run = oracle_run_dir(f"edge_{case}")

    # Act
    code, text, _ = run_port(case, tmp_path / "out")
    ordered = (run / "out_tables" / "orderedSNPs.txt").read_text().splitlines()
    selected = (run / "out_tables" / "selectedSNPs.txt").read_text().split()

    # Assert
    assert len(ordered) == 1
    assert selected == []
    assert code == 1
    assert "Traceback" not in text
    assert "NoDataError" not in text


def test_header_only_annotation_stops_with_a_message(tmp_path: Path) -> None:
    # Arrange: this used to end in a polars traceback (`empty CSV`).

    # Act
    code, text, _ = run_port("header_only_annot", tmp_path / "out")

    # Assert
    assert code == 1
    assert "contains no usable SNPs" in " ".join(text.split())
    assert "NoDataError" not in text


@pytest.mark.oracle
@pytest.mark.parametrize(
    ("case", "message"),
    [
        ("dup_report_same", "appears more than once"),
        ("dup_report_conflict", "appears more than once"),
        ("empty_ped", "holds no individual"),
    ],
)
def test_both_programs_stop(case: str, message: str, tmp_path: Path) -> None:
    # Arrange
    run = oracle_run_dir(f"edge_{case}")

    # Act
    code, text, _ = run_port(case, tmp_path / "out")

    # Assert
    assert r997_exit_status(run) != 0
    assert "LINKDATAGEN has aborted" in r997_log(run)
    assert code == 1
    assert message in " ".join(text.split())


def test_one_typed_member_runs_with_a_warning(tmp_path: Path) -> None:
    # Arrange

    # Act
    code, text, out = run_port("no_typed_parents", tmp_path / "out")

    # Assert
    assert code == 0
    assert "family F has 1 typed member" in text
    assert (out / "selectedSNPs.txt").read_text().split()


def test_final_report_that_repeats_a_snp_stops_naming_the_file(tmp_path: Path) -> None:
    # Arrange

    # Act
    code, text, _ = run_port("dup_report_same", tmp_path / "out")

    # Assert
    assert code == 1
    assert "C1.FinalReport.txt" in " ".join(text.split())
