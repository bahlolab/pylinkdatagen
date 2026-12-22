"""The r997 side of register entries, from the `div_*` scenarios (issue #25).

Each scenario in `tests/oracle/scenarios.toml` that starts with `div_<n>_` is the
smallest run through r997-tiebreak that shows what entry <n> of
`docs/divergences.md` says r997 does. The inputs are the synthetic `div<n>_*` folders
made by `tests/oracle/edge/generate.py`. Each test here reads the cached r997 output and
states what in it shows the behaviour, so that a change in r997 or in an input is
noticed. The checksums of all the files are pinned in `golden.json` and compared by
`tests/test_oracle.py`. The tests skip when no cached oracle run exists.
"""

import json
from pathlib import Path

import pytest
from oracle_support import oracle_run_dir

pytestmark = pytest.mark.oracle
REPRODUCTIONS = (
    "div_01_mindist0",
    "div_05_one_selected_marker",
    "div_13_pedigree_path",
    "div_15_fastphase_regions",
    "div_16_sex_check_stop",
    "div_16_sex_check_control",
    "div_18_calldir_no_slash",
    "div_19_header_with_digit",
    "div_31_frequency_out_of_range",
    "div_32_unparsable_snp_type",
    "div_32_snp_type_control",
    "div_33_crlf_sample_list",
    "div_34_two_pedigree_errors",
    "div_37_unknown_sex_child",
    "div_37_male_child_control",
    "div_38_unknown_sex_het_child",
    "div_38_female_het_child_control",
    "div_62_stem_with_space",
    "div_65_blank_pedigree_line",
)
"""The `div_*` scenarios of `scenarios.toml`; each is pinned in `golden.json`."""
GOLDEN = json.loads((Path(__file__).parent / "oracle" / "golden.json").read_text())


@pytest.mark.parametrize("name", REPRODUCTIONS)
def test_reproduction_is_pinned_with_its_exit_status(name: str) -> None:
    # Arrange
    pinned = GOLDEN["scenarios"][name]["files"]

    # Act
    names = set(pinned)

    # Assert
    assert "ldg_exit.txt" in names
    assert not any(n.startswith("step") for n in names)


def log(run: Path) -> str:
    return (run / "step1.log").read_bytes().decode(errors="replace")


def exit_status(run: Path) -> int:
    return int((run / "ldg_exit.txt").read_text())


def table(run: Path, name: str) -> list[list[str]]:
    lines = (run / "out_tables" / name).read_text().splitlines()
    return [line.split("\t") for line in lines]


def plink_calls(run: Path, snp: str) -> dict[str, str]:
    """Each person's two PLINK alleles at one SNP, as written by r997."""
    names = [
        line.split()[1]
        for line in (run / "out_plink" / "plink.map").read_text().splitlines()
    ]
    column = 6 + 2 * names.index(snp)
    rows = [
        line.split()
        for line in (run / "out_plink" / "plink.ped").read_text().splitlines()
    ]
    return {row[1]: f"{row[column]} {row[column + 1]}" for row in rows}


def test_min_dist_zero_selects_no_snps_and_the_run_stops() -> None:
    # Arrange
    run = oracle_run_dir("div_01_mindist0")

    # Act
    text = log(run)

    # Assert (entry 1)
    assert (
        "Number of SNPs selected: 0, from a total number of original snps: 49" in text
    )
    assert "Illegal division by zero" in text
    assert exit_status(run) == 25
    assert (run / "out_plink" / "plink.map").exists() is False


def test_one_selected_marker_gets_a_numbered_position() -> None:
    # Arrange
    run = oracle_run_dir("div_05_one_selected_marker")

    # Act
    one = (run / "out_merlin" / "merlin_2_fam.map").read_text().splitlines()
    two = (run / "out_merlin" / "merlin_3_fam.map").read_text().splitlines()

    # Assert (entry 5): the lone marker is both first and last, so r997 numbers it.
    assert one[1:] == ["2\trs32\t1.14000001"]
    assert [line.split("\t")[2] for line in two[1:]] == ["0.2100", "1.2800"]


def test_pedigree_path_goes_into_the_output_file_names() -> None:
    # Arrange
    run = oracle_run_dir("div_13_pedigree_path")

    # Act
    text = log(run)

    # Assert (entry 13)
    assert "Cannot open file out_merlin/merlin_1_/oracle/edge/base/fam.ped" in text
    assert exit_status(run) == 2


def test_call_dir_without_a_slash_is_joined_as_a_string() -> None:
    # Arrange
    run = oracle_run_dir("div_18_calldir_no_slash")

    # Act
    text = log(run)

    # Assert (entry 18)
    assert "Can't open filename /oracle/edge/baseP1.FinalReport.txt" in text
    assert exit_status(run) == 2


def test_header_with_a_digit_is_read_as_a_pedigree_row() -> None:
    # Arrange
    run = oracle_run_dir("div_19_header_with_digit")

    # Act
    text = log(run)

    # Assert (entry 19): "Affected2" holds a digit, so the line is a data row.
    assert "Invalid value identified: Sex" in text
    assert exit_status(run) == 25


def test_sample_list_keeps_the_carriage_return() -> None:
    # Arrange
    run = oracle_run_dir("div_33_crlf_sample_list")

    # Act
    text = log(run)

    # Assert (entry 33)
    assert (
        "Can't open filename /oracle/edge/div33_crlf_sample_list/P1.FinalReport.txt\r."
        in text
    )
    assert exit_status(run) == 2


def test_pedigree_errors_are_reported_by_individual() -> None:
    # Arrange: row 3 lacks a mother, and row 4 repeats row 1.
    run = oracle_run_dir("div_34_two_pedigree_errors")

    # Act
    text = log(run)

    # Assert (entry 34): the duplicate of row 1 is found before row 3 is looked at.
    assert (
        "Duplicate individuals have been found in your pedfile: FID = F and IID = P1"
        in text
    )
    assert "both or neither" not in text


@pytest.mark.parametrize(
    ("scenario", "p1", "p2", "c1"),
    [
        ("div_32_snp_type_control", "1 2", "0 0", "0 0"),
        ("div_32_unparsable_snp_type", "0 0", "2 2", "1 2"),
    ],
)
def test_unparsable_snp_type_reuses_the_previous_alleles(
    scenario: str, p1: str, p2: str, c1: str
) -> None:
    # Arrange: rs5 is A/G. P1 has A/C at rs6, P2 G/G and C1 A/G.
    run = oracle_run_dir(scenario)

    # Act
    calls = plink_calls(run, "rs6")

    # Assert (entry 32): with A/C read from the file only P1 fits. With "N/A" the
    # alleles of rs5 (A/G) are used, so P2 and C1 are coded and P1 is missing.
    assert calls == {"P1": p1, "P2": p2, "C1": c1}


def test_frequency_above_one_is_accepted_in_a_legacy_annotation() -> None:
    # Arrange
    run = oracle_run_dir("div_31_frequency_out_of_range")

    # Act
    row = next(r for r in table(run, "orderedSNPs.txt") if r[1] == "rs5")

    # Assert (entry 31): the frequency 1.50 is kept, and so is the negative
    # heterozygosity computed from it.
    assert row[5:7] == ["1.50", "-1.5"]
    assert exit_status(run) == 0


def test_fastphase_files_cover_chromosomes_outside_regions() -> None:
    # Arrange
    run = oracle_run_dir("div_15_fastphase_regions")

    # Act
    merlin = {p.name for p in (run / "out_merlin").glob("merlin_*_fam.ped")}
    fastphase = {p.name for p in (run / "out_fastPHASE").glob("fastPHASE_*.inp")}

    # Assert (entry 15): `-regions 1` leaves one MERLIN chromosome, but 22 fastPHASE files.
    assert merlin == {"merlin_1_fam.ped"}
    assert len(fastphase) == 22
    assert "fastPHASE_2.inp" in fastphase


def test_one_male_with_many_x_hets_stops_the_run() -> None:
    # Arrange: M1 is heterozygous at every X SNP, five other males are not.
    stop = oracle_run_dir("div_16_sex_check_stop")
    control = oracle_run_dir("div_16_sex_check_control")

    # Act
    text = log(stop)

    # Assert (entry 16)
    assert "Individual F1.M1 seems unlikely to have the right sex" in text
    assert exit_status(stop) == 25
    assert exit_status(control) == 0


def test_unknown_sex_child_is_checked_as_a_female_on_x() -> None:
    # Arrange: the child has the mother's allele at every X SNP, so it is consistent
    # as a male (control) but not as a female. Its sex is 0 in the scenario.
    run = oracle_run_dir("div_37_unknown_sex_child")
    control = oracle_run_dir("div_37_male_child_control")

    # Act
    errors = dict(r[:2] for r in table(run, "MendelErrorsPerChromosome.txt")[1:])
    control_errors = dict(
        r[:2] for r in table(control, "MendelErrorsPerChromosome.txt")[1:]
    )
    selected = dict(r[:2] for r in table(run, "SNP_SelectedCountPerChromosome.txt")[1:])

    # Assert (entry 37)
    assert errors["23"] == "40"
    assert control_errors["23"] == "0"
    assert selected["23"] == "0"


def test_unknown_sex_het_calls_raise_the_sample_error_count_only() -> None:
    # Arrange: the child is heterozygous at 40 X SNPs, which no marker counts as an error.
    run = oracle_run_dir("div_38_unknown_sex_het_child")
    control = oracle_run_dir("div_38_female_het_child_control")

    # Act
    counts = {r[1]: r[2] for r in table(run, "MendelErrorsPerSample.txt")[1:]}
    control_counts = {
        r[1]: r[2] for r in table(control, "MendelErrorsPerSample.txt")[1:]
    }
    chromosomes = {r[0]: r[1] for r in table(run, "MendelErrorsPerChromosome.txt")[1:]}

    # Assert (entry 38)
    assert counts["C1"] == "41"
    assert control_counts["C1"] == "1"
    assert chromosomes["23"] == "0"


def test_pedigree_stem_with_a_space_goes_into_file_names_and_scripts() -> None:
    # Arrange
    run = oracle_run_dir("div_62_stem_with_space")

    # Act
    script = (run / "out_merlin" / "merlin_1_fam 1.in").read_text()

    # Assert (entry 62)
    assert exit_status(run) == 0
    assert "merlin -d merlin_1_fam 1.dat -p merlin_1_fam 1.ped" in script


def test_blank_pedigree_line_stops_the_run() -> None:
    # Arrange
    run = oracle_run_dir("div_65_blank_pedigree_line")

    # Act
    text = log(run)

    # Assert (entry 65)
    assert "A line has 0 entries instead of 6." in text
    assert exit_status(run) == 25
