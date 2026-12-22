"""MERLIN and PLINK writers on a small synthetic family."""

from dataclasses import replace
from decimal import Decimal
from pathlib import Path
from types import SimpleNamespace
from typing import cast

import numpy as np
import polars as pl
import pytest
from builders import markers_from

from pylinkdatagen.errors import InputError
from pylinkdatagen.model import AnnotationFormat, Genotypes, SampleMap
from pylinkdatagen.options import Program
from pylinkdatagen.run.output import write_run
from pylinkdatagen.run.pipeline import RunConfig, RunResult, RunSummary
from pylinkdatagen.writers import morgan
from pylinkdatagen.writers.common import (
    linkage_data,
    output_chromosomes,
    output_directory,
    wanted_chromosomes,
)
from pylinkdatagen.writers.merlin import (
    ANALYSIS_OPTIONS,
    GENOME_README,
    README,
    allele_frequencies,
    check_lines,
    chromosome_script,
    dat_halves,
    empty_chromosome_warning,
    genome_script,
    map_positions,
    r997_readme,
    script_stem,
    write_merlin,
)
from pylinkdatagen.writers.morgan import (
    MorganParameters,
    broken_line,
    call_pieces,
    check_morgan_names,
    frequency_pair,
    marker_limit_warning,
    morgan_parameters,
    rising_positions,
    write_morgan,
)
from pylinkdatagen.writers.plink import PlinkSamples, write_plink

PEDIGREE = pl.DataFrame(
    {
        "fid": ["F", "F", "F"],
        "iid": ["1", "2", "3"],
        "pid": ["0", "0", "1"],
        "mid": ["0", "0", "2"],
        "sex": ["1", "2", "1"],
        "affection": ["1", "1", "2"],
    }
)
# Row 1 (individual 2) is not genotyped.
SAMPLES = SampleMap(columns=(1, 0, 2))


def make_markers(fmt: AnnotationFormat = AnnotationFormat.AFFY, freq_allele="A"):
    columns = {
        "id": ["m1", "m2", "m3", "m4", "y1"],
        "rsid": ["rs1", "rs2", "rs3", "rs4", "rs5"],
        "chrom": ["1", "1", "2", "X", "Y"],
        "cm": [0.5, 0.5, 10.12345, 3.0, 0.0],
        "pos": [100, 200, 300, 400, 500],
        "CEU": [0.25, 0.0, 1.0, 0.5, 0.5],
    }
    return markers_from(columns, fmt, freq_allele)


GENOTYPES = Genotypes(
    marker_ids=pl.Series(["m1", "m2", "m3", "m4", "y1"]),
    sample_ids=(("F", "1"), ("F", "3")),
    calls=np.array([[0, 1], [2, -1], [1, 1], [0, 2], [0, 0]], dtype=np.int8),
)


def make_data(markers=None, rows=(0, 1, 2, 3), chromosomes=(1, 2, 23)):
    return linkage_data(
        markers or make_markers(),
        GENOTYPES,
        np.array(rows),
        PEDIGREE,
        SAMPLES,
        "CEU",
        chromosomes,
        "fam",
    )


@pytest.mark.parametrize(
    ("present", "regions", "include_x", "expected"),
    [
        ({1, 3, 23, 24}, None, True, (1, 3, 23)),
        ({1, 3, 23}, None, False, (1, 3)),
        ({1, 3, 23}, {"3": []}, True, (3,)),
        ({1, 3}, {"1": [], "X": []}, True, (1, 23)),
        ({1}, {"2": []}, True, ()),
    ],
)
def test_output_chromosomes(present, regions, include_x, expected):
    # Act
    chromosomes = output_chromosomes(present, regions, include_x)

    # Assert
    assert chromosomes == expected


def test_output_directory_follows_prefix():
    # Act
    named = output_directory("out", "merlin")
    bare = output_directory(None, "plink")

    # Assert
    assert (str(named), str(bare)) == ("out_merlin", "plink")


def test_map_positions_number_repeats():
    # Arrange
    cm = [1.0, 1.0, 1.0, 2.5, 2.5, 3.0]

    # Act
    positions = map_positions(cm)

    # Assert
    assert positions == [
        "1.0000",
        "1.00000001",
        "1.00000002",
        "2.5000",
        "2.50000001",
        "3.0000",
    ]


@pytest.mark.divergence(5)
def test_map_positions_first_marker_not_compared_with_last():
    # Bug 5: r997 compares a chromosome's first marker with its last.
    # Arrange
    single = [4.2]
    same_ends = [1.0, 2.0, 1.0]

    # Act
    fixed = map_positions(single), map_positions(same_ends)
    r997 = map_positions(single, r997=True), map_positions(same_ends, r997=True)

    # Assert
    assert fixed == (["4.2000"], ["1.0000", "2.0000", "1.0000"])
    assert r997 == (["4.20000001"], ["1.00000001", "2.0000", "1.0000"])


def test_allele_frequencies_agree_for_either_allele():
    # Arrange
    freq_a = np.array([0.0, 0.25, 1.0])

    # Act
    from_a = allele_frequencies(freq_a, "A")
    from_b = allele_frequencies(1 - freq_a, "B")

    # Assert
    np.testing.assert_allclose(from_a, from_b)
    np.testing.assert_allclose(from_a[0], [0.001, 0.251, 1.001])


def test_merlin_writes_r997_layout(tmp_path):
    # Arrange
    data = make_data()

    # Act
    write_merlin(tmp_path, data)

    # Assert
    names = sorted(str(p.relative_to(tmp_path)) for p in tmp_path.rglob("*.*"))
    per_chrom = [
        f"merlin_{c}_fam.{s}"
        for c in (1, 2, 23)
        for s in ["dat", "freq", "in", "map", "ped"]
    ]
    genome = [
        f"genome/merlin_{p}_fam.{s}"
        for p, s in [
            ("X", "dat"),
            ("autosome", "dat"),
            ("genome", "freq"),
            ("genome", "in"),
            ("genome", "map"),
            ("genome", "ped"),
        ]
    ]
    assert names == sorted([*per_chrom, *genome, "README.txt", "genome/README.txt"])


def test_merlin_pedigree_files(tmp_path):
    # Arrange
    data = make_data()

    # Act
    write_merlin(tmp_path, data)

    # Assert
    assert (tmp_path / "merlin_1_fam.ped").read_text() == (
        "F\t1\t0\t0\t1\t1/1\t2/2\t1\n"
        "F\t2\t0\t0\t2\t0/0\t0/0\t1\n"
        "F\t3\t1\t2\t1\t1/2\t0/0\t2\n"
    )
    assert (tmp_path / "genome" / "merlin_genome_fam.ped").read_text() == (
        "F\t1\t0\t0\t1\t1\t1/1\t2/2\t1/2\t1/1\t\n"
        "F\t2\t0\t0\t2\t1\t0/0\t0/0\t0/0\t0/0\t\n"
        "F\t3\t1\t2\t1\t2\t1/2\t0/0\t1/2\t2/2\t\n"
    )


def test_merlin_map_freq_and_dat(tmp_path):
    # Arrange
    data = make_data()

    # Act
    write_merlin(tmp_path, data)

    # Assert
    assert (tmp_path / "merlin_1_fam.map").read_text() == (
        "CHROMOSOME\tMARKER\tPOSITION\n1\tm1\t0.5000\n1\tm2\t0.50000001\n"
    )
    assert (tmp_path / "merlin_23_fam.dat").read_text() == "M m4\nA disease\n"
    assert (tmp_path / "genome" / "merlin_X_fam.dat").read_text() == (
        "A Disease\nS2 m1\nS2 m2\nS2 m3\nM m4\n"
    )
    assert (tmp_path / "genome" / "merlin_autosome_fam.dat").read_text() == (
        "A Disease\nM m1\nM m2\nM m3\nS2 m4\n"
    )


@pytest.mark.divergence(64)
def test_merlin_skips_the_files_of_a_chromosome_without_markers(
    tmp_path: Path,
) -> None:
    # Arrange: regions name X but no X marker is selected.
    data = make_data(rows=(0, 1))

    # Act
    write_merlin(tmp_path, data)

    # Assert
    assert not list(tmp_path.glob("merlin_23_*"))
    assert not list(tmp_path.glob("merlin_2_*"))
    assert (tmp_path / "merlin_1_fam.in").exists()
    assert (tmp_path / "genome" / "merlin_genome_fam.ped").exists()
    assert empty_chromosome_warning(data) == (
        "no marker was selected on chromosomes 2 and X, "
        "so their MERLIN files were not written"
    )


def test_merlin_r997_mode_still_writes_the_empty_chromosome(tmp_path: Path) -> None:
    # Arrange
    data = make_data(rows=(0, 1))

    # Act
    write_merlin(tmp_path, data, r997=True)

    # Assert
    assert (tmp_path / "merlin_23_fam.ped").read_text().splitlines()[0] == (
        "F\t1\t0\t0\t1\t1"
    )
    assert (tmp_path / "merlin_23_fam.map").read_text() == (
        "CHROMOSOME\tMARKER\tPOSITION\n"
    )
    assert (tmp_path / "merlin_23_fam.in").exists()


@pytest.mark.divergence(64)
def test_the_warning_uses_commas_for_three_empty_chromosomes() -> None:
    # Arrange: markers on chromosome 1 only.
    data = replace(make_data(rows=(0,)), wanted=(1, 2, 3, 23))

    # Act
    warning = empty_chromosome_warning(data)

    # Assert
    assert warning == (
        "no marker was selected on chromosomes 2, 3 and X, "
        "so their MERLIN files were not written"
    )


@pytest.mark.divergence(64)
def test_the_warning_for_one_chromosome_is_singular() -> None:
    # Arrange: chromosomes 1 and 23 hold markers, 2 does not.
    data = make_data(rows=(0, 3))

    # Act
    warning = empty_chromosome_warning(data)

    # Assert
    assert warning == (
        "no marker was selected on chromosome 2, so its MERLIN files were not written"
    )


@pytest.mark.divergence(64)
def test_there_is_no_warning_when_every_chromosome_has_a_marker() -> None:
    # Act
    warning = empty_chromosome_warning(make_data())

    # Assert
    assert warning is None


@pytest.mark.divergence(64)
def test_the_warning_names_an_autosome_that_the_regions_name_without_markers() -> None:
    # Arrange: chromosome 5 is named by the regions but is not an output slot.
    data = replace(make_data(), wanted=(1, 2, 5, 23))

    # Act
    warning = empty_chromosome_warning(data)

    # Assert
    assert warning == (
        "no marker was selected on chromosome 5, so its MERLIN files were not written"
    )


@pytest.mark.divergence(64)
def test_merlin_removes_the_files_an_earlier_run_left_for_a_skipped_chromosome(
    tmp_path: Path,
) -> None:
    # Arrange: a first run with markers on chromosome 23, then one without.
    write_merlin(tmp_path, make_data())
    assert (tmp_path / "merlin_23_fam.in").exists()

    # Act
    write_merlin(tmp_path, make_data(rows=(0, 1)))

    # Assert
    assert not list(tmp_path.glob("merlin_23_*"))
    assert (tmp_path / "merlin_1_fam.in").exists()


def test_wanted_chromosomes_follow_the_regions_or_the_present_ones() -> None:
    # Act
    named = wanted_chromosomes({1}, {"1": [], "5": [], "X": []})
    present = wanted_chromosomes({1, 3, 24}, None)

    # Assert
    assert named == (1, 5, 23)
    assert present == (1, 3)


@pytest.mark.divergence(64)
def test_merlin_removes_input_files_of_a_chromosome_with_no_slot_but_keeps_results(
    tmp_path: Path,
) -> None:
    # Arrange: run 1 writes X files, and MERLIN left a result there.
    write_merlin(tmp_path, make_data())
    result = tmp_path / "merlin_23_fam.out"
    result.write_text("results")

    # Act: run 2 has no X slot at all, as with no regions and no X marker.
    write_merlin(tmp_path, make_data(rows=(0, 1), chromosomes=(1, 2)))

    # Assert
    for ext in ("ped", "dat", "map", "freq", "in"):
        assert not (tmp_path / f"merlin_23_fam.{ext}").exists()
    assert result.read_text() == "results"


GUARD = ["ls param.tbl > /dev/null"]
CHECK_OPTIONS = "-f ../merlin_1_fam.freq -m ../merlin_1_fam.map"


@pytest.mark.divergence(61)
def test_merlin_chromosome_script_has_the_expected_lines() -> None:
    # Arrange
    options = "-f merlin_1_fam.freq -m merlin_1_fam.map"

    # Act
    lines = chromosome_script(1, "fam").splitlines()

    # Assert
    assert lines == [
        *GUARD,
        "rm -rf wipe_merlin_1_fam",
        "mkdir wipe_merlin_1_fam",
        (
            "(cd wipe_merlin_1_fam && merlin -d ../merlin_1_fam.dat "
            f"-p ../merlin_1_fam.ped {CHECK_OPTIONS} --prefix ../merlin_1_fam "
            "--error && pedwipe -d ../merlin_1_fam.dat -p ../merlin_1_fam.ped "
            "-e ../merlin_1_fam.err)"
        ),
        "mv wipe_merlin_1_fam/wiped.dat merlin_1_fam.dat",
        "mv wipe_merlin_1_fam/wiped.ped merlin_1_fam.ped",
        "rm -r wipe_merlin_1_fam",
        (
            "merlin -d merlin_1_fam.dat -p merlin_1_fam.ped "
            f"{options}{ANALYSIS_OPTIONS} --prefix merlin_1_fam> merlin_1_fam.out"
        ),
    ]


def test_merlin_x_script_uses_minx() -> None:
    # Act
    lines = chromosome_script(23, "fam").splitlines()

    # Assert
    assert lines[3].startswith("(cd wipe_merlin_23_fam && minx -d ../merlin_23_fam.dat")
    assert lines[-1].startswith("minx -d merlin_23_fam.dat")


@pytest.mark.divergence(61)
def test_merlin_scripts_never_move_param_tbl_or_share_wiped_files() -> None:
    # Act
    scripts = [
        chromosome_script(1, "fam"),
        chromosome_script(23, "fam"),
        genome_script("fam"),
    ]

    # Assert
    for script in scripts:
        assert "temp.tbl" not in script
        assert "mv wiped." not in script
        assert "$" not in script
        assert script.splitlines()[0] == GUARD[0]
        assert script.count("param.tbl") == script.count("--model param.tbl") + 1


@pytest.mark.divergence(61)
def test_merlin_genome_script_has_the_expected_lines() -> None:
    # Arrange
    shared = "-f ../merlin_genome_fam.freq -m ../merlin_genome_fam.map"
    wiped_shared = "-f merlin_genome_fam.freq -m merlin_genome_fam.map"
    folder = "wipe_merlin_genome_fam"

    # Act
    lines = genome_script("fam").splitlines()

    # Assert
    assert lines == [
        *GUARD,
        f"rm -rf {folder}",
        f"mkdir {folder}",
        (
            f"(cd {folder} && merlin -d ../merlin_autosome_fam.dat "
            f"-p ../merlin_genome_fam.ped {shared} "
            "--prefix ../merlin_autosome_fam --error "
            "&& pedwipe -d ../merlin_autosome_fam.dat -p ../merlin_genome_fam.ped "
            "-e ../merlin_autosome_fam.err)"
        ),
        f"mv {folder}/wiped.dat merlin_autosome_wiped_fam.dat",
        f"mv {folder}/wiped.ped merlin_autosome_wiped_fam.ped",
        (
            f"(cd {folder} && minx -d ../merlin_X_fam.dat "
            f"-p ../merlin_genome_fam.ped {shared} "
            "--prefix ../merlin_X_fam --error "
            "&& pedwipe -d ../merlin_X_fam.dat -p ../merlin_genome_fam.ped "
            "-e ../merlin_X_fam.err)"
        ),
        f"mv {folder}/wiped.dat merlin_X_wiped_fam.dat",
        f"mv {folder}/wiped.ped merlin_X_wiped_fam.ped",
        f"rm -r {folder}",
        (
            "merlin -d merlin_autosome_wiped_fam.dat -p merlin_autosome_wiped_fam.ped "
            f"{wiped_shared}{ANALYSIS_OPTIONS} --prefix merlin_autosome_fam "
            "> merlin_autosome_fam.out"
        ),
        (
            "minx -d merlin_X_wiped_fam.dat -p merlin_X_wiped_fam.ped "
            f"{wiped_shared}{ANALYSIS_OPTIONS} --prefix merlin_X_fam > merlin_X_fam.out"
        ),
    ]


def test_merlin_scripts_have_distinct_folders_per_chromosome_and_stem() -> None:
    # Act
    folders = {
        line.split()[1]
        for script in (
            chromosome_script(1, "a"),
            chromosome_script(2, "a"),
            chromosome_script(1, "b"),
            genome_script("a"),
        )
        for line in script.splitlines()
        if line.startswith("mkdir ")
    }

    # Assert
    assert len(folders) == 4


@pytest.mark.divergence(48)
def test_merlin_names_legacy_illumina_markers_by_rs_name(tmp_path):
    # r997 names them by the Probe_set_ID (here rs3); the port by the rs name (m3).
    # Arrange
    data = make_data(make_markers(AnnotationFormat.ILLUMINA_LEGACY))

    # Act
    write_merlin(tmp_path, data)

    # Assert
    assert (tmp_path / "merlin_2_fam.dat").read_text() == "M m3\nA disease\n"


def test_plink_map_and_ped(tmp_path):
    # Arrange
    data = make_data()

    # Act
    write_plink(tmp_path, data)

    # Assert
    assert (tmp_path / "plink.map").read_text() == (
        "1 rs1 0.50 100 \n1 rs2 0.50 200 \n2 rs3 10.12 300 \n23 rs4 3.00 400 \n"
    )
    assert (tmp_path / "plink.ped").read_text() == (
        "F 1 0 0 1 1 1 1 2 2 1 2 1 1 \nF 3 1 2 1 2 1 2 0 0 1 2 2 2 \n"
    )


@pytest.mark.parametrize(
    ("samples", "expected"),
    [
        (
            PlinkSamples.ALL,
            "F 1 0 0 1 1 1 1 \nF 2 0 0 2 1 0 0 \nF 3 1 2 1 2 1 2 \n",
        ),
        (PlinkSamples.FOUNDERS, "F 1 0 0 1 1 1 1 \nF 3 0 0 1 2 1 2 \n"),
    ],
)
def test_plink_sample_options(tmp_path, samples, expected):
    # Arrange
    data = make_data(rows=(0,), chromosomes=(1,))

    # Act
    write_plink(tmp_path, data, samples)

    # Assert
    assert (tmp_path / "plink.ped").read_text() == expected


@pytest.mark.parametrize(
    ("freq_allele", "expected"),
    [
        ("A", "M m1\nF 0.251 0.751\nM m2\nF 0.001 1.001\n"),
        ("B", "M m1\nF 0.751 0.251\nM m2\nF 1.001 0.001\n"),
    ],
)
def test_freq_files_follow_the_frequency_allele(tmp_path, freq_allele, expected):
    # Arrange
    markers = make_markers(freq_allele=freq_allele)

    # Act
    write_merlin(tmp_path, make_data(markers))

    # Assert
    assert (tmp_path / "merlin_1_fam.freq").read_text() == expected


@pytest.mark.divergence(48)
def test_plink_map_names_legacy_illumina_markers_by_rs_name(tmp_path: Path) -> None:
    # Arrange: make_markers gives id m1.. and rsid rs1..; r997 would print the latter.
    data = make_data(make_markers(AnnotationFormat.ILLUMINA_LEGACY))

    # Act
    write_plink(tmp_path, data)

    # Assert
    assert (tmp_path / "plink.map").read_text().startswith("1 m1 ")


def test_check_lines_undo_the_folder_change_to_give_r997_commands() -> None:
    # Act
    lines = check_lines(chromosome_script(1, "fam"))

    # Assert
    assert lines == [
        (
            "merlin -d merlin_1_fam.dat -p merlin_1_fam.ped -f merlin_1_fam.freq "
            "-m merlin_1_fam.map --prefix merlin_1_fam --error"
        ),
        "pedwipe -d merlin_1_fam.dat -p merlin_1_fam.ped -e merlin_1_fam.err",
    ]


def test_check_lines_ignore_a_stem_that_holds_a_command_name() -> None:
    # Act
    lines = check_lines(chromosome_script(1, "pedwipe_test"))

    # Assert
    assert len(lines) == 2
    assert lines[0].startswith("merlin -d merlin_1_pedwipe_test.dat")
    assert lines[1].startswith("pedwipe -d merlin_1_pedwipe_test.dat")


@pytest.mark.divergence(63)
@pytest.mark.parametrize(
    ("marked", "kept", "left_out"),
    [((1, 2), "autosome", "X"), ((23,), "X", "autosome")],
    ids=["autosomes_only", "x_only"],
)
def test_genome_script_leaves_out_the_half_without_markers(
    marked: tuple[int, ...], kept: str, left_out: str
) -> None:
    # Act
    script = genome_script("fam", marked)

    # Assert
    assert f"merlin_{kept}_fam" in script
    assert f"merlin_{left_out}_" not in script
    assert script.count("--model param.tbl") == 1
    assert script.count("--error") == 1


def test_genome_script_keeps_both_halves_when_both_have_markers() -> None:
    # Act
    script = genome_script("fam", (1, 23))

    # Assert
    assert script == genome_script("fam")


@pytest.mark.divergence(63)
def test_genome_script_keeps_both_halves_when_no_chromosome_has_a_marker() -> None:
    # Act
    script = genome_script("fam", ())

    # Assert
    assert script == genome_script("fam")
    assert script.count("--error") == 2


def test_dat_halves_read_the_marker_lines_of_the_genome_data_files(
    tmp_path: Path,
) -> None:
    # Arrange
    (tmp_path / "merlin_autosome_fam.dat").write_text("S2 a\nA Disease\n")
    (tmp_path / "merlin_X_fam.dat").write_text("M x\nA Disease\n")
    (tmp_path / "merlin_autosome_wiped_fam.dat").write_text("M a\nA Disease\n")

    # Act
    halves = dat_halves(tmp_path, "fam")

    # Assert
    assert halves == ("X",)


def test_the_readmes_say_how_to_run_the_scripts_and_where_the_programs_must_be() -> (
    None
):
    # Arrange
    readmes = [README, GENOME_README]

    # Act
    texts = [readme.replace("\n", " ") for readme in readmes]

    # Assert
    for text in texts:
        assert "bash -e merlin_" in text
        assert "full name" in text
        assert "command not found" in text
    assert r997_readme(GENOME_README).count("bash") == 0


def test_r997_readme_puts_back_r997_sentences() -> None:
    # Act
    chromosome = r997_readme(README)
    genome = r997_readme(GENOME_README)

    # Assert
    assert "PATH" not in chromosome
    assert "PATH" not in genome
    assert 'typing "bash merlin_*.in"' in chromosome


def test_dat_halves_use_the_exact_stem_even_when_it_holds_wiped(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "merlin_autosome_fam_wiped_v2.dat").write_text("M a\nA Disease\n")
    (tmp_path / "merlin_X_fam_wiped_v2.dat").write_text("S2 x\nA Disease\n")
    (tmp_path / "merlin_X_other.dat").write_text("M x\nA Disease\n")

    # Act
    halves = dat_halves(tmp_path, "fam_wiped_v2")

    # Assert
    assert halves == ("autosome",)


def test_script_stem_reads_the_stem_from_a_script_name() -> None:
    # Act
    stems = [
        script_stem("merlin_genome_fam_wiped_v2.in"),
        script_stem("merlin/merlin_1_my-fam.v2.in"),
    ]

    # Assert
    assert stems == ["fam_wiped_v2", "my-fam.v2"]


@pytest.mark.divergence(64)
def test_merlin_keeps_the_files_of_a_chromosome_the_run_was_not_asked_for(
    tmp_path: Path,
) -> None:
    # Arrange: run 1 writes X files; run 2 is asked for chromosome 5 only.
    write_merlin(tmp_path, make_data())
    data = replace(make_data(rows=(0, 1), chromosomes=(1, 2)), asked=(5,))

    # Act
    write_merlin(tmp_path, data)

    # Assert
    assert (tmp_path / "merlin_23_fam.in").exists()
    assert (tmp_path / "merlin_23_fam.ped").exists()


@pytest.mark.divergence(6)
def test_morgan_files_print_four_decimal_frequencies(tmp_path: Path) -> None:
    # r997 prints 0.25 0.75 and, for a frequency of 0, 0.01 0.99.
    # Arrange
    data = make_data(rows=(0, 1), chromosomes=(1,))

    # Act
    write_morgan(tmp_path, data)

    # Assert
    assert (tmp_path / "morgan_1_fam.mar").read_text() == (
        "map marker positions 0.50 0.50000001 \n\n"
        "set markers 1 freq 0.2500 0.7500\n"
        "set markers 2 freq 0.0001 0.9999\n\n\n"
        "set markers 2 data \n"
        "1 1 1\t2 2\t\n"
        "3 1 2\t0 0\t\n"
    )


def test_morgan_r997_mode_prints_two_decimal_frequencies(tmp_path: Path) -> None:
    # Arrange
    data = make_data(rows=(0, 1), chromosomes=(1,))

    # Act
    write_morgan(tmp_path, data, r997=True)

    # Assert
    freqs = [
        line
        for line in (tmp_path / "morgan_1_fam.mar").read_text().splitlines()
        if "freq" in line
    ]
    assert freqs == ["set markers 1 freq 0.25 0.75", "set markers 2 freq 0.01 0.99"]


def test_morgan_pedigree_and_run_files(tmp_path: Path) -> None:
    # Arrange
    data = make_data(chromosomes=(1, 2))

    # Act
    write_morgan(tmp_path, data)

    # Assert
    assert (tmp_path / "morgan_2_fam.ped").read_text() == (
        "****************\n1 0 0 1 1 \n2 0 0 2 1 \n3 1 2 1 2 \n"
    )
    assert (tmp_path / "runmorgan.sh").read_text() == (
        "lm_markers morgan_1_fam.par\nlm_markers morgan_2_fam.par\n"
    )
    assert (tmp_path / "input.seeds").read_text().count("set sampler seeds") == 3


def test_morgan_parameter_file_has_r997_settings_by_default(tmp_path: Path) -> None:
    # Arrange
    data = make_data(chromosomes=(1,))

    # Act
    write_morgan(tmp_path, data)

    # Assert
    text = (tmp_path / "morgan_1_fam.par").read_text()
    assert "input pedigree size 3\n" in text
    assert "set incomplete penetrances 0.05 0.9 0.9\n" in text
    assert "set trait 1 freqs 0.9999  0.0001\n" in text
    assert text.endswith(
        "set L-sampler probability 0.2\n"
        "set MC iterations 30000\nset burn-in iterations 1000\n"
    )


@pytest.mark.divergence(73)
def test_morgan_parameter_file_names_an_output_pedigree_file(tmp_path: Path) -> None:
    # r997 names no output pedigree file, so MORGAN stops on a child before a parent.
    # Arrange
    data = make_data(chromosomes=(1,))

    # Act
    write_morgan(tmp_path / "port", data)
    write_morgan(tmp_path / "r997", data, r997=True)

    # Assert
    port = (tmp_path / "port" / "morgan_1_fam.par").read_text().splitlines()
    r997 = (tmp_path / "r997" / "morgan_1_fam.par").read_text().splitlines()
    assert port[:2] == [
        "input pedigree file 'morgan_1_fam.ped'",
        "output overwrite pedigree file 'morgan_1_fam.oped'",
    ]
    assert r997 == [port[0], *port[2:]]


def test_morgan_parameters_come_from_options(tmp_path: Path) -> None:
    # Arrange
    data = make_data(chromosomes=(1,))
    parameters = morgan_parameters("0.01,0.8,0.8", "0.99,0.01", 500, 50)

    # Act
    write_morgan(tmp_path, data, parameters)

    # Assert
    text = (tmp_path / "morgan_1_fam.par").read_text()
    assert "set incomplete penetrances 0.01 0.8 0.8\n" in text
    assert "set trait 1 freqs 0.99 0.01\n" in text
    assert "set MC iterations 500\nset burn-in iterations 50\n" in text
    assert morgan_parameters() == MorganParameters()


@pytest.mark.parametrize(
    ("penetrances", "freqs"), [("0.1,0.9", None), ("0.1,0.9,2", None), (None, "x,0.1")]
)
def test_morgan_parameters_reject_bad_lists(penetrances, freqs) -> None:
    # Act and assert
    with pytest.raises(InputError, match="needs"):
        morgan_parameters(penetrances, freqs)


def test_morgan_frequency_pair_sums_to_one() -> None:
    # Arrange
    values = [0.00025, 0.00065, 0.3333]

    # Act
    pairs = [frequency_pair(v, r997=False) for v in values]

    # Assert
    assert all(Decimal(a) + Decimal(b) == Decimal(1) for a, b in pairs)


@pytest.mark.divergence(71)
def test_morgan_stops_when_an_individual_is_in_two_families(tmp_path: Path) -> None:
    # Arrange
    pedigree = PEDIGREE.with_columns(
        pl.Series("fid", ["F", "F", "G"]), pl.Series("iid", ["1", "2", "1"])
    )
    data = replace(make_data(), pedigree=pedigree)

    # Act and assert
    with pytest.raises(InputError, match="individual 1 is in families F and G"):
        write_morgan(tmp_path / "morgan", data)
    assert not (tmp_path / "morgan").exists()


@pytest.mark.divergence(71)
def test_write_run_checks_the_morgan_names_before_it_writes(tmp_path: Path) -> None:
    # Arrange: only the fields that write_run reads before its first write.
    pedigree = PEDIGREE.with_columns(
        pl.Series("fid", ["F", "F", "G"]), pl.Series("iid", ["1", "2", "1"])
    )
    result = cast(
        RunResult, SimpleNamespace(linkage=replace(make_data(), pedigree=pedigree))
    )
    config = cast(RunConfig, SimpleNamespace(ped=Path("fam.ped")))
    summary = cast(RunSummary, SimpleNamespace())
    programs = [Program.MERLIN, Program.PLINK, Program.MORGAN]

    # Act and assert
    with pytest.raises(InputError, match="individual 1 is in families F and G"):
        write_run(tmp_path / "out", result, config, summary, programs)
    assert not (tmp_path / "out").exists()


@pytest.mark.divergence(64)
def test_morgan_skips_a_chromosome_without_markers_and_removes_old_files(
    tmp_path: Path,
) -> None:
    # Arrange: regions name X, no X marker is selected, and old X files exist.
    data = replace(make_data(rows=(0, 1)), asked=(1, 23))
    (tmp_path / "morgan_23_fam.par").write_text("old")
    (tmp_path / "morgan_23_fam.oped").write_text("old")

    # Act
    write_morgan(tmp_path, data)

    # Assert
    assert not list(tmp_path.glob("morgan_23_*"))
    assert (tmp_path / "runmorgan.sh").read_text() == "lm_markers morgan_1_fam.par\n"


@pytest.mark.divergence(72)
def test_morgan_breaks_long_lines_between_values(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # r997 writes the positions on one line and each person's calls on one line.
    # Arrange
    data = make_data(rows=(0, 1), chromosomes=(1,))
    monkeypatch.setattr(morgan, "LINE_WIDTH", 26)

    # Act
    write_morgan(tmp_path, data)

    # Assert
    lines = (tmp_path / "morgan_1_fam.mar").read_text().splitlines()
    assert lines[:2] == ["map marker positions 0.50 ", "0.50000001 "]
    assert lines[-2:] == ["1 1 1\t2 2\t", "3 1 2\t0 0\t"]


def test_morgan_breaks_the_calls_of_one_person_between_markers() -> None:
    # Act
    lines = broken_line(["NA12878 ", *call_pieces("1 1\t1 2\t0 0\t")], width=12)

    # Assert
    assert lines == ["NA12878 1 1\t", "1 2\t0 0\t"]


def test_morgan_r997_mode_keeps_one_line(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    data = make_data(rows=(0, 1), chromosomes=(1,))
    monkeypatch.setattr(morgan, "LINE_WIDTH", 26)

    # Act
    write_morgan(tmp_path, data, r997=True)

    # Assert
    lines = (tmp_path / "morgan_1_fam.mar").read_text().splitlines()
    assert lines[0] == "map marker positions 0.50 0.50 "


def test_morgan_warns_above_its_marker_limit(monkeypatch: pytest.MonkeyPatch) -> None:
    # Arrange: chromosome 1 has two selected markers.
    data = make_data(rows=(0, 1), chromosomes=(1,))

    # Act
    quiet = marker_limit_warning(data)
    monkeypatch.setattr(morgan, "MARKER_LIMIT", 1)
    warning = marker_limit_warning(data)

    # Assert
    assert quiet is None
    assert warning is not None
    assert "at most 1 markers" in warning
    assert "selected on 1 (2)" in warning


def test_morgan_positions_rise_in_port_mode() -> None:
    # Act
    rising = rising_positions([0.5, 0.5, 0.504, 0.5041])

    # Assert
    assert rising == ["0.50", "0.50000001", "0.5040", "0.5041"]


@pytest.mark.divergence(71)
@pytest.mark.parametrize("character", ["'", '"', "#", ","])
def test_morgan_stops_on_a_character_it_cannot_read_in_a_name(character: str) -> None:
    # Arrange
    pedigree = PEDIGREE.with_columns(pl.Series("iid", ["1", f"2{character}", "3"]))

    # Act and assert
    with pytest.raises(InputError, match=r"individual 2.* has the character"):
        check_morgan_names(pedigree)


@pytest.mark.divergence(71)
def test_morgan_stops_on_names_that_share_their_first_15_characters() -> None:
    # Arrange
    pedigree = PEDIGREE.with_columns(
        pl.Series("iid", ["abcdefghijklmnoX", "abcdefghijklmnoY", "3"])
    )

    # Act and assert
    with pytest.raises(InputError, match="abcdefghijklmnoX and abcdefghijklmnoY"):
        check_morgan_names(pedigree)


def test_morgan_accepts_a_long_name_that_stays_unique_after_truncation() -> None:
    # Arrange
    pedigree = PEDIGREE.with_columns(
        pl.Series("iid", ["abcdefghijklmnopqrst", "bcdefghijklmnopqrstu", "3"])
    )

    # Act
    check_morgan_names(pedigree)

    # Assert: no error
