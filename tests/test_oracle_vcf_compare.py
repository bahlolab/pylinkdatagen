"""The `.in` scripts and READMEs are known divergence 61 in `oracle_vcf.py compare`."""

from pathlib import Path

import pytest
from oracle_vcf import compare_missing_file, compare_readme, compare_script

from pylinkdatagen.writers.merlin import (
    PASTE_NOTE,
    R997_PASTE_NOTE,
    R997_RUN_ADVICE,
    RUN_ADVICE,
)

R997_SCRIPT = (
    "mv param.tbl temp.tbl\n"
    "merlin -d m.dat -p m.ped -f m.freq -m m.map --prefix m --error\n"
    "pedwipe -d m.dat -p m.ped -e m.err\n"
    "mv wiped.dat m.dat\n"
    "mv wiped.ped m.ped\n"
    "mv temp.tbl param.tbl\n"
    "merlin -d m.dat -p m.ped -f m.freq -m m.map --model param.tbl --prefix m> m.out\n"
    "rm wiped.freq\n"
)


def write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


@pytest.mark.divergence(61)
def test_compare_script_accepts_the_port_script_as_a_known_divergence(
    tmp_path: Path,
) -> None:
    # Arrange
    perl = write(tmp_path / "perl.in", R997_SCRIPT)
    port = write(tmp_path / "port.in", port_text())

    # Act
    report = compare_script(perl, port, "m.in")

    # Assert
    assert report.startswith("known divergence: m.in (divergence 61")


def port_text() -> str:
    """The port's script for a chromosome whose files are named `m`."""
    return (
        "ls param.tbl > /dev/null\n"
        "rm -rf wipe_m\n"
        "mkdir wipe_m\n"
        "(cd wipe_m && merlin -d ../m.dat -p ../m.ped -f ../m.freq -m ../m.map "
        "--prefix ../m --error && pedwipe -d ../m.dat -p ../m.ped -e ../m.err)\n"
        "mv wipe_m/wiped.dat m.dat\n"
        "mv wipe_m/wiped.ped m.ped\n"
        "rm -r wipe_m\n"
        "merlin -d m.dat -p m.ped -f m.freq -m m.map --model param.tbl --prefix m> m.out\n"
    )


def test_compare_script_fails_when_the_analysis_line_differs(tmp_path: Path) -> None:
    # Arrange
    perl = write(tmp_path / "perl.in", R997_SCRIPT)
    port = write(
        tmp_path / "port.in", port_text().replace("--prefix m>", "--pdf --prefix m>")
    )

    # Act
    report = compare_script(perl, port, "m.in")

    # Assert
    assert report == "DIFF: m.in (analysis lines differ)"


def test_compare_script_fails_when_the_error_check_differs(tmp_path: Path) -> None:
    # Arrange
    perl = write(tmp_path / "perl.in", R997_SCRIPT)
    port = write(
        tmp_path / "port.in",
        port_text().replace("--prefix ../m --error", "--prefix ../m"),
    )

    # Act
    report = compare_script(perl, port, "m.in")

    # Assert
    assert report == "DIFF: m.in (error check lines differ)"


def test_compare_script_reports_identical_scripts_as_the_same(tmp_path: Path) -> None:
    # Arrange
    perl = write(tmp_path / "perl.in", R997_SCRIPT)
    port = write(tmp_path / "port.in", R997_SCRIPT)

    # Act
    report = compare_script(perl, port, "m.in")

    # Assert
    assert report == "same: m.in"


@pytest.mark.divergence(61)
def test_compare_readme_accepts_only_the_new_advice(tmp_path: Path) -> None:
    # Arrange
    old = f"top {R997_RUN_ADVICE}here\n{R997_PASTE_NOTE}bottom\n"
    new = f"top {RUN_ADVICE}here\n{PASTE_NOTE}bottom\n"
    perl = write(tmp_path / "perl.txt", old)
    port = write(tmp_path / "port.txt", new)
    other = write(tmp_path / "other.txt", new.replace("bottom", "changed"))

    # Act
    accepted = compare_readme(perl, port, "README.txt")
    rejected = compare_readme(perl, other, "README.txt")

    # Assert
    assert accepted is not None and "divergence 61" in accepted
    assert rejected is None


def test_compare_readme_reports_an_equal_readme_as_the_same(tmp_path: Path) -> None:
    # Arrange
    perl = write(tmp_path / "perl.txt", "same text\n")
    port = write(tmp_path / "port.txt", "same text\n")

    # Act
    report = compare_readme(perl, port, "genome/README.txt")

    # Assert
    assert report == "same: genome/README.txt"


def test_compare_script_fails_when_a_mv_line_differs(tmp_path: Path) -> None:
    # Arrange
    perl = write(tmp_path / "perl.in", R997_SCRIPT)
    port = write(
        tmp_path / "port.in", port_text().replace("wiped.ped m.ped", "wiped.ped x")
    )

    # Act
    report = compare_script(perl, port, "m.in")

    # Assert
    assert report == "DIFF: m.in (mv lines differ)"


@pytest.mark.divergence(63)
def test_compare_script_accepts_a_genome_script_without_the_x_half(
    tmp_path: Path,
) -> None:
    # Arrange
    perl = write(tmp_path / "perl.in", R997_GENOME)
    port = write(tmp_path / "port.in", port_genome_without_x())

    # Act
    report = compare_script(perl, port, "genome.in", ("autosome",), "f")

    # Assert
    assert report.startswith("known divergence: genome.in (divergences 61 and 63")


R997_GENOME = (
    "mv param.tbl temp.tbl\n"
    "merlin -d merlin_autosome_f.dat -p g.ped --prefix merlin_autosome_f --error\n"
    "pedwipe -d merlin_autosome_f.dat -p g.ped -e merlin_autosome_f.err\n"
    "mv wiped.dat merlin_autosome_wiped_f.dat\n"
    "mv wiped.ped merlin_autosome_wiped_f.ped\n"
    "minx -d merlin_X_f.dat -p g.ped --prefix merlin_X_f --error\n"
    "pedwipe -d merlin_X_f.dat -p g.ped -e merlin_X_f.err\n"
    "mv wiped.dat merlin_X_wiped_f.dat\n"
    "mv wiped.ped merlin_X_wiped_f.ped\n"
    "rm wiped.freq\n"
    "mv temp.tbl param.tbl\n"
    "merlin -d merlin_autosome_wiped_f.dat --model param.tbl --prefix merlin_autosome_f\n"
    "minx -d merlin_X_wiped_f.dat --model param.tbl --prefix merlin_X_f\n"
)


def port_genome_without_x() -> str:
    """A port genome script for a run with autosome markers only."""
    return (
        "ls param.tbl > /dev/null\n"
        "rm -rf wipe_g\n"
        "mkdir wipe_g\n"
        "(cd wipe_g && merlin -d ../merlin_autosome_f.dat -p ../g.ped "
        "--prefix ../merlin_autosome_f --error && pedwipe -d ../merlin_autosome_f.dat "
        "-p ../g.ped -e ../merlin_autosome_f.err)\n"
        "mv wipe_g/wiped.dat merlin_autosome_wiped_f.dat\n"
        "mv wipe_g/wiped.ped merlin_autosome_wiped_f.ped\n"
        "rm -r wipe_g\n"
        "merlin -d merlin_autosome_wiped_f.dat --model param.tbl "
        "--prefix merlin_autosome_f\n"
    )


def test_compare_script_fails_when_a_half_with_markers_is_missing(
    tmp_path: Path,
) -> None:
    # Arrange
    perl = write(tmp_path / "perl.in", R997_GENOME)
    port = write(tmp_path / "port.in", port_genome_without_x())

    # Act
    report = compare_script(perl, port, "genome.in", ("autosome", "X"), "f")

    # Assert
    assert report.startswith("DIFF: genome.in (genome halves")


@pytest.mark.divergence(63)
def test_compare_script_handles_a_stem_that_holds_wiped(tmp_path: Path) -> None:
    # Arrange
    perl = write(tmp_path / "perl.in", R997_GENOME.replace("_f.", "_fam_wiped_v2."))
    port = write(
        tmp_path / "port.in",
        port_genome_without_x().replace("_f.", "_fam_wiped_v2."),
    )

    # Act
    report = compare_script(perl, port, "genome.in", ("autosome",), "fam_wiped_v2")

    # Assert
    assert report.startswith("known divergence: genome.in (divergences 61 and 63")


@pytest.mark.divergence(64)
def test_compare_missing_file_is_known_when_the_r997_map_has_no_marker(
    tmp_path: Path,
) -> None:
    # Arrange
    write(tmp_path / "merlin_23_fam.map", "CHROMOSOME\tMARKER\tPOSITION\n")
    perl_file = write(tmp_path / "merlin_23_fam.in", "")
    port = tmp_path / "port"
    port.mkdir()

    # Act
    report = compare_missing_file(
        perl_file, "merlin/merlin_23_fam.in", port / "merlin_23_fam.in"
    )

    # Assert
    assert report.startswith("known divergence: merlin/merlin_23_fam.in")
    assert "divergence 64" in report


@pytest.mark.divergence(64)
def test_compare_missing_file_fails_when_the_r997_map_has_markers(
    tmp_path: Path,
) -> None:
    # Arrange
    write(tmp_path / "merlin_1_fam.map", "CHROMOSOME\tMARKER\tPOSITION\n1\tm1\t0.5\n")
    perl_file = write(tmp_path / "merlin_1_fam.in", "")
    port = tmp_path / "port"
    port.mkdir()

    # Act
    report = compare_missing_file(
        perl_file, "merlin/merlin_1_fam.in", port / "merlin_1_fam.in"
    )

    # Assert
    assert report.startswith("DIFF: merlin/merlin_1_fam.in")


@pytest.mark.divergence(64)
def test_compare_missing_file_is_plain_when_the_port_wrote_no_merlin_folder(
    tmp_path: Path,
) -> None:
    # Arrange
    write(tmp_path / "merlin_23_fam.map", "CHROMOSOME\tMARKER\tPOSITION\n")
    perl_file = write(tmp_path / "merlin_23_fam.in", "")
    other = tmp_path / "no_port" / "merlin_23_fam.in"

    # Act
    report = compare_missing_file(perl_file, "merlin/merlin_23_fam.in", other)

    # Assert
    assert report == "r997 only: merlin/merlin_23_fam.in"


@pytest.mark.divergence(64)
def test_compare_missing_file_is_plain_when_the_r997_map_is_missing(
    tmp_path: Path,
) -> None:
    # Arrange
    perl_file = write(tmp_path / "merlin_23_fam.in", "")
    port = tmp_path / "port"
    port.mkdir()

    # Act
    report = compare_missing_file(
        perl_file, "merlin/merlin_23_fam.in", port / "merlin_23_fam.in"
    )

    # Assert
    assert report == "r997 only: merlin/merlin_23_fam.in"


@pytest.mark.divergence(64)
def test_compare_missing_file_fails_when_the_r997_map_is_empty(tmp_path: Path) -> None:
    # Arrange
    write(tmp_path / "merlin_23_fam.map", "")
    perl_file = write(tmp_path / "merlin_23_fam.in", "")
    port = tmp_path / "port"
    port.mkdir()

    # Act
    report = compare_missing_file(
        perl_file, "merlin/merlin_23_fam.in", port / "merlin_23_fam.in"
    )

    # Assert
    assert report.startswith("DIFF: merlin/merlin_23_fam.in")
