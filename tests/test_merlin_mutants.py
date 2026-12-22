"""Unit tests of the helpers in `writers.merlin`, written to kill mutants found by mutmut.

See "Mutation testing" in docs/testing.md.
"""

from pathlib import Path

import polars as pl
import pytest
from test_writers import make_data

from pylinkdatagen.errors import InputError
from pylinkdatagen.writers.merlin import (
    GENOME_NOTE,
    PASTE_NOTE,
    analysis_lines,
    check_lines,
    chromosome_script,
    dat_halves,
    genome_script,
    halves_in,
    is_genome_script,
    left_out_halves,
    map_lines,
    mentions,
    merlin_path,
    move_lines,
    r997_readme,
    remove_stale_files,
    script_difference,
    sex_positions,
    without_missing_parts,
    write_merlin,
    write_run_scripts,
    written_positions,
)

STEM = "fam"


def test_r997_readme_drops_the_genome_note() -> None:
    # Act and assert
    assert r997_readme(f"before\n{GENOME_NOTE}after") == "before\nafter"
    assert PASTE_NOTE not in r997_readme(PASTE_NOTE)


def test_check_lines_collect_every_check_in_order() -> None:
    # Arrange
    script = (
        "echo merlin -d x --error\n"
        "(cd wipe_1 && pedwipe -p ../a.ped && merlin -d ../a.dat --error)\n"
        "(cd wipe_2 && minx -d ../b.dat --error)\n"
        "pedwipe -p c.ped\n"
        "merlin -d d.dat --error\n"
        "minx -d e.dat --error\n"
        "merlin -d f.dat --model param.tbl\n"
        "xmerlin -d g.dat --error\n"
    )

    # Act
    lines = check_lines(script)

    # Assert
    assert lines == [
        "pedwipe -p a.ped",
        "merlin -d a.dat --error",
        "minx -d b.dat --error",
        "pedwipe -p c.ped",
        "merlin -d d.dat --error",
        "minx -d e.dat --error",
    ]


def test_move_lines_drop_the_wipe_folder() -> None:
    # Arrange
    script = "mv wipe_1/wiped.dat a.dat\nmv other b\nmv wipe_1/wiped.ped a.ped\n"

    # Act
    lines = move_lines(script)

    # Assert
    assert lines == ["mv wiped.dat a.dat", "mv wiped.ped a.ped"]


def test_mentions_names_a_genome_half_file_only() -> None:
    # Act and assert
    assert mentions("run merlin_X_fam.dat", "X", STEM)
    assert mentions("run merlin_X_wiped_fam.ped", "X", STEM)
    assert not mentions("run merlin_X_fam", "X", STEM)
    assert not mentions("run merlin_autosome_fam.dat", "X", STEM)
    assert not mentions("run merlin_X_other.dat", "X", STEM)


R997 = (
    "start\n"
    "merlin -d merlin_autosome_fam.dat --model param.tbl\n"
    "minx -d merlin_X_fam.dat --model param.tbl\n"
    "rm -r wipe\n"
)


def test_without_missing_parts_drops_lines_of_left_out_halves() -> None:
    # Arrange
    port = "minx -d merlin_X_fam.dat --model param.tbl\n"

    # Act
    kept = without_missing_parts(R997, port, STEM)

    # Assert
    assert kept == "start\nminx -d merlin_X_fam.dat --model param.tbl\nrm -r wipe\n"
    assert without_missing_parts(R997, R997, STEM) == R997


def test_analysis_lines_and_genome_script_names() -> None:
    # Act and assert
    assert analysis_lines(R997) == [
        "merlin -d merlin_autosome_fam.dat --model param.tbl",
        "minx -d merlin_X_fam.dat --model param.tbl",
    ]
    assert is_genome_script("dir/merlin_genome_fam.in")
    assert not is_genome_script("dir/merlin_1_fam.in")


def test_halves_in_and_left_out_halves() -> None:
    # Arrange
    port = "minx -d merlin_X_wiped_fam.dat\n"

    # Act and assert
    assert halves_in(R997, STEM) == ("autosome", "X")
    assert halves_in(port, STEM) == ("X",)
    assert halves_in("nothing", STEM) == ()
    assert left_out_halves(R997, port, STEM) == ("autosome",)
    assert left_out_halves(R997, R997, STEM) == ()


def test_script_difference_names_what_differs() -> None:
    # Arrange
    check = "merlin -d merlin_autosome_fam.dat --error\n"
    move = "mv wipe_1/wiped.dat merlin_autosome_wiped_fam.dat\n"
    analysis = "merlin -d merlin_autosome_wiped_fam.dat --model param.tbl\n"
    r997 = check + move + analysis
    other_analysis = "merlin -d merlin_autosome_wiped_fam.dat --model param.tbl -x\n"

    # Act and assert
    assert script_difference(r997, r997, ("autosome",), STEM) is None
    assert script_difference(r997, r997, None, STEM) is None
    assert script_difference(r997, r997, ("X",), STEM) == (
        "genome halves ('autosome',) but markers in ('X',)"
    )
    assert (
        script_difference(r997, check + move + other_analysis, None, STEM)
        == "analysis lines differ"
    )
    assert script_difference(check, check, None, STEM) == "analysis lines differ"
    assert (
        script_difference(
            r997, "merlin -d other.dat --error\n" + move + analysis, None, STEM
        )
        == "error check lines differ"
    )
    assert (
        script_difference(r997, check + "mv wiped.dat x\n" + analysis, None, STEM)
        == "mv lines differ"
    )


def test_written_positions_count_repeats_and_stop_at_the_limit() -> None:
    # Arrange
    names = [f"m{i}" for i in range(10_002)]
    values = [1.0] * 10_002

    # Act and assert
    assert written_positions([1.0, 1.0, 2.0], ["a", "b", "c"], "cm") == [
        "1.0000",
        "1.00000001",
        "2.0000",
    ]
    with pytest.raises(
        InputError,
        match=r"^marker m10000 is the 10001th marker in a row at 1\.0000 cM in "
        r"cm_male, more than the 9999 that the MERLIN map can keep apart$",
    ):
        written_positions(values, names, "cm_male")


def test_written_positions_must_increase() -> None:
    # Act and assert
    with pytest.raises(
        InputError,
        match=r"^cm_female positions do not increase as written in the map$",
    ):
        written_positions([2.0, 1.0], ["a", "b"], "cm_female")


def test_sex_positions_name_the_column_that_fails() -> None:
    # Arrange
    ok = pl.DataFrame(
        {"name": ["a", "b"], "cm_female": [1.0, 2.0], "cm_male": [1.0, 2.0]}
    )
    female_falls = ok.with_columns(pl.Series("cm_female", [2.0, 1.0]))
    male_falls = ok.with_columns(pl.Series("cm_male", [2.0, 1.0]))

    # Act and assert
    assert sex_positions(ok) == [("1.0000", "1.0000"), ("2.0000", "2.0000")]
    with pytest.raises(InputError, match=r"^cm_female positions"):
        sex_positions(female_falls)
    with pytest.raises(InputError, match=r"^cm_male positions"):
        sex_positions(male_falls)


def test_r997_map_numbers_the_first_marker_when_it_repeats_the_last() -> None:
    # Arrange: chromosome 1 has two markers at 0.5 cM
    data = make_data()

    # Act
    plain = map_lines(data, 1, False)
    r997 = map_lines(data, 1, True)

    # Assert
    assert plain[0].endswith("\t0.5000\n")
    assert plain[1].endswith("\t0.50000001\n")
    assert r997[0].endswith("\t0.50000001\n")


def test_write_merlin_writes_r997_maps_only_when_asked(tmp_path: Path) -> None:
    # Arrange
    data = make_data()

    # Act
    write_merlin(tmp_path / "port", data)
    write_merlin(tmp_path / "r997", data, r997=True)

    # Assert
    port = merlin_path(tmp_path / "port", 1, data.stem, "map").read_text()
    r997 = merlin_path(tmp_path / "r997", 1, data.stem, "map").read_text()
    assert "0.50000001" in port and "\t0.5000\n" in port
    assert "0.50000001" in r997.splitlines()[1]
    assert port != r997


def test_genome_files_hold_every_chromosome(tmp_path: Path) -> None:
    # Arrange
    data = make_data()

    # Act
    write_merlin(tmp_path, data)

    # Assert
    genome = merlin_path(tmp_path, "genome", data.stem, "map").read_text()
    assert len(genome.splitlines()) == 1 + 4  # the header and four selected markers


def test_run_scripts_follow_the_marked_chromosomes(tmp_path: Path) -> None:
    # Act
    (tmp_path / "genome").mkdir()
    write_run_scripts(tmp_path, (1,), STEM, (1,))

    # Assert
    assert merlin_path(tmp_path, 1, STEM, "in").read_text() == chromosome_script(
        1, STEM
    )
    genome = merlin_path(tmp_path, "genome", STEM, "in").read_text()
    assert genome == genome_script(STEM, (1,))
    assert "minx" not in genome


def test_stale_files_of_every_extension_are_removed(tmp_path: Path) -> None:
    # Arrange
    data = make_data(chromosomes=(1,))
    stale = [
        merlin_path(tmp_path, 2, data.stem, ext)
        for ext in ("ped", "dat", "map", "freq", "in")
    ]
    kept = [merlin_path(tmp_path, 1, data.stem, "ped")]
    for path in [*stale, *kept]:
        path.touch()

    # Act
    remove_stale_files(tmp_path, data, [1])

    # Assert
    assert not any(path.exists() for path in stale)
    assert all(path.exists() for path in kept)


def test_dat_halves_lists_the_halves_with_marker_lines(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / f"merlin_autosome_{STEM}.dat").write_text("M a\n")
    (tmp_path / f"merlin_X_{STEM}.dat").write_text("A d\n")

    # Act and assert
    assert dat_halves(tmp_path, STEM) == ("autosome",)
    (tmp_path / f"merlin_autosome_{STEM}.dat").write_text("A d\n")
    assert dat_halves(tmp_path, STEM) == ("autosome", "X")
