"""`linkdatagen run --sex-specific-map`: MERLIN maps with female and male positions."""

import itertools
import json
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from test_merlin_scripts import needs_merlin, readme_param_line, run_script
from test_run import PEDIGREE, genetic_map, run_args, site_table, write_vcf
from typer.testing import CliRunner, Result

from pylinkdatagen.cli import app
from pylinkdatagen.errors import InputError
from pylinkdatagen.map_order import require_sex_map_columns, require_sex_positions
from pylinkdatagen.resources.build import BuildInfo, build_annotation, write_annotation
from pylinkdatagen.writers.common import sex_columns
from pylinkdatagen.writers.merlin import written_positions

SEX_HEADER = "CHROMOSOME\tMARKER_NAME\tSEX_AVERAGED_POS\tFEMALE_POS\tMALE_POS"
AVERAGED_HEADER = "CHROMOSOME\tMARKER\tPOSITION"


def make_inputs(
    tmp_path: Path, sex_maps: dict[str, pl.DataFrame] | None = None
) -> dict[str, Path]:
    """The `test_run` family, with an annotation that has `sex_maps` (none by default)."""
    tmp_path.mkdir(parents=True, exist_ok=True)
    sites = site_table()
    annot = tmp_path / "annot.tsv.gz"
    write_annotation(
        annot,
        build_annotation(sites, genetic_map(), sex_maps),
        BuildInfo("GRCh38", "test", "test", "test", "test"),
    )
    vcf = tmp_path / "family.vcf"
    write_vcf(vcf, sites, np.random.default_rng(1))
    ped = tmp_path / "fam.ped"
    ped.write_text(PEDIGREE)
    return {"annot": annot, "vcf": vcf, "ped": ped, "out": tmp_path / "out"}


def both_maps() -> dict[str, pl.DataFrame]:
    """A male map 0.8 times and a female map 1.2 times `cm`; the male map has no X."""
    base = genetic_map()
    return {
        "cm_male": base.filter(pl.col("chrom") != "X").with_columns(pl.col("cm") * 0.8),
        "cm_female": base.with_columns(pl.col("cm") * 1.2),
    }


def invoke(inputs: dict[str, Path], *extra: str) -> Result:
    return CliRunner().invoke(app, run_args(inputs, *extra))


def read_map(path: Path) -> list[list[str]]:
    return [line.split("\t") for line in path.read_text().splitlines()]


def test_default_map_is_the_three_column_sex_averaged_map(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, both_maps())

    # Act
    result = invoke(inputs)

    # Assert
    assert result.exit_code == 0, result.output
    rows = read_map(inputs["out"] / "merlin" / "merlin_1_fam.map")
    assert rows[0] == AVERAGED_HEADER.split("\t")
    assert {len(row) for row in rows} == {3}


def test_option_does_not_change_the_averaged_column_or_the_selection(
    tmp_path: Path,
) -> None:
    # Arrange
    plain = make_inputs(tmp_path / "plain", both_maps())
    sexed = make_inputs(tmp_path / "sexed", both_maps())

    # Act
    first = invoke(plain)
    second = invoke(sexed, "--sex-specific-map")

    # Assert
    assert first.exit_code == 0 and second.exit_code == 0, second.output
    for name in (
        "merlin_1_fam.map",
        "merlin_23_fam.map",
        "genome/merlin_genome_fam.map",
    ):
        before = read_map(plain["out"] / "merlin" / name)
        after = read_map(sexed["out"] / "merlin" / name)
        assert [row[:3] for row in after[1:]] == before[1:]
        assert after[0] == SEX_HEADER.split("\t")
    for name in ("merlin_1_fam.ped", "merlin_1_fam.freq", "merlin_1_fam.dat"):
        assert (plain["out"] / "merlin" / name).read_bytes() == (
            sexed["out"] / "merlin" / name
        ).read_bytes()


def test_option_writes_female_then_male_positions_and_cm_female_on_x(
    tmp_path: Path,
) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, both_maps())

    # Act
    result = invoke(inputs, "--sex-specific-map")

    # Assert
    assert result.exit_code == 0, result.output
    merlin = inputs["out"] / "merlin"
    autosome = read_map(merlin / "merlin_1_fam.map")[1:]
    assert len(autosome) > 1
    for _, _, averaged, female, male in autosome:
        assert float(female) == pytest.approx(float(averaged[:7]) * 1.2, abs=2e-4)
        assert float(male) == pytest.approx(float(averaged[:7]) * 0.8, abs=2e-4)
    x_rows = read_map(merlin / "merlin_23_fam.map")[1:]
    assert x_rows
    for _, _, averaged, female, male in x_rows:
        assert float(female) == pytest.approx(float(averaged[:7]) * 1.2, abs=2e-4)
        assert male == female
    genome = read_map(merlin / "genome" / "merlin_genome_fam.map")
    assert {len(row) for row in genome} == {5}


def test_run_json_records_the_option(tmp_path: Path) -> None:
    # Arrange
    plain = make_inputs(tmp_path / "plain", both_maps())
    sexed = make_inputs(tmp_path / "sexed", both_maps())

    # Act
    invoke(plain)
    invoke(sexed, "--sex-specific-map")

    # Assert
    first = json.loads((plain["out"] / "run.json").read_text())
    second = json.loads((sexed["out"] / "run.json").read_text())
    assert first["sex_specific_map"] is False
    assert second["sex_specific_map"] is True


def test_option_stops_when_the_annotation_has_no_sex_columns(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path)

    # Act
    result = invoke(inputs, "--sex-specific-map")

    # Assert
    assert isinstance(result.exception, InputError)
    assert "cm_male and cm_female" in str(result.exception)
    assert "no cm_male or cm_female" in str(result.exception)


def test_option_stops_when_only_one_sex_column_exists(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, {"cm_female": both_maps()["cm_female"]})

    # Act
    result = invoke(inputs, "--sex-specific-map")

    # Assert
    assert isinstance(result.exception, InputError)
    assert "no cm_male" in str(result.exception)


def test_option_stops_on_a_selected_marker_without_a_male_position(
    tmp_path: Path,
) -> None:
    # Arrange: a male map of X only, so every chromosome 1 marker has no male position.
    male = genetic_map().filter(pl.col("chrom") == "X")
    inputs = make_inputs(tmp_path, {**both_maps(), "cm_male": male})

    # Act
    result = invoke(inputs, "--sex-specific-map")

    # Assert
    assert isinstance(result.exception, InputError)
    assert "has no male genetic position (cm_male)" in str(result.exception)
    assert not (inputs["out"] / "merlin").exists()


def test_option_needs_merlin_among_the_programs(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, both_maps())

    # Act
    result = invoke(inputs, "--sex-specific-map", "--prog", "plink")

    # Assert
    assert result.exit_code != 0
    assert "--prog includes merlin" in result.output


def sex_frame(**columns: list) -> pl.DataFrame:
    n = len(columns["slot"])
    return pl.DataFrame(
        {
            "name": [f"m{i}" for i in range(n)],
            "chrom": [str(s) for s in columns["slot"]],
            "pos": list(range(1, n + 1)),
            **columns,
        }
    )


def test_sex_positions_may_repeat_but_not_decrease() -> None:
    # Arrange
    level = sex_frame(
        slot=[1, 1, 1], cm_male=[1.0, 1.0, 2.0], cm_female=[3.0, 3.0, 3.0]
    )
    falling = sex_frame(
        slot=[1, 1, 2, 2], cm_male=[1.0, 2.0, 5.0, 4.0], cm_female=[1.0] * 4
    )

    # Act
    require_sex_positions(level)

    # Assert
    with pytest.raises(InputError, match="marker m3 at 2:4 .*male genetic position"):
        require_sex_positions(falling)


def test_x_positions_are_checked_like_the_others() -> None:
    # Arrange
    frame = sex_frame(slot=[23, 23], cm_male=[2.0, 1.0], cm_female=[2.0, 1.0])

    # Act and assert
    with pytest.raises(InputError, match="smaller female genetic position"):
        require_sex_positions(frame)


def test_x_with_null_female_map_writes_cm_in_both_columns(tmp_path: Path) -> None:
    # Arrange
    female = both_maps()["cm_female"].filter(pl.col("chrom") != "X")
    inputs = make_inputs(tmp_path, {**both_maps(), "cm_female": female})

    # Act
    result = invoke(inputs, "--sex-specific-map")

    # Assert
    assert result.exit_code == 0, result.output
    rows = read_map(inputs["out"] / "merlin" / "merlin_23_fam.map")[1:]
    assert rows
    for _, _, averaged, female_text, male_text in rows:
        assert female_text == male_text == f"{float(averaged[:7]):.4f}"


def test_run_stops_on_a_decreasing_female_x_map(tmp_path: Path) -> None:
    # Arrange
    base = genetic_map()
    falling = base.with_columns(
        pl.when(pl.col("chrom") == "X")
        .then(40.0 - pl.col("cm"))
        .otherwise(pl.col("cm"))
        .alias("cm")
    )
    inputs = make_inputs(tmp_path, {**both_maps(), "cm_female": falling})

    # Act
    result = invoke(inputs, "--sex-specific-map")

    # Assert
    assert isinstance(result.exception, InputError)
    assert "smaller female genetic position" in str(result.exception)


def test_missing_column_message_names_the_absent_one() -> None:
    # Arrange
    frame = pl.DataFrame({"cm": [1.0], "cm_male": [1.0]})

    # Act and assert
    with pytest.raises(InputError, match="no cm_female"):
        require_sex_map_columns(frame, "annot.tsv.gz")


@needs_merlin
def test_generated_scripts_run_with_the_sex_specific_maps(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, both_maps())
    assert invoke(inputs, "--sex-specific-map").exit_code == 0
    merlin = inputs["out"] / "merlin"
    for folder in (merlin, merlin / "genome"):
        param = readme_param_line(folder / "README.txt", "Rare_dominant")
        (folder / "param.tbl").write_text(param)

    # Act
    scripts = {
        "1": run_script(merlin, "merlin_1_fam.in"),
        "23": run_script(merlin, "merlin_23_fam.in"),
        "genome": run_script(merlin / "genome", "merlin_genome_fam.in"),
    }

    # Assert
    for name, done in scripts.items():
        assert done.returncode == 0, f"{name}: {done.stdout}{done.stderr}"
    assert (merlin / "merlin_1_fam-parametric.tbl").exists()
    assert (merlin / "genome" / "merlin_X_fam-parametric.tbl").exists()
    assert json.loads((inputs["out"] / "run.json").read_text())["markers"]["selected"]


def test_x_uses_cm_female_only_when_every_x_marker_has_it() -> None:
    # Arrange
    frame = pl.DataFrame(
        {
            "chrom": ["X", "X", "1"],
            "cm": [1.0, 2.0, 3.0],
            "cm_female": [1.5, 2.5, 3.5],
            "cm_male": [None, None, 3.2],
        }
    )
    partial = frame.with_columns(pl.Series("cm_female", [1.5, None, 3.5]))

    # Act
    whole = frame.select(sex_columns())
    mixed = partial.select(sex_columns())

    # Assert
    assert whole["cm_female"].to_list() == [1.5, 2.5, 3.5]
    assert whole["cm_male"].to_list() == [1.5, 2.5, 3.2]
    assert mixed["cm_female"].to_list() == [1.0, 2.0, 3.5]
    assert mixed["cm_male"].to_list() == [1.0, 2.0, 3.2]


def flat_maps() -> tuple[pl.DataFrame, dict[str, pl.DataFrame]]:
    """Averaged, male and female maps that stay level from 300 kb to 310 kb, so ten
    neighbouring sites of chromosome 1 share a position in every column."""
    points = pl.DataFrame(
        {
            "chrom": ["1"] * 5,
            "pos": [0, 300_000, 310_000, 1_000_000, 2_000_000],
            "cm": [0.0, 30.0, 30.0, 100.0, 200.0],
        }
    )
    base = pl.concat([points, genetic_map().filter(pl.col("chrom") == "X")])
    male = points.with_columns(pl.col("cm") * 0.8)
    female = base.with_columns(pl.col("cm") * 1.2)
    return base, {"cm_male": male, "cm_female": female}


@needs_merlin
def test_equal_neighbouring_positions_do_not_make_merlin_skip_the_family(
    tmp_path: Path,
) -> None:
    # Arrange
    base, sex_maps = flat_maps()
    inputs = make_inputs(tmp_path)
    write_annotation(
        inputs["annot"],
        build_annotation(site_table(), base, sex_maps),
        BuildInfo("GRCh38", "test", "test", "test", "test"),
    )
    assert invoke(inputs, "--sex-specific-map", "--binsize", "0").exit_code == 0
    merlin = inputs["out"] / "merlin"
    rows = read_map(merlin / "merlin_1_fam.map")[1:]
    assert len({row[3] for row in rows}) == len(rows)
    (merlin / "param.tbl").write_text(
        readme_param_line(merlin / "README.txt", "Rare_dominant")
    )

    # Act
    done = run_script(merlin, "merlin_1_fam.in")

    # Assert
    assert done.returncode == 0, done.stdout + done.stderr
    assert "SKIPPED" not in done.stdout + done.stderr


def test_close_floats_with_the_same_text_are_kept_apart() -> None:
    # Arrange
    values = [12.345601, 12.345649, 12.9]

    # Act
    texts = written_positions(values, ["a", "b", "c"], "cm_female")

    # Assert
    assert texts == ["12.3456", "12.34560001", "12.9000"]


def test_a_flat_run_then_a_rise_below_the_fifth_decimal_does_not_fall() -> None:
    # Arrange
    values = [12.3456, 12.3456, 12.34561, 12.3457]

    # Act
    texts = written_positions(values, list("abcd"), "cm_male")

    # Assert
    assert texts == ["12.3456", "12.34560001", "12.34560002", "12.3457"]
    written = [float(t) for t in texts]
    assert all(a < b for a, b in itertools.pairwise(written))


def test_more_than_9999_repeats_stop_naming_the_marker() -> None:
    # Arrange
    values = [5.0] * 10_001
    names = [f"m{i}" for i in range(len(values))]

    # Act and assert
    assert (
        written_positions(values[:10_000], names[:10_000], "cm_male")[-1]
        == "5.00009999"
    )
    with pytest.raises(InputError, match="marker m10000 .*cm_male"):
        written_positions(values, names, "cm_male")
