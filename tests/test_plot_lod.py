"""Tests for the genome-wide LOD plot script in examples/."""

import importlib.util
from pathlib import Path

import polars as pl
import pytest

SCRIPT = Path(__file__).parents[1] / "examples" / "plot_lod.py"
spec = importlib.util.spec_from_file_location("plot_lod", SCRIPT)
assert spec is not None and spec.loader is not None
plot_lod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(plot_lod)

PARAMETRIC = "CHR\tPOS\tLABEL\tMODEL\tLOD\tALPHA\tHLOD\n"
NONPARAMETRIC = (
    "CHR\tPOS\tLABEL\tANALYSIS\tZSCORE\tDELTA\tLOD\tPVALUE\tExDELTA\tExLOD\tPVALUE\n"
)
NA_ROWS = (
    "na\tna\tmin\tdisease [Pairs]\t-1\t-1\t0\t1\t-1\t0\t1\n"
    "na\tna\tmax\tdisease [Pairs]\t3\t3\t2\t0.01\t3\t2\t0.01\n"
)
LABEL = "Rare_dominant"


@pytest.fixture
def folder(tmp_path: Path) -> Path:
    # Real precision: POS is Morgans at four decimals, LABEL is cM at three, so
    # POS * 100 (0.27) differs from the LABEL (0.274) that the nonparametric POS has.
    (tmp_path / "merlin_1_dominant-parametric.tbl").write_text(
        PARAMETRIC
        + f"1\t0.0000\t0.000\t{LABEL}\t-1.0\t1\t0\n"
        + f"1\t0.0027\t0.274\t{LABEL}\t2.4\t1\t0\n"
        + f"1\t0.5000\t50.000\t{LABEL}\t0.1\t1\t0\n"
    )
    # X is labelled 999 and chromosome 2 is missing.
    (tmp_path / "merlin_23_dominant-parametric.tbl").write_text(
        PARAMETRIC
        + f"999\t0.0\t0\t{LABEL}\t-3.0\t1\t0\n999\t0.2\t20\t{LABEL}\t-INF\t1\t0\n"
        + f"999\t0.4\t40\t{LABEL}\tna\t1\t0\n999\t0.6\t60\t{LABEL}\t0.5\t1\t0\n"
    )
    # Nonparametric POS is in cM, ANALYSIS is "<trait> [<name>]", and each
    # analysis starts with two rows that have na for CHR and POS.
    (tmp_path / "merlin_1_dominant-nonparametric.tbl").write_text(
        NONPARAMETRIC
        + NA_ROWS
        + "1\t0.274\t0.274\tdisease [Pairs]\t1\t1\t1\t0.1\t1\t1.1\t0.1\n"
        + "1\t0.274\t0.274\tdisease [ALL]\t1\t1\t1\t0.1\t1\t0.9\t0.1\n"
    )
    return tmp_path


def parametric(folder: Path) -> pl.DataFrame:
    return plot_lod.load_parametric(
        plot_lod.find_tables(folder, "dominant", "parametric")
    )


def test_parametric_parsing_handles_x_label_and_missing_values(folder: Path) -> None:
    # Arrange / Act
    table = parametric(folder)

    # Assert
    assert table["chr"].unique().sort().to_list() == [1, 23]
    assert table.filter(pl.col("chr") == 23)["lod"].to_list() == [
        -3.0,
        float("-inf"),
        0.5,
    ]
    assert table["cm"].max() == pytest.approx(60.0)


def test_parametric_cm_comes_from_the_label_column(folder: Path) -> None:
    # Arrange / Act
    table = parametric(folder)

    # Assert
    assert 0.274 in table.filter(pl.col("chr") == 1)["cm"].to_list()
    assert 0.27 not in table["cm"].to_list()


def test_cm_falls_back_to_pos_when_label_is_a_marker_name(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-parametric.tbl"
    path.write_text(PARAMETRIC + "1\t0.0027\trs123\tA\t1.0\t1\t0\n")

    # Act
    table = plot_lod.read_table(path, True, ("lod",))

    # Assert
    assert table["cm"].to_list() == [0.27]


def test_nonparametric_na_rows_are_dropped(folder: Path) -> None:
    # Arrange
    paths = plot_lod.find_tables(folder, "dominant", "nonparametric")

    # Act
    table = plot_lod.load_exlod(paths, "Pairs")

    # Assert
    assert table["cm"].to_list() == [0.274]


def test_analysis_is_matched_inside_the_brackets(folder: Path) -> None:
    # Arrange
    paths = plot_lod.find_tables(folder, "dominant", "nonparametric")

    # Act
    table = plot_lod.load_exlod(paths, "pairs")

    # Assert
    assert table["exlod"].to_list() == [1.1]


def test_unknown_analysis_lists_those_present(folder: Path) -> None:
    # Arrange
    paths = plot_lod.find_tables(folder, "dominant", "nonparametric")

    # Act
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.load_exlod(paths, "Zzz")

    # Assert
    assert "ALL" in str(error.value) and "Pairs" in str(error.value)


def test_header_only_nonparametric_table_says_no_analyses(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-nonparametric.tbl"
    path.write_text(NONPARAMETRIC)

    # Act
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.load_exlod([path], "Pairs")

    # Assert
    assert "no analyses" in str(error.value)


def test_analysis_with_only_na_exlod_is_an_error(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-nonparametric.tbl"
    path.write_text(
        NONPARAMETRIC + "1\t0.1\t0.1\tdisease [Pairs]\t1\t1\t1\t0.1\t1\tna\t0.1\n"
    )

    # Act
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.load_exlod([path], "Pairs")

    # Assert
    assert "no usable ExLOD" in str(error.value)


def test_real_precision_curves_join_on_one_row(folder: Path) -> None:
    # Arrange
    exlod = plot_lod.load_exlod(
        plot_lod.find_tables(folder, "dominant", "nonparametric"), "Pairs"
    )

    # Act
    merged, _ = plot_lod.merge_tables(parametric(folder), exlod)

    # Assert: both tables put the marker at 0.274 cM, so one row holds both values.
    row = merged.filter((pl.col("chr") == 1) & (pl.col("cm") == 0.274))
    assert row.height == 1
    assert row["lod"].to_list() == [2.4] and row["exlod"].to_list() == [1.1]


def test_each_curve_is_drawn_from_its_own_rows(folder: Path) -> None:
    # Arrange
    exlod = plot_lod.load_exlod(
        plot_lod.find_tables(folder, "dominant", "nonparametric"), "Pairs"
    )
    merged, offsets = plot_lod.merge_tables(parametric(folder), exlod)

    # Act
    spec = plot_lod.build_chart(merged, offsets, "t", "s", "c").to_dict()

    # Assert
    layers = spec["vconcat"][0]["layer"]
    ex_layer = next(
        layer
        for layer in layers
        if layer.get("encoding", {}).get("y", {}).get("field") == "exlod_plot"
        and layer["mark"]["type"] == "line"
    )
    ex_data = ex_layer["data"]["values"]
    assert len(ex_data) == 1


def test_floor_applies_to_plotted_column_only(folder: Path) -> None:
    # Arrange
    merged, _ = plot_lod.merge_tables(parametric(folder), None)

    # Act
    lod, plotted = merged["lod"], merged["lod_plot"]

    # Assert
    assert float("-inf") in lod.to_list()
    assert plotted.min() == plot_lod.LOD_FLOOR
    assert plot_lod.subtitle_for(merged, False).count("max LOD 2.40") == 1


def test_offsets_accumulate_over_present_chromosomes(folder: Path) -> None:
    # Arrange / Act
    merged, offsets = plot_lod.merge_tables(parametric(folder), None)

    # Assert
    assert offsets["name"].to_list() == ["1", "X"]
    assert offsets["start"].to_list() == [0.0, 50.0]
    assert offsets["centre"].to_list() == [25.0, 80.0]
    assert merged["cum_cm"].max() == pytest.approx(110.0)


def test_rows_sort_by_chr_and_cm(folder: Path) -> None:
    # Arrange / Act
    merged, _ = plot_lod.merge_tables(parametric(folder), None)

    # Assert
    keys = merged.select("chr", "cm").rows()
    assert keys == sorted(keys)


def test_top_of_axis_covers_a_high_exlod(folder: Path) -> None:
    # Arrange
    exlod = pl.DataFrame({"chr": [1], "cm": [50.0], "exlod": [7.0]})
    merged, offsets = plot_lod.merge_tables(parametric(folder), exlod)

    # Act
    spec = plot_lod.build_chart(merged, offsets, "t", "s", "c").to_dict()

    # Assert
    domains = [
        layer["encoding"]["y"]["scale"]["domain"]
        for layer in spec["vconcat"][0]["layer"]
        if "scale" in layer.get("encoding", {}).get("y", {})
    ]
    assert all(domain[1] >= 7.0 for domain in domains)


def test_nan_lod_becomes_null(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-parametric.tbl"
    path.write_text(PARAMETRIC + "1\t0.0\tm\tA\tnan\t1\t0\n1\t0.1\tm\tA\t1.0\t1\t0\n")

    # Act
    table = plot_lod.read_table(path, True, ("lod",))

    # Assert
    assert table["lod"].null_count() == 1
    assert table["lod"].is_nan().sum() == 0


def test_empty_table_names_the_file(tmp_path: Path) -> None:
    # Arrange
    empty = tmp_path / "merlin_1_s-parametric.tbl"
    empty.write_text("")

    # Act
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.load_parametric([empty])

    # Assert
    assert str(empty) in str(error.value)


def test_nonparametric_table_without_exlod_names_the_file(tmp_path: Path) -> None:
    # Arrange
    no_ex = tmp_path / "merlin_1_s-nonparametric.tbl"
    no_ex.write_text("CHR\tPOS\tANALYSIS\tLOD\n1\t0.1\tD [Pairs]\t1\n")

    # Act
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.load_exlod([no_ex], "Pairs")

    # Assert
    assert str(no_ex) in str(error.value)


@pytest.mark.parametrize("value", ["Y", "XY", "MT", "chrM"])
def test_unsupported_chromosome_label_names_file_and_value(
    tmp_path: Path, value: str
) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-parametric.tbl"
    path.write_text(PARAMETRIC + f"{value}\t0.0\tm\tA\t1.0\t1\t0\n")

    # Act
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.read_table(path, True, ("lod",))

    # Assert
    assert str(path) in str(error.value) and repr(value) in str(error.value)


def test_chr_prefix_is_accepted(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-parametric.tbl"
    path.write_text(PARAMETRIC + "chrX\t0.0\tm\tA\t1.0\t1\t0\n")

    # Act
    table = plot_lod.read_table(path, True, ("lod",))

    # Assert
    assert table["chr"].to_list() == [23]


def test_png_and_tsv_are_written(folder: Path, tmp_path: Path) -> None:
    # Arrange
    out = tmp_path / "plot"

    # Act
    status = plot_lod.main(
        ["--folder", str(folder), "--out", str(out), "--nonparametric", "Pairs"]
    )

    # Assert
    assert status == 0
    assert out.with_suffix(".png").read_bytes().startswith(b"\x89PNG")
    header = out.with_suffix(".tsv").read_text().splitlines()[0]
    assert header == "chr\tposition_cm\tcum_cm\tlod\texlod"
    assert "-inf" in out.with_suffix(".tsv").read_text()


def test_bad_label_returns_one(folder: Path, tmp_path: Path) -> None:
    # Arrange
    args = ["--folder", str(folder), "--out", str(tmp_path / "p"), "--label", "zzz"]

    # Act
    status = plot_lod.main(args)

    # Assert
    assert status == 1


def test_bad_label_lists_the_labels_present(
    folder: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # Arrange
    args = ["--folder", str(folder), "--out", str(tmp_path / "p"), "--label", "zzz"]

    # Act
    plot_lod.main(args)

    # Assert
    assert LABEL in capsys.readouterr().err


def test_several_labels_without_label_option_is_an_error(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # Arrange
    (tmp_path / "merlin_1_dominant-parametric.tbl").write_text(
        PARAMETRIC + "1\t0.0\tm1\tA\t1.0\t1\t0\n1\t0.0\tm1\tB\t2.0\t1\t0\n"
    )

    # Act
    status = plot_lod.main(["--folder", str(tmp_path), "--out", str(tmp_path / "p")])

    # Assert
    assert status == 1
    assert "A, B" in capsys.readouterr().err


def test_only_stem_is_found(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "merlin_1_one-parametric.tbl").write_text(PARAMETRIC)

    # Act
    found = plot_lod.choose_stem(tmp_path, None)

    # Assert
    assert found == "one"


def test_several_stems_are_listed(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "merlin_1_one-parametric.tbl").write_text(PARAMETRIC)
    (tmp_path / "merlin_1_two-parametric.tbl").write_text(PARAMETRIC)

    # Act
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.choose_stem(tmp_path, None)

    # Assert
    assert "one, two" in str(error.value)


def test_stem_match_is_exact(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "merlin_1_recessive-parametric.tbl").write_text(PARAMETRIC)
    (tmp_path / "merlin_1_x_recessive-parametric.tbl").write_text(PARAMETRIC)

    # Act
    found = plot_lod.find_tables(tmp_path, "recessive", "parametric")

    # Assert
    assert [p.name for p in found] == ["merlin_1_recessive-parametric.tbl"]


def test_wrong_stem_names_pattern_and_lists_stems(
    folder: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # Arrange
    args = ["--folder", str(folder), "--stem", "nope", "--out", str(tmp_path / "p")]

    # Act
    status = plot_lod.main(args)

    # Assert
    err = capsys.readouterr().err
    assert status == 1
    assert "merlin_<chr>_nope-parametric.tbl" in err and "dominant" in err


def test_wrong_folder_is_an_error_not_a_traceback(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # Arrange
    args = ["--folder", str(tmp_path / "missing"), "--out", str(tmp_path / "p")]

    # Act
    status = plot_lod.main(args)

    # Assert
    assert status == 1
    assert "No merlin_" in capsys.readouterr().err


def test_title_names_the_model_label(folder: Path) -> None:
    # Arrange
    merged, _ = plot_lod.merge_tables(parametric(folder), None)

    # Act
    title = plot_lod.default_title(merged["model"][0])

    # Assert
    assert LABEL in title


def test_subtitle_does_not_repeat_the_model_label(folder: Path) -> None:
    # Arrange
    merged, _ = plot_lod.merge_tables(parametric(folder), None)

    # Act
    subtitle = plot_lod.subtitle_for(merged, False)

    # Assert
    assert LABEL not in subtitle


def test_subtitle_says_no_positive_lod_when_all_nonpositive(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "merlin_1_s-parametric.tbl").write_text(
        PARAMETRIC + "1\t0.0\t0\tA\t0.0\t1\t0\n1\t0.2\t20\tA\t-1.0\t1\t0\n"
    )
    table = plot_lod.load_parametric(plot_lod.find_tables(tmp_path, "s", "parametric"))
    merged, _ = plot_lod.merge_tables(table, None)

    # Act
    subtitle = plot_lod.subtitle_for(merged, False)

    # Assert
    assert "no positive LOD" in subtitle


def test_caption_notes_clipping_when_it_occurs(folder: Path) -> None:
    # Arrange
    merged, _ = plot_lod.merge_tables(parametric(folder), None)

    # Act
    caption = plot_lod.caption_for(folder, "dominant", 2, plot_lod.is_clipped(merged))

    # Assert
    assert "drawn at -2" in caption


def test_caption_is_silent_without_clipping(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "merlin_1_s-parametric.tbl").write_text(
        PARAMETRIC + "1\t0.0\t0\tA\t0.5\t1\t0\n1\t0.1\t10\tA\t0.6\t1\t0\n"
    )
    table = plot_lod.load_parametric(plot_lod.find_tables(tmp_path, "s", "parametric"))
    merged, _ = plot_lod.merge_tables(table, None)

    # Act
    caption = plot_lod.caption_for(tmp_path, "s", 1, plot_lod.is_clipped(merged))

    # Assert
    assert "drawn at" not in caption


def test_html_has_hover_and_static_output_does_not(folder: Path) -> None:
    # Arrange
    merged, offsets = plot_lod.merge_tables(parametric(folder), None)

    # Act
    static = plot_lod.build_chart(merged, offsets, "t", "s", "c").to_dict()
    hover = plot_lod.build_chart(merged, offsets, "t", "s", "c", hover=True).to_dict()

    # Assert
    assert "params" not in str(static)
    assert "near" in str(hover)


def test_23_chromosomes_label_in_two_rows(tmp_path: Path) -> None:
    # Arrange
    for chrom in range(1, 24):
        end = 30.0 if chrom == 1 else 0.6
        (tmp_path / f"merlin_{chrom}_s-parametric.tbl").write_text(
            PARAMETRIC
            + f"{chrom}\t0.0\t0\tA\t0.1\t1\t0\n{chrom}\t{end}\t{end * 100}\tA\t0.2\t1\t0\n"
        )
    table = plot_lod.load_parametric(plot_lod.find_tables(tmp_path, "s", "parametric"))
    merged, offsets = plot_lod.merge_tables(table, None)

    # Act
    spec = plot_lod.build_chart(merged, offsets, "t", "s", "c").to_dict()

    # Assert
    assert offsets.height == 23
    assert str(spec).count("'dy': 16") >= 1


def test_numeric_marker_name_is_not_taken_as_a_position(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-parametric.tbl"
    path.write_text(PARAMETRIC + "1\t0.0027\t12345\tA\t1.0\t1\t0\n")

    # Act
    table = plot_lod.read_table(path, True, ("lod",))

    # Assert
    assert table["cm"].to_list() == [0.27]


def test_two_traits_in_one_analysis_must_be_chosen(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-nonparametric.tbl"
    path.write_text(
        NONPARAMETRIC
        + "1\t1.0\t1.0\tdisease [Pairs]\t1\t1\t1\t0.1\t1\t1.5\t0.1\n"
        + "1\t1.0\t1.0\tother [Pairs]\t1\t1\t1\t0.1\t1\t2.5\t0.1\n"
    )

    # Act
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.load_exlod([path], "Pairs")
    chosen = plot_lod.load_exlod([path], "Pairs", "other")

    # Assert
    assert "disease, other" in str(error.value)
    assert chosen["exlod"].to_list() == [2.5]


def test_one_model_keeps_the_highest_lod_at_a_shared_position(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-parametric.tbl"
    path.write_text(PARAMETRIC + "1\t0.1\tm1\tA\t1.0\t1\t0\n1\t0.1\tm2\tA\t2.0\t1\t0\n")

    # Act
    table = plot_lod.load_parametric([path])

    # Assert
    assert table["lod"].to_list() == [2.0]


def test_label_matches_exactly_before_ignoring_case(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-parametric.tbl"
    path.write_text(PARAMETRIC + "1\t0.1\t10\tA\t1.0\t1\t0\n1\t0.2\t20\ta\t2.0\t1\t0\n")

    # Act
    table = plot_lod.load_parametric([path], "a")

    # Assert
    assert table["lod"].to_list() == [2.0]


def test_ambiguous_case_insensitive_label_lists_the_labels(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-parametric.tbl"
    path.write_text(
        PARAMETRIC + "1\t0.1\t10\tAb\t1.0\t1\t0\n1\t0.2\t20\taB\t2.0\t1\t0\n"
    )

    # Act
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.load_parametric([path], "AB")

    # Assert
    assert "Ab, aB" in str(error.value)


def test_marker_named_rows_join_the_exlod_by_label(tmp_path: Path) -> None:
    # Arrange: without --grid, LABEL is a marker name and POS * 100 has two decimals.
    par = tmp_path / "merlin_1_s-parametric.tbl"
    par.write_text(
        PARAMETRIC + "1\t0.0027\trs1\tA\t2.0\t1\t0\n1\t0.01\trs2\tA\t0.5\t1\t0\n"
    )
    npl = tmp_path / "merlin_1_s-nonparametric.tbl"
    npl.write_text(
        NONPARAMETRIC
        + "1\t0.274\trs1\tdisease [Pairs]\t1\t1\t1\t0.1\t1\t1.5\t0.1\n"
        + "1\t1.002\trs2\tdisease [Pairs]\t1\t1\t1\t0.1\t1\t0.7\t0.1\n"
    )
    parametric_table = plot_lod.load_parametric([par])
    exlod = plot_lod.load_exlod([npl], "Pairs")

    # Act
    merged, _ = plot_lod.merge_tables(parametric_table, exlod)

    # Assert
    assert merged.height == 2
    assert merged["cm"].to_list() == [0.274, 1.002]
    assert merged["lod"].to_list() == [2.0, 0.5]
    assert merged["exlod"].to_list() == [1.5, 0.7]


def test_zero_length_map_is_a_plot_error(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-parametric.tbl"
    path.write_text(PARAMETRIC + "1\t0.0\t0\tA\t1.0\t1\t0\n")
    table = plot_lod.load_parametric([path])

    # Act
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.merge_tables(table, None)

    # Assert
    assert "0 cM" in str(error.value)


def test_unreadable_table_names_the_file(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-parametric.tbl"
    path.write_bytes(b"\xff\xfe\x00bad\x00")

    # Act
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.read_table(path, True, ("lod",))

    # Assert
    assert str(path) in str(error.value)


def test_positive_infinity_is_dropped_with_a_warning(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-parametric.tbl"
    path.write_text(PARAMETRIC + "1\t0.0\t0\tA\tINF\t1\t0\n1\t0.1\t10\tA\t1.0\t1\t0\n")

    # Act
    table = plot_lod.read_table(path, True, ("lod",))

    # Assert
    assert table["lod"].to_list() == [None, 1.0]
    err = capsys.readouterr().err
    assert str(path) in err and "1 +INF" in err


def test_stem_with_glob_characters_is_found(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "merlin_1_fam[1]-parametric.tbl").write_text(PARAMETRIC)

    # Act
    found = plot_lod.find_tables(tmp_path, "fam[1]", "parametric")

    # Assert
    assert len(found) == 1


def test_unwritable_out_is_one_line_and_exit_one(
    folder: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # Arrange
    blocker = tmp_path / "file"
    blocker.write_text("")

    # Act
    status = plot_lod.main(
        ["--folder", str(folder), "--out", str(blocker / "sub" / "p")]
    )

    # Assert
    assert status == 1
    assert len(capsys.readouterr().err.strip().splitlines()) == 1


def test_missing_out_folder_is_created(folder: Path, tmp_path: Path) -> None:
    # Arrange
    out = tmp_path / "new" / "plots" / "p"

    # Act
    status = plot_lod.main(["--folder", str(folder), "--out", str(out)])

    # Assert
    assert status == 0
    assert out.with_suffix(".png").exists()


def test_flat_peak_reports_the_first_position(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "merlin_1_s-parametric.tbl").write_text(
        PARAMETRIC + "1\t0.3\t30\tA\t2.0\t1\t0\n1\t0.1\t10\tA\t2.0\t1\t0\n"
    )
    table = plot_lod.load_parametric(plot_lod.find_tables(tmp_path, "s", "parametric"))
    merged, _ = plot_lod.merge_tables(table, None)

    # Act
    best = plot_lod.best_lod(merged.reverse())

    # Assert
    assert best is not None and best["cm"] == 10.0


def test_cum_cm_is_rounded_to_three_decimals(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "merlin_1_s-parametric.tbl").write_text(
        PARAMETRIC + "1\t0.0\t0\tA\t1.0\t1\t0\n1\t0.1\t10\tA\t1.0\t1\t0\n"
    )
    (tmp_path / "merlin_2_s-parametric.tbl").write_text(
        PARAMETRIC + "2\t0.0027\t0.27\tA\t1.0\t1\t0\n"
    )
    table = plot_lod.load_parametric(plot_lod.find_tables(tmp_path, "s", "parametric"))

    # Act
    merged, _ = plot_lod.merge_tables(table, None)

    # Assert
    assert all(round(v, 3) == v for v in merged["cum_cm"].to_list())


def test_caption_uses_singular_for_one_file(tmp_path: Path) -> None:
    # Arrange / Act
    caption = plot_lod.caption_for(tmp_path, "s", 1, False)

    # Assert
    assert "1 chromosome file." in caption


def test_trait_without_nonparametric_exits_one(
    folder: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # Arrange
    args = ["--folder", str(folder), "--trait", "x", "--out", str(tmp_path / "p")]

    # Act
    status = plot_lod.main(args)

    # Assert
    assert status == 1
    assert "--nonparametric" in capsys.readouterr().err


def test_table_without_numeric_pos_is_a_one_line_error(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-parametric.tbl"
    path.write_text(PARAMETRIC + "1\tabc\tm\tA\t1.0\t1\t0\n")

    # Act
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.read_table(path, True, ("lod",))

    # Assert
    assert "no numeric POS" in str(error.value)


def test_headers_that_differ_only_by_case_are_a_one_line_error(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-parametric.tbl"
    path.write_text("CHR\tPOS\tLABEL\tMODEL\tLOD\tlod\n1\t0.0\tm\tA\t1.0\t2.0\n")

    # Act
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.read_table(path, True, ("lod",))

    # Assert
    assert "lod" in str(error.value) and str(path) in str(error.value)


def test_negative_position_is_a_one_line_error(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "merlin_1_s-parametric.tbl"
    path.write_text(PARAMETRIC + "1\t-0.5\tm\tA\t1.0\t1\t0\n")

    # Act
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.read_table(path, True, ("lod",))

    # Assert
    assert "negative" in str(error.value)


@pytest.mark.parametrize("label", [None, "", "  "])
def test_empty_model_label_is_left_out_of_the_title(label: str | None) -> None:
    # Arrange, Act
    title = plot_lod.default_title(label)

    # Assert
    assert title == "Genome-wide LOD scores"


def test_empty_model_column_runs_and_titles_without_a_label(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "merlin_1_s-parametric.tbl").write_text(
        PARAMETRIC + "1\t0.0\t0\t\t0.1\t1\t0\n1\t0.5\t50\t\t1.0\t1\t0\n"
    )
    table = plot_lod.load_parametric(plot_lod.find_tables(tmp_path, "s", "parametric"))

    # Act
    title = plot_lod.default_title(table["model"][0])

    # Assert
    assert "None" not in title


def test_label_rows_separate_a_narrow_chromosome_after_a_narrow_one() -> None:
    # Arrange: three labels 10 px apart cannot share a row.
    names = ["20", "21", "22"]
    centres = [100.0, 110.0, 120.0]

    # Act
    rows = plot_lod.label_rows(names, centres)

    # Assert
    assert rows[0] != rows[1]
    assert rows[2] != rows[1]


def test_label_rows_keep_wide_chromosomes_in_one_row() -> None:
    # Arrange, Act
    rows = plot_lod.label_rows(["1", "2", "3"], [50.0, 150.0, 250.0])

    # Assert
    assert rows == [0, 0, 0]
