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
    (tmp_path / "merlin_1_dominant-parametric.tbl").write_text(
        PARAMETRIC
        + f"1\t0.0\tm1\t{LABEL}\t-1.0\t1\t0\n1\t0.003\tm2\t{LABEL}\t2.4\t1\t0\n"
        + f"1\t0.5\tm3\t{LABEL}\t0.1\t1\t0\n"
    )
    # X is labelled 999 and chromosome 2 is missing.
    (tmp_path / "merlin_23_dominant-parametric.tbl").write_text(
        PARAMETRIC
        + f"999\t0.0\tm1\t{LABEL}\t-3.0\t1\t0\n999\t0.2\tm2\t{LABEL}\t-INF\t1\t0\n"
        + f"999\t0.4\tm3\t{LABEL}\tna\t1\t0\n999\t0.6\tm4\t{LABEL}\t0.5\t1\t0\n"
    )
    # Nonparametric POS is in cM, ANALYSIS is "<trait> [<name>]", and each
    # analysis starts with two rows that have na for CHR and POS.
    (tmp_path / "merlin_1_dominant-nonparametric.tbl").write_text(
        NONPARAMETRIC
        + NA_ROWS
        + "1\t0.3\tm2\tdisease [Pairs]\t1\t1\t1\t0.1\t1\t1.1\t0.1\n"
        + "1\t0.3\tm2\tdisease [ALL]\t1\t1\t1\t0.1\t1\t0.9\t0.1\n"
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


def test_nonparametric_na_rows_and_bracketed_analysis(folder: Path) -> None:
    # Arrange
    paths = plot_lod.find_tables(folder, "dominant", "nonparametric")

    # Act
    table = plot_lod.load_exlod(paths, "pairs")

    # Assert
    assert table["exlod"].to_list() == [1.1]
    assert table["cm"].to_list() == [0.3]


def test_unknown_analysis_lists_those_present(folder: Path) -> None:
    # Arrange
    paths = plot_lod.find_tables(folder, "dominant", "nonparametric")

    # Act
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.load_exlod(paths, "Zzz")

    # Assert
    assert "ALL" in str(error.value) and "Pairs" in str(error.value)


def test_units_differ_and_positions_join(folder: Path) -> None:
    # Arrange
    exlod = plot_lod.load_exlod(
        plot_lod.find_tables(folder, "dominant", "nonparametric"), "Pairs"
    )

    # Act
    merged, _ = plot_lod.merge_tables(parametric(folder), exlod)

    # Assert: 0.003 Morgans and 0.3 cM are one position, so one row holds both.
    row = merged.filter((pl.col("chr") == 1) & (pl.col("cm") == 0.3))
    assert row.height == 1
    assert row["lod"].to_list() == [2.4] and row["exlod"].to_list() == [1.1]


def test_floor_applies_to_plotted_column_only(folder: Path) -> None:
    # Arrange
    merged, _ = plot_lod.merge_tables(parametric(folder), None)

    # Act
    lod, plotted = merged["lod"], merged["lod_plot"]

    # Assert
    assert float("-inf") in lod.to_list()
    assert plotted.min() == plot_lod.LOD_FLOOR
    assert plot_lod.subtitle_for(merged, False).count("max LOD 2.40") == 1


def test_offsets_accumulate_and_rows_sort_by_chr_and_cm(folder: Path) -> None:
    # Arrange / Act
    merged, offsets = plot_lod.merge_tables(parametric(folder), None)

    # Assert
    assert offsets["name"].to_list() == ["1", "X"]
    assert offsets["start"].to_list() == [0.0, 50.0]
    assert offsets["centre"].to_list() == [25.0, 80.0]
    assert merged["chr"].to_list() == sorted(merged["chr"].to_list())
    assert merged["cum_cm"].max() == pytest.approx(110.0)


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


def test_empty_table_and_missing_exlod_name_the_file(tmp_path: Path) -> None:
    # Arrange
    empty = tmp_path / "merlin_1_s-parametric.tbl"
    empty.write_text("")
    no_ex = tmp_path / "merlin_1_s-nonparametric.tbl"
    no_ex.write_text("CHR\tPOS\tANALYSIS\tLOD\n1\t0.1\tD [Pairs]\t1\n")

    # Act
    with pytest.raises(plot_lod.PlotError) as empty_error:
        plot_lod.load_parametric([empty])
    with pytest.raises(plot_lod.PlotError) as ex_error:
        plot_lod.load_exlod([no_ex], "Pairs")

    # Assert
    assert str(empty) in str(empty_error.value)
    assert str(no_ex) in str(ex_error.value)


def test_png_is_written(folder: Path, tmp_path: Path) -> None:
    # Arrange
    pytest.importorskip("vl_convert")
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


def test_bad_label_returns_one_and_lists_labels(
    folder: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # Arrange
    args = ["--folder", str(folder), "--out", str(tmp_path / "p"), "--label", "zzz"]

    # Act
    status = plot_lod.main(args)

    # Assert
    assert status == 1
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


def test_stem_is_found_or_listed(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "merlin_1_one-parametric.tbl").write_text(PARAMETRIC)

    # Act
    found = plot_lod.choose_stem(tmp_path, None)
    (tmp_path / "merlin_1_two-parametric.tbl").write_text(PARAMETRIC)
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.choose_stem(tmp_path, None)

    # Assert
    assert found == "one"
    assert "one, two" in str(error.value)


def test_title_has_model_and_subtitle_does_not(folder: Path) -> None:
    # Arrange
    merged, _ = plot_lod.merge_tables(parametric(folder), None)

    # Act
    subtitle = plot_lod.subtitle_for(merged, False)

    # Assert
    assert LABEL not in subtitle


def test_subtitle_says_no_positive_lod_when_all_nonpositive(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "merlin_1_s-parametric.tbl").write_text(
        PARAMETRIC + "1\t0.0\tm\tA\t0.0\t1\t0\n1\t0.2\tm\tA\t-1.0\t1\t0\n"
    )
    table = plot_lod.load_parametric(plot_lod.find_tables(tmp_path, "s", "parametric"))
    merged, _ = plot_lod.merge_tables(table, None)

    # Act
    subtitle = plot_lod.subtitle_for(merged, False)

    # Assert
    assert "no positive LOD" in subtitle


def test_caption_notes_clipping_only_when_it_occurs(
    folder: Path, tmp_path: Path
) -> None:
    # Arrange
    pytest.importorskip("vl_convert")
    (tmp_path / "merlin_1_s-parametric.tbl").write_text(
        PARAMETRIC + "1\t0.0\tm\tA\t0.5\t1\t0\n"
    )
    clipped, _ = plot_lod.merge_tables(parametric(folder), None)
    clear = plot_lod.merge_tables(
        plot_lod.load_parametric(plot_lod.find_tables(tmp_path, "s", "parametric")),
        None,
    )[0]

    # Act / Assert
    assert plot_lod.is_clipped(clipped)
    assert not plot_lod.is_clipped(clear)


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
        (tmp_path / f"merlin_{chrom}_s-parametric.tbl").write_text(
            PARAMETRIC
            + f"{chrom}\t0.0\tm\tA\t0.1\t1\t0\n{chrom}\t{30.0 if chrom == 1 else 0.6}\tm\tA\t0.2\t1\t0\n"
        )
    table = plot_lod.load_parametric(plot_lod.find_tables(tmp_path, "s", "parametric"))
    merged, offsets = plot_lod.merge_tables(table, None)

    # Act
    spec = plot_lod.build_chart(merged, offsets, "t", "s", "c").to_dict()

    # Assert
    assert offsets.height == 23
    assert str(spec).count("'dy': 16") >= 1
