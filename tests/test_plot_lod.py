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
    "CHR\tPOS\tLABEL\tANALYSIS\tZSCORE\tDELTA\tLOD\tPVALUE\tEXLOD\tEXPVALUE\n"
)


@pytest.fixture
def folder(tmp_path: Path) -> Path:
    (tmp_path / "merlin_1_dominant-parametric.tbl").write_text(
        PARAMETRIC + "1\t0.0\tm1\tD\t-1.0\t1\t0\n1\t0.5\tm2\tD\t2.4\t1\t0\n"
    )
    # X is labelled 999 and chromosome 2 is missing.
    (tmp_path / "merlin_23_dominant-parametric.tbl").write_text(
        PARAMETRIC
        + "999\t0.0\tm1\tD\t-3.0\t1\t0\n999\t0.2\tm2\tD\t-INF\t1\t0\n"
        + "999\t0.4\tm3\tD\tna\t1\t0\n999\t0.6\tm4\tD\t0.5\t1\t0\n"
    )
    (tmp_path / "merlin_1_dominant-nonparametric.tbl").write_text(
        NONPARAMETRIC + "1\t0.5\tm2\tNpl\t1\t1\t1\t0.1\t1.1\t0.1\n"
        "1\t0.5\tm2\tPairs\t1\t1\t1\t0.1\t0.9\t0.1\n"
    )
    return tmp_path


def test_parametric_parsing_handles_x_label_and_missing_values(folder: Path) -> None:
    # Arrange
    paths = plot_lod.find_tables(folder, "dominant", "parametric")

    # Act
    table = plot_lod.load_parametric(paths)

    # Assert
    assert table["chr"].unique().sort().to_list() == [1, 23]
    assert table.filter(pl.col("chr") == 23)["lod"].to_list() == [-3.0, -2.0, 0.5]
    assert table["cm"].max() == pytest.approx(60.0)


def test_exlod_is_chosen_by_analysis(folder: Path) -> None:
    # Arrange
    paths = plot_lod.find_tables(folder, "dominant", "nonparametric")

    # Act
    table = plot_lod.load_exlod(paths, "Pairs")

    # Assert
    assert table["exlod"].to_list() == [0.9]


def test_offsets_accumulate_over_present_chromosomes(folder: Path) -> None:
    # Arrange
    paths = plot_lod.find_tables(folder, "dominant", "parametric")
    table = plot_lod.load_parametric(paths)

    # Act
    merged, offsets = plot_lod.merge_tables(table, None)

    # Assert
    assert offsets["name"].to_list() == ["1", "X"]
    assert offsets["start"].to_list() == [0.0, 50.0]
    assert offsets["centre"].to_list() == [25.0, 80.0]
    assert merged["cum_cm"].max() == pytest.approx(110.0)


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


def test_unknown_analysis_lists_those_present(folder: Path) -> None:
    # Arrange
    paths = plot_lod.find_tables(folder, "dominant", "nonparametric")

    # Act
    with pytest.raises(plot_lod.PlotError) as error:
        plot_lod.load_exlod(paths, "ALL")

    # Assert
    assert "Npl" in str(error.value) and "Pairs" in str(error.value)


def test_top_of_axis_covers_a_high_exlod(folder: Path) -> None:
    # Arrange
    parametric = plot_lod.load_parametric(
        plot_lod.find_tables(folder, "dominant", "parametric")
    )
    exlod = pl.DataFrame({"chr": [1], "cm": [50.0], "exlod": [7.0]})
    merged, offsets = plot_lod.merge_tables(parametric, exlod)

    # Act
    spec = plot_lod.build_chart(merged, offsets, "t", "s", "c").to_dict()

    # Assert
    domains = [
        layer["encoding"]["y"]["scale"]["domain"]
        for layer in spec["vconcat"][0]["layer"]
        if "scale" in layer.get("encoding", {}).get("y", {})
    ]
    assert all(domain[1] >= 7.0 for domain in domains)


def test_minus_infinity_maps_to_the_floor(folder: Path) -> None:
    # Arrange
    paths = plot_lod.find_tables(folder, "dominant", "parametric")

    # Act
    table = plot_lod.load_parametric(paths)

    # Assert
    assert plot_lod.LOD_FLOOR in table["lod"].to_list()
    assert table.filter(pl.col("chr") == 23).height == 3


def test_bad_label_returns_one_and_lists_labels(
    folder: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # Arrange
    args = ["--folder", str(folder), "--out", str(tmp_path / "p"), "--label", "zzz"]

    # Act
    status = plot_lod.main(args)

    # Assert
    assert status == 1
    assert "D" in capsys.readouterr().err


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
