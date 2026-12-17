"""Tests for reading version-2 linkdatagen annotations."""

import gzip
from pathlib import Path

import polars as pl
import pytest
from builders import markers_from

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.annotation import read_annotation, sniff_format
from pylinkdatagen.io.annotation_v2 import read_annotation_v2
from pylinkdatagen.model import AnnotationFormat
from pylinkdatagen.resources.build import BuildInfo, build_annotation, write_annotation
from pylinkdatagen.run.pipeline import filter_chromosomes


@pytest.fixture
def annotation_file(tmp_path: Path) -> Path:
    sites = pl.DataFrame(
        {
            "chrom": ["chr1", "chr1", "chrX"],
            "pos": [100, 300, 50],
            "id": [".", "rs7", "."],
            "ref": ["G", "C", "T"],
            "alt": ["A", "T", "C"],
            "ALL": [0.25, 0.4, 0.3],
            "EUR": [0.2, 0.4, 0.3],
        }
    )
    genetic_map = pl.DataFrame(
        {
            "chrom": ["1", "1", "X", "X"],
            "pos": [0, 1000, 0, 100],
            "cm": [0.0, 1.0, 0.0, 1.0],
        }
    )
    path = tmp_path / "annot.tsv.gz"
    write_annotation(
        path,
        build_annotation(sites, genetic_map),
        BuildInfo("GRCh38", "test", "eagle", "1000G_30x", "test"),
    )
    return path


def test_reader_keeps_header_text_columns_and_allele_b_frequencies(
    annotation_file: Path,
) -> None:
    # Arrange
    path = annotation_file

    # Act
    markers, header = read_annotation_v2(path)

    # Assert
    frame = markers.frame
    assert markers.format is AnnotationFormat.LINKDATAGEN
    assert markers.freq_allele == "B"
    assert header.populations == ("ALL", "EUR")
    assert header.meta["build"] == "GRCh38"
    assert frame["ALL"].to_list() == pytest.approx([0.75, 0.4, 0.7])
    assert frame["cm"].to_list() == pytest.approx([0.1, 0.3, 0.5])
    assert frame["cm_text"].to_list() == ["0.1", "0.3", "0.5"]


def test_detects_version_2_by_magic_line(annotation_file: Path, tmp_path: Path) -> None:
    # Arrange
    legacy = tmp_path / "legacy.txt"
    legacy.write_text("Probe_set_ID\tdbSNP_RS_ID\n")

    # Act / Assert
    assert sniff_format(annotation_file) is AnnotationFormat.LINKDATAGEN
    assert sniff_format(legacy) is AnnotationFormat.AFFY
    with pytest.raises(InputError, match="use read_annotation_v2"):
        read_annotation(annotation_file)


def test_repeated_header_keys_do_not_shift_the_data(annotation_file: Path) -> None:
    # Arrange
    with gzip.open(annotation_file, "rt") as handle:
        lines = handle.readlines()
    lines.insert(1, lines[1])
    with gzip.open(annotation_file, "wt") as handle:
        handle.writelines(lines)

    # Act
    markers, header = read_annotation_v2(annotation_file)

    # Assert
    assert header.lines == sum(line.startswith("#") for line in lines)
    assert markers.frame.height == 3


def test_rejects_unknown_version(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "annot.tsv.gz"
    with gzip.open(path, "wt") as out:
        out.write("##linkdatagen_annotation=9\n#chrom\tpos\n1\t1\n")

    # Act / Assert
    with pytest.raises(InputError, match="unsupported annotation version"):
        read_annotation_v2(path)


def test_text_copies_are_kept_only_for_the_asked_populations(
    annotation_file: Path,
) -> None:
    # Arrange
    path = annotation_file

    # Act
    markers, _ = read_annotation_v2(path, text_populations=("EUR",))

    # Assert
    frame = markers.frame
    assert {"pos_text", "cm_text", "EUR_text"} <= set(frame.columns)
    assert "ALL_text" not in frame.columns
    assert frame["ALL"].to_list() == pytest.approx([0.75, 0.4, 0.7])


def test_blocks_of_any_size_give_the_same_annotation(
    annotation_file: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    whole, _ = read_annotation_v2(annotation_file)
    monkeypatch.setattr("pylinkdatagen.io.compressed.BLOCK_BYTES", 1)

    # Act
    blocks, _ = read_annotation_v2(annotation_file)

    # Assert
    assert blocks.frame.equals(whole.frame)


def test_one_population_name_as_a_string_keeps_only_its_text_copy(
    annotation_file: Path,
) -> None:
    # Arrange
    path = annotation_file

    # Act
    markers, _ = read_annotation_v2(path, text_populations="ALL_EUR")
    one, _ = read_annotation_v2(path, text_populations="EUR")

    # Assert
    assert "EUR_text" not in markers.frame.columns
    assert "ALL_text" not in markers.frame.columns
    assert "EUR_text" in one.frame.columns


def test_rows_with_a_column_less_than_the_column_line_are_an_input_error(
    annotation_file: Path,
) -> None:
    # Arrange
    with gzip.open(annotation_file, "rt") as handle:
        lines = handle.readlines()
    short = [
        line if line.startswith("#") else line.rsplit("\t", 1)[0] + "\n"
        for line in lines
    ]
    with gzip.open(annotation_file, "wt") as handle:
        handle.writelines(short)

    # Act / Assert
    with pytest.raises(
        InputError, match=r"line \d+ has 10 columns, but 11 are expected"
    ):
        read_annotation_v2(annotation_file)


@pytest.mark.parametrize("text_populations", [("ALL",), ("EUR",)])
def test_bad_number_in_a_population_is_an_input_error_with_or_without_text_copy(
    annotation_file: Path, text_populations: tuple[str, ...]
) -> None:
    # Arrange
    with gzip.open(annotation_file, "rt") as handle:
        lines = handle.readlines()
    lines[-1] = lines[-1].rsplit("\t", 1)[0] + "\t.\n"
    with gzip.open(annotation_file, "wt") as handle:
        handle.writelines(lines)

    # Act / Assert
    with pytest.raises(InputError, match=r"annot\.tsv\.gz: "):
        read_annotation_v2(annotation_file, text_populations=text_populations)


def test_null_chromosome_row_is_dropped_by_the_chromosome_filter() -> None:
    # Arrange
    markers = markers_from({"chrom": ["1", None, "2"], "CEU": [0.1, 0.2, 0.3]})

    # Act
    kept = filter_chromosomes(markers, "CEU", None)

    # Assert
    assert kept.frame["chrom"].to_list() == ["1", "2"]
