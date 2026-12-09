"""Tests for building an annotation from a sites table and a genetic map."""

import bz2
import gzip
from pathlib import Path

import numpy as np
import polars as pl
import pytest

from pylinkdatagen.errors import InputError
from pylinkdatagen.resources.build import (
    BuildInfo,
    build_annotation,
    drop_multiallelic,
    interpolate,
    metadata,
    orient_alleles,
    read_eagle_map,
    read_sites,
    write_annotation,
)


def sites_frame() -> pl.DataFrame:
    return pl.DataFrame(
        {
            "chrom": ["chr1", "chr1", "chr1", "chr1", "chrX"],
            "pos": [100, 200, 200, 300, 50],
            "id": [".", ".", ".", "rs7", "."],
            "ref": ["G", "A", "A", "C", "T"],
            "alt": ["A", "C", "G", "T", "C"],
            "ALL": [0.25, 0.5, 0.1, 0.4, 0.3],
            "EUR": [0.2, 0.5, 0.1, 0.4, 0.3],
        }
    )


def map_frame() -> pl.DataFrame:
    return pl.DataFrame(
        {
            "chrom": ["1", "1", "1", "X", "X"],
            "pos": [150, 250, 350, 0, 100],
            "cm": [1.0, 2.0, 2.5, 0.0, 1.0],
        }
    )


def test_interpolate_is_linear_inside_and_extends_at_end_rates() -> None:
    # Arrange
    map_pos = np.array([100, 200, 300])
    map_cm = np.array([1.0, 2.0, 4.0])
    pos = np.array([0, 50, 150, 250, 400])

    # Act
    cm = interpolate(pos, map_pos, map_cm)

    # Assert
    np.testing.assert_allclose(cm, [0.0, 0.5, 1.5, 3.0, 6.0])


def test_interpolate_needs_two_map_points() -> None:
    # Arrange
    one = np.array([100])

    # Act / Assert
    with pytest.raises(InputError):
        interpolate(np.array([1]), one, np.array([0.0]))


def test_drop_multiallelic_removes_every_record_at_shared_positions() -> None:
    # Arrange
    sites = sites_frame()

    # Act
    kept = drop_multiallelic(sites)

    # Assert
    assert kept["pos"].to_list() == [100, 300, 50]


def test_orient_alleles_gives_frequencies_of_alphabetically_later_allele() -> None:
    # Arrange
    sites = sites_frame().slice(0, 1)  # ref G, alt A, AF(alt) 0.25

    # Act
    oriented = orient_alleles(sites, ["ALL", "EUR"])

    # Assert
    row = oriented.row(0, named=True)
    assert (row["allele_a"], row["allele_b"]) == ("A", "G")
    assert row["ALL"] == pytest.approx(0.75)
    assert row["EUR"] == pytest.approx(0.8)


def test_build_annotation_keys_sites_and_orders_chromosomes() -> None:
    # Arrange
    sites = sites_frame().with_columns(
        pl.when(pl.col("chrom") == "chrX")
        .then(pl.lit("chr23"))
        .otherwise(pl.col("chrom"))
        .alias("chrom")
    )

    # Act
    annotation = build_annotation(sites, map_frame())

    # Assert
    assert annotation["id"].to_list() == ["1:100:G:A", "1:300:C:T", "X:50:T:C"]
    assert annotation["rsid"].to_list() == [None, "rs7", None]
    np.testing.assert_allclose(annotation["cm"].to_numpy(), [0.5, 2.25, 0.5])


def test_read_eagle_map_renames_chromosome_23(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "map.txt"
    path.write_text(
        "chr position COMBINED_rate(cM/Mb) Genetic_Map(cM)\n1 10 0.1 0.0\n23 20 0.2 0.5\n"
    )

    # Act
    genetic_map = read_eagle_map(path)

    # Assert
    assert genetic_map.rows() == [("1", 10, 0.0), ("X", 20, 0.5)]


def test_read_eagle_map_rejects_decreasing_genetic_positions(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "map.txt"
    path.write_text(
        "chr position COMBINED_rate(cM/Mb) Genetic_Map(cM)\n"
        "1 10 0.1 0.0\n1 20 0.1 0.5\n1 30 0.1 0.2\n"
    )

    # Act / Assert
    with pytest.raises(InputError, match=r"point at 1:30 \(0\.2 cM\)"):
        read_eagle_map(path)


def test_build_annotation_rejects_decreasing_genetic_positions() -> None:
    # Arrange
    genetic_map = map_frame().with_columns(
        pl.when(pl.col("pos") == 250).then(0.2).otherwise(pl.col("cm")).alias("cm")
    )

    # Act / Assert
    with pytest.raises(InputError, match=r"marker 1:300:C:T at 1:300"):
        build_annotation(sites_frame(), genetic_map)


def test_write_annotation_has_header_then_column_line(tmp_path: Path) -> None:
    # Arrange
    annotation = build_annotation(sites_frame(), map_frame())
    info = BuildInfo("GRCh38", "test", "eagle", "1000G_30x", "test")
    path = tmp_path / "annot.tsv.gz"

    # Act
    write_annotation(path, annotation, info)

    # Assert
    with gzip.open(path, "rt") as handle:
        lines = handle.read().splitlines()
    assert lines[0] == "##linkdatagen_annotation=2"
    assert "##populations=ALL,EUR" in lines
    assert lines[7].startswith("#chrom\tpos\tid\trsid")
    assert lines[8].split("\t")[:4] == ["1", "100", "1:100:G:A", "NA"]


def test_sex_maps_fill_columns_and_leave_unmapped_chromosomes_null() -> None:
    # Arrange
    male = map_frame().filter(pl.col("chrom") == "1")  # no X, like deCODE paternal
    female = map_frame().with_columns(pl.col("cm") * 2)

    # Act
    annotation = build_annotation(
        sites_frame(), map_frame(), {"cm_male": male, "cm_female": female}
    )

    # Assert
    assert annotation.columns[8:11] == ["cm", "cm_male", "cm_female"]
    assert annotation["cm_male"].to_list()[-1] is None
    np.testing.assert_allclose(annotation["cm_female"].to_numpy(), [1.0, 4.5, 1.0])


def test_build_date_honours_source_date_epoch(monkeypatch: pytest.MonkeyPatch) -> None:
    # Arrange
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "1700000000")
    info = BuildInfo("GRCh38", "panel", "map", "freq", "tool")

    # Act
    created = metadata(info, ["ALL"])["created"]

    # Assert
    assert created == "2023-11-14; tool=tool"


def test_read_sites_casts_columns_and_reads_bzip2(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "sites.tsv.bz2"
    path.write_bytes(
        bz2.compress(b"chrom\tpos\tid\tref\talt\tALL\nchr1\t100\t.\tA\tG\t0.25\n")
    )

    # Act
    sites = read_sites([path])

    # Assert
    assert sites.schema["pos"] == pl.Int64
    assert sites.schema["ALL"] == pl.Float64
    assert sites["id"].to_list() == [None]
