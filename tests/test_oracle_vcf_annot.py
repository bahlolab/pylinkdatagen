"""`oracle_vcf.py annot` and `recode`: r997's reader annotation, flip flags and recoded calls."""

import argparse
from pathlib import Path

import polars as pl
import pytest
from oracle_vcf import reader_annotation, recode_flipped, write_annotation

from pylinkdatagen.resources.build import BuildInfo, build_annotation
from pylinkdatagen.resources.build import write_annotation as write_v2


@pytest.fixture
def v2_annotation(tmp_path: Path) -> Path:
    """Two markers per orientation on chromosome 1 and X, one X marker in the PAR."""
    sites = pl.DataFrame(
        {
            "chrom": ["chr1", "chr1", "chr1", "chrX", "chrX"],
            "pos": [100, 200, 300, 100_000, 5_000_000],
            "id": [".", ".", ".", ".", "."],
            "ref": ["G", "A", "A", "G", "A"],
            "alt": ["A", "G", "C", "T", "T"],
            "EUR": [0.25, 0.4, 0.2, 0.3, 0.1],
        }
    )
    genetic_map = pl.DataFrame(
        {
            "chrom": ["1", "1", "X", "X"],
            "pos": [0, 1000, 0, 10_000_000],
            "cm": [0.0, 1.0, 0.0, 1.0],
        }
    )
    path = tmp_path / "annot.tsv.gz"
    write_v2(
        path,
        build_annotation(sites, genetic_map),
        BuildInfo("GRCh37", "test", "eagle", "1000G_p3", "test"),
    )
    return path


def read_table(path: Path) -> pl.DataFrame:
    return pl.read_csv(path, separator="\t", comment_prefix="#", infer_schema_length=0)


def test_annot_writes_reader_file_with_alphabetical_alleles(
    v2_annotation: Path, tmp_path: Path
) -> None:
    # Arrange
    out = tmp_path / "out"
    args = argparse.Namespace(
        annot=v2_annotation, pop="EUR", perl_pop="CEU", regions="1,X", out=out
    )

    # Act
    write_annotation(args)

    # Assert
    swapped = read_table(out / "annotHapMap2U.txt")
    reader = read_table(out / "reader" / "annotHapMap2U.txt")
    flipped = set((out / "flipped.txt").read_text().split())
    assert swapped.height == reader.height == 4  # the PAR marker is dropped
    assert (reader["A"] < reader["B"]).all()
    for s, r in zip(
        swapped.iter_rows(named=True), reader.iter_rows(named=True), strict=True
    ):
        is_flipped = s["A"] > s["B"]
        assert (s["rs_name"] in flipped) == is_flipped
        freq_s = float(s["allele_frequencies_CEU"])
        freq_r = float(r["allele_frequencies_CEU"])
        assert freq_r == pytest.approx(1 - freq_s if is_flipped else freq_s)
        assert (s["A"], s["B"]) == (
            (r["B"], r["A"]) if is_flipped else (r["A"], r["B"])
        )
    assert flipped <= set(swapped["rs_name"])


def test_recode_exchanges_codes_at_flipped_markers_only() -> None:
    # Arrange
    lines = ["rs1\t0\t1\t2\t-1", "rs2\t0\t2\t1\t2"]

    # Act
    recoded = recode_flipped(lines, {"rs1"})

    # Assert
    assert recoded == ["rs1\t2\t1\t0\t-1", "rs2\t0\t2\t1\t2"]


def test_reader_annotation_flips_only_markers_with_a_after_b() -> None:
    # Arrange
    swapped = pl.DataFrame(
        {
            "rs_name": ["rs1", "rs2"],
            "A": ["A", "G"],
            "B": ["G", "A"],
            "allele_frequencies_CEU": ["0.25", "0.4"],
        }
    )

    # Act
    reader, flipped = reader_annotation(swapped, "CEU")

    # Assert
    assert flipped.to_list() == [False, True]
    assert reader["A"].to_list() == ["A", "A"]
    assert reader["B"].to_list() == ["G", "G"]
    assert reader["allele_frequencies_CEU"].to_list() == ["0.25", "0.6"]
