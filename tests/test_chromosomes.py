"""Tests for chromosome names and genome builds."""

import polars as pl
import pytest

from pylinkdatagen.chromosomes import (
    OTHER,
    bare_chrom,
    canonical_build,
    chromosome_numbers,
    included_chromosomes,
    pseudoautosomal_regions,
)
from pylinkdatagen.errors import InputError
from pylinkdatagen.writers.common import linkage_chromosome


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("GRCh38", "GRCh38"),
        ("hg38", "GRCh38"),
        ("GRCh38.p14", "GRCh38"),
        ("GRCh38_full_analysis_set", "GRCh38"),
        ("hg19", "GRCh37"),
        ("hs37d5", "GRCh37"),
        ("T2T-CHM13v2.0", None),
        ("", None),
    ],
)
def test_canonical_build_resolves_aliases(name: str, expected: str | None) -> None:
    # Act
    build = canonical_build(name)

    # Assert
    assert build == expected


def test_unknown_build_has_no_pseudoautosomal_regions() -> None:
    # Act / Assert
    with pytest.raises(InputError, match="CHM13"):
        pseudoautosomal_regions("CHM13")


@pytest.mark.parametrize(
    ("chrom", "expected"),
    [
        ("1", 1),
        ("22", 22),
        ("X", 23),
        ("23", 23),
        ("1_random", 1),  # Perl numifies the leading digits
        ("chr1", OTHER),
        ("Y", OTHER),
        ("MT", OTHER),
        ("XY", OTHER),
        ("25", OTHER),
        (None, OTHER),
    ],
)
def test_chromosome_numbers(chrom: str | None, expected: int) -> None:
    # Act
    number = pl.select(chromosome_numbers(pl.lit(chrom, pl.String))).item()

    # Assert
    assert number == expected


def test_writers_slot_markers_as_selection_numbers_them() -> None:
    # Arrange
    chroms = pl.Series(["1", "22", "X", "1_random", "Y", "MT", "XY", None])

    # Act
    slots = pl.select(linkage_chromosome(pl.lit(chroms))).to_series().to_list()

    # Assert
    assert slots == [1, 22, 23, 1, 24, 24, 24, 24]


def test_included_chromosomes_follow_regions() -> None:
    # Act
    included = included_chromosomes({"2": [], "X": []})

    # Assert
    assert included == (2, 23)
    assert included_chromosomes(None) == tuple(range(1, 24))


@pytest.mark.parametrize(
    ("chrom", "expected"), [("chr1", "1"), ("23", "X"), ("chrX", "X"), ("MT", "MT")]
)
def test_bare_chrom(chrom: str, expected: str) -> None:
    # Act / Assert
    assert bare_chrom(chrom) == expected
