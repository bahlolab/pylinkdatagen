"""Tests for chromosome names and genome builds."""

import polars as pl
import pytest

from pylinkdatagen.chromosomes import (
    AUTOSOMES_AND_X,
    CHROMOSOME_LENGTHS,
    OTHER,
    bare_chrom,
    canonical_build,
    chromosome_numbers,
    contig_build,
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


@pytest.mark.parametrize(
    ("lengths", "expected"),
    [
        (CHROMOSOME_LENGTHS["GRCh37"], "GRCh37"),
        (CHROMOSOME_LENGTHS["GRCh38"], "GRCh38"),
        ({"1": 249_250_621, "MT": 16_569, "GL000192.1": 547_496}, "GRCh37"),
        ({"1": 248_956_422, "X": 156_040_895}, "GRCh38"),
        ({"1": 249_250_621, "X": 156_040_895}, None),
        ({"1": 1_000, "X": 1_000}, None),
        ({"MT": 16_569}, None),
        ({}, None),
    ],
    ids=["grch37", "grch38", "grch37_partial", "grch38_partial", "mixed", "test",
         "no_autosome_or_x", "none"],
)  # fmt: skip
def test_contig_build_names_the_build_whose_lengths_match(
    lengths: dict[str, int], expected: str | None
) -> None:
    # Act
    build = contig_build(lengths)

    # Assert
    assert build == expected


def test_builds_share_no_chromosome_length() -> None:
    # Arrange
    grch37, grch38 = CHROMOSOME_LENGTHS["GRCh37"], CHROMOSOME_LENGTHS["GRCh38"]

    # Act
    shared = [c for c in grch37 if grch37[c] == grch38[c]]

    # Assert
    assert sorted(grch37) == sorted(grch38) == sorted(AUTOSOMES_AND_X)
    assert shared == []
