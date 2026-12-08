"""Matching report and affection check for `linkdatagen run`, on synthetic pedigrees."""

import polars as pl
import pytest

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.pedigree import COLUMNS, SampleNames
from pylinkdatagen.run.pipeline import match_pedigree
from pylinkdatagen.run.samples import (
    FamilyTyping,
    Individual,
    check_affection,
    matching_warnings,
)


def frame(text: str) -> pl.DataFrame:
    rows = [line.split() for line in text.strip().splitlines()]
    return pl.DataFrame(rows, schema=dict.fromkeys(COLUMNS, pl.String), orient="row")


FAMILIES = """
F P1 0 0 1 1
F P2 0 0 2 1
F C1 P1 P2 1 2
F GM 0 0 2 2
G S1 0 0 1 2
G S2 0 0 2 1
"""


def test_check_affection_accepts_0_1_and_2() -> None:
    # Arrange
    pedigree = frame("F A 0 0 1 0\nF B 0 0 2 1\nF C A B 1 2\n")

    # Act
    check_affection(pedigree)

    # Assert: no error raised


@pytest.mark.parametrize("code", ["-9", "9", "affected", "1.0"])
def test_check_affection_names_the_row_and_the_value(code: str) -> None:
    # Arrange
    pedigree = frame(f"F A 0 0 1 1\nF B 0 0 2 {code}\n")

    # Act
    with pytest.raises(InputError) as caught:
        check_affection(pedigree)

    # Assert
    message = str(caught.value)
    assert f"F B has affection code {code}" in message
    assert "missing must be written as 0" in message


def test_matching_lists_unmatched_individuals_and_unused_samples() -> None:
    # Arrange
    pedigree = frame(FAMILIES)
    available = {"P1", "P2", "C1", "C2", "S2"}

    # Act
    matching = match_pedigree(pedigree, available, SampleNames()).matching

    # Assert
    assert matching.unmatched_individuals == (
        Individual("F", "GM", "GM"),
        Individual("G", "S1", "S1"),
    )
    assert matching.unused_vcf_samples == ("C2",)
    assert matching.untyped_affected == (
        Individual("F", "GM", "GM"),
        Individual("G", "S1", "S1"),
    )


def test_matching_reports_the_renamed_sample_looked_for() -> None:
    # Arrange
    pedigree = frame("F A 0 0 1 1\nF B 0 0 2 2\n")
    renames = SampleNames(by_iid={"B": "DNA-B"})

    # Act
    matching = match_pedigree(pedigree, {"A", "DNA-B1"}, renames).matching

    # Assert
    assert matching.unmatched_individuals == (Individual("F", "B", "DNA-B"),)
    assert matching.unused_vcf_samples == ("DNA-B1",)


def test_matching_counts_typed_members_per_family() -> None:
    # Arrange
    pedigree = frame(FAMILIES)
    available = {"P1", "P2", "C1", "S2"}

    # Act
    matching = match_pedigree(pedigree, available, SampleNames()).matching

    # Assert
    assert matching.families == (
        FamilyTyping("F", members=4, typed=3, affected=2, typed_affected=1),
        FamilyTyping("G", members=2, typed=1, affected=1, typed_affected=0),
    )


def test_warnings_cover_each_gap() -> None:
    # Arrange
    pedigree = frame(FAMILIES)
    available = {"P1", "P2", "C1", "C2", "S2"}
    matching = match_pedigree(pedigree, available, SampleNames()).matching

    # Act
    warnings = matching_warnings(matching)

    # Assert
    assert warnings == [
        "2 pedigree individuals have no VCF sample and are untyped: F GM, G S1",
        "1 VCF sample is not in the pedigree and is not used: C2",
        "2 affected individuals are untyped: F GM, G S1",
        "family G has 1 typed member; linkage needs at least two",
        "family G has no typed affected member",
    ]


def test_no_warnings_when_every_individual_and_sample_matches() -> None:
    # Arrange
    pedigree = frame("F A 0 0 1 1\nF B 0 0 2 1\nF C A B 1 2\n")
    matching = match_pedigree(pedigree, {"A", "B", "C"}, SampleNames()).matching

    # Act
    warnings = matching_warnings(matching)

    # Assert
    assert warnings == []


def test_long_lists_are_shortened_in_warnings() -> None:
    # Arrange
    pedigree = frame("F A 0 0 1 1\nF B 0 0 2 2\n")
    available = {"A", "B"} | {f"X{i:02d}" for i in range(15)}
    matching = match_pedigree(pedigree, available, SampleNames()).matching

    # Act
    warnings = matching_warnings(matching)

    # Assert
    assert len(matching.unused_vcf_samples) == 15
    assert warnings == [
        "15 VCF samples are not in the pedigree and are not used: "
        + ", ".join(f"X{i:02d}" for i in range(10))
        + " and 5 more (all listed in run.json)"
    ]
