"""Reasons and classes of the r997 against port reader comparison, on synthetic records."""

import gzip
from pathlib import Path

import pytest
from hg19_reader_compare import (
    DETAIL_COLUMNS,
    Record,
    agreement,
    annotation_alt,
    brlmm_bases,
    detail_line,
    het_key_lost,
    needs_detail,
    port_bases,
    port_reason,
    r997_reason,
    read_fields,
    tabulate,
)


def record(**changes: str) -> Record:
    base = {
        "ref": "A", "alt": "G", "filter": "PASS", "mq": "60", "indel": ".",
        "gt": "0/1", "dp": "30", "gq": "99",
    }  # fmt: skip
    return Record(**{**base, **changes})


@pytest.mark.parametrize(
    ("changes", "reason"),
    [
        ({}, ""),
        ({"indel": "1"}, "INDEL flag"),
        ({"mq": "5"}, "MQ below minimum or missing"),
        ({"mq": "."}, "MQ below minimum or missing"),
        ({"dp": "."}, "no FORMAT/DP"),
        ({"dp": "9"}, "depth below minimum"),
        ({"alt": "G,T"}, "ALT longer than one character"),
        ({"gq": "19"}, "GQ below minimum"),
        ({"gq": "."}, ""),
        ({"gt": "./."}, "missing GT"),
    ],
)
def test_r997_reason(changes: dict[str, str], reason: str) -> None:
    # Arrange
    rec = record(**changes)

    # Act
    result = r997_reason(rec)

    # Assert
    assert result == reason


def test_r997_reason_no_record() -> None:
    assert r997_reason(None) == "no record"


@pytest.mark.parametrize(
    ("changes", "reason"),
    [
        ({}, ""),
        ({"filter": "LowQual"}, "FILTER"),
        ({"filter": "RefCall"}, ""),
        ({"ref": "C"}, "REF differs from annotation"),
        ({"dp": "9"}, "depth below minimum"),
        ({"mq": "."}, ""),
        ({"gq": "3"}, "GQ below minimum"),
    ],
)
def test_port_reason(changes: dict[str, str], reason: str) -> None:
    # Arrange
    rec = record(**changes)

    # Act
    result = port_reason(rec, "A")

    # Assert
    assert result == reason


def test_codes_to_bases() -> None:
    # Arrange, act, assert
    assert brlmm_bases(1, "G", "A") == "AG"
    assert brlmm_bases(2, "G", "A") == "AA"
    assert brlmm_bases(-1, "G", "A") is None
    assert port_bases(0, "A", "G") == "AA"
    assert port_bases(-1, "A", "G") is None


def test_het_key_lost() -> None:
    # Arrange, act, assert
    assert het_key_lost("0/1", "G", "A")
    assert not het_key_lost("0/1", "A", "G")
    assert not het_key_lost("1/1", "G", "A")
    assert not het_key_lost("0|0", "G", "A")


def test_agreement_classes() -> None:
    assert agreement(None, None) == "neither"
    assert agreement("AG", None) == "r997 only"
    assert agreement(None, "AG") == "port only"
    assert agreement("AG", "AG") == "both, same genotype"
    assert agreement("AG", "AA") == "both, different genotype"


def test_read_fields_strips_chr_and_keeps_first(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "f.tsv.gz"
    lines = [
        "chr22\t100\tA\tG\tPASS\t60\t.\t0/1\t30\t99",
        "chr22\t100\tA\tT\tPASS\t60\t.\t1/1\t30\t99",
    ]
    with gzip.open(path, "wt") as handle:
        handle.write("\n".join(lines) + "\n")

    # Act
    records = read_fields(path)

    # Assert
    assert records[("22", 100)].alt == "G"


def test_tabulate_counts() -> None:
    # Arrange
    rows = [
        {
            "sample": "s",
            "class": "r997 only",
            "r997": "",
            "port": "depth below minimum",
        },
        {
            "sample": "s",
            "class": "r997 only",
            "r997": "",
            "port": "depth below minimum",
        },
    ]

    # Act
    table = tabulate(rows)

    # Assert
    assert table["len"].to_list() == [2]


@pytest.mark.parametrize(
    ("alt", "reason"),
    [
        ("G", ""),
        (".", ""),
        ("T", "ALT is not the annotation's"),
        ("T,G", ""),
    ],
)
def test_port_reason_with_the_annotation_alt(alt: str, reason: str) -> None:
    # Arrange
    rec = record(alt=alt)

    # Act
    result = port_reason(rec, "A", "G")

    # Assert
    assert result == reason


def test_annotation_alt_is_the_allele_that_is_not_ref() -> None:
    # Arrange
    row: dict[str, object] = {"ref": "G", "allele_a": "A", "allele_b": "G"}

    # Act
    result = annotation_alt(row)

    # Assert
    assert result == "A"


@pytest.mark.parametrize(
    ("result", "wanted"),
    [
        ({"class": "both, same genotype", "r997": "", "port": ""}, False),
        ({"class": "r997 only", "r997": "", "port": "depth below minimum"}, True),
        ({"class": "neither", "r997": "no record", "port": "other"}, True),
        ({"class": "neither", "r997": "no record", "port": "no record"}, False),
    ],
)
def test_needs_detail(result: dict[str, str], wanted: bool) -> None:
    # Act
    flagged = needs_detail(result)

    # Assert
    assert flagged is wanted


def test_detail_line_has_one_cell_for_each_column() -> None:
    # Arrange
    result = {"sample": "S1", "class": "r997 only", "r997": "", "port": "other"}
    row: dict[str, object] = {
        "chrom": "22", "pos": 100, "ref": "A", "allele_a": "A", "allele_b": "G",
    }  # fmt: skip

    # Act
    line = detail_line(result, row, record())

    # Assert
    assert len(line.rstrip("\n").split("\t")) == len(DETAIL_COLUMNS)
    assert line.startswith("S1\t22\t100\tr997 only\t\tother\tA\tA\tG\tA\tG\tPASS")
