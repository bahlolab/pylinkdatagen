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
    # Arrange
    rec = None

    # Act
    result = r997_reason(rec)

    # Assert
    assert result == "no record"


@pytest.mark.parametrize(
    ("pv4", "reason"),
    [
        ("0.5,0.5,0.5,0.5", ""),
        ("0.00001,0.5,0.5,0.5", "PV4 bias below minimum"),
        ("0.5,1e-101,0.5,0.5", "PV4 bias below minimum"),
        ("0.5,0.5,0,0.5", ""),
        ("0.5,0.5,0.5,0.00001", "PV4 bias below minimum"),
        ("0.00001,0.5", ""),
        (".", ""),
    ],
)
def test_r997_reason_pv4(pv4: str, reason: str) -> None:
    # Arrange
    rec = record(pv4=pv4)

    # Act
    result = r997_reason(rec)

    # Assert
    assert result == reason


def test_r997_reason_keeps_a_genotype_without_gq() -> None:
    # Arrange
    rec = record(gq=".")

    # Act
    result = r997_reason(rec)

    # Assert
    assert result == ""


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


@pytest.mark.parametrize(
    ("code", "bases"),
    [(1, "AG"), (2, "AA"), (-1, None)],
)
def test_brlmm_bases(code: int, bases: str | None) -> None:
    # Arrange
    allele_a, allele_b = "G", "A"

    # Act
    result = brlmm_bases(code, allele_a, allele_b)

    # Assert
    assert result == bases


@pytest.mark.parametrize(("count", "bases"), [(0, "AA"), (-1, None)])
def test_port_bases(count: int, bases: str | None) -> None:
    # Arrange
    allele_a, allele_b = "A", "G"

    # Act
    result = port_bases(count, allele_a, allele_b)

    # Assert
    assert result == bases


@pytest.mark.parametrize(
    ("gt", "allele_a", "allele_b", "lost"),
    [
        ("0/1", "G", "A", True),
        ("0/1", "A", "G", False),
        ("1/1", "G", "A", False),
        ("0|0", "G", "A", False),
    ],
)
def test_het_key_lost(gt: str, allele_a: str, allele_b: str, lost: bool) -> None:
    # Arrange: the parameters

    # Act
    result = het_key_lost(gt, allele_a, allele_b)

    # Assert
    assert result is lost


@pytest.mark.parametrize(
    ("r997", "port", "label"),
    [
        (None, None, "neither"),
        ("AG", None, "r997 only"),
        (None, "AG", "port only"),
        ("AG", "AG", "both, same genotype"),
        ("AG", "AA", "both, different genotype"),
    ],
)
def test_agreement_classes(r997: str | None, port: str | None, label: str) -> None:
    # Arrange: the parameters

    # Act
    result = agreement(r997, port)

    # Assert
    assert result == label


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
