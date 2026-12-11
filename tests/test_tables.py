from pathlib import Path

import numpy as np
import polars as pl
import pytest

from pylinkdatagen.errors import InputError
from pylinkdatagen.formats import fixed4, perl_g
from pylinkdatagen.io import annotation
from pylinkdatagen.model import AnnotationFormat, CallTallies, Markers, SampleMap
from pylinkdatagen.tables import (
    sex_chromosome_fields,
    write_call_rates,
    write_pedigree_table,
    write_sex_chromosome_tables,
)

DATA = Path(__file__).parent / "data"


@pytest.mark.parametrize(
    ("value", "expected"),
    [
        (2 * 0.471 * (1 - 0.471), "0.498318"),
        (1.0, "1"),
        (4e-04, "0.0004"),
        (None, "NA"),
    ],
)
def test_perl_g(value, expected):
    # Act
    text = perl_g(value)

    # Assert
    assert text == expected


def test_fixed4_rounds_like_printf():
    # Assert
    assert fixed4(0.95225) == "0.9523"


def test_write_pedigree_table(tmp_path):
    # Arrange
    frame = pl.DataFrame([("F", "1", "0", "0", "1", "0")], orient="row")

    # Act
    write_pedigree_table(tmp_path / "pedigree.txt", frame, SampleMap(columns=(2,)))

    # Assert
    assert (tmp_path / "pedigree.txt").read_text() == (
        "FID\tIID\tPID\tMID\tSex\tAffStat\tGenotyped?\nF\t1\t0\t0\t1\t0\tYes\n"
    )


def test_write_call_rates(tmp_path):
    # Arrange
    tallies = CallTallies(
        hom=np.array([6]), het=np.array([3]), miss=np.array([1]), total=np.array([10])
    )

    # Act
    write_call_rates(tmp_path / "rates.txt", (("F", "1"),), tallies)

    # Assert
    assert (tmp_path / "rates.txt").read_text() == (
        "FID\tIID\tCalRate\tHom\tHet\tMiss\nF\t1\t0.9000\t0.6000\t0.3000\t0.1000\n"
    )


def test_write_call_rates_rejects_samples_without_calls(tmp_path):
    # Arrange
    tallies = CallTallies(
        hom=np.array([0]), het=np.array([0]), miss=np.array([0]), total=np.array([0])
    )

    # Act and assert
    with pytest.raises(InputError, match="No genotype calls .* sample F 1"):
        write_call_rates(tmp_path / "rates.txt", (("F", "1"),), tallies)


def test_write_sex_chromosome_tables_universal(tmp_path):
    # Arrange
    markers, _ = annotation.read_annotation(DATA / "annot_universal.txt")
    markers = annotation.filter_annotation(markers, "CEU")

    # Act
    write_sex_chromosome_tables(tmp_path, markers, "CEU")

    # Assert
    assert (tmp_path / "chrX_SNPs.txt").read_text() == (
        "rs23\tX\tC\t1.0\t0.6\t0.48\trs23\t400\tG\tT\t\n"
    )
    assert (tmp_path / "chrY_SNPs.txt").read_text() == (
        "rs24\tY\tA\tNA\t0.7\t0.42\trs24\t500\tG\tT\t\n"
    )
    assert (tmp_path / "chrMT_SNPs.txt").read_text() == ""


def test_write_sex_chromosome_tables_affy_prints_chd_frequency(tmp_path):
    # Arrange
    markers, _ = annotation.read_annotation(DATA / "annot_affy.txt")
    markers = annotation.filter_annotation(markers, "CEU")

    # Act
    write_sex_chromosome_tables(tmp_path, markers, "CEU")

    # Assert
    assert (tmp_path / "chrX_SNPs.txt").read_text() == (
        "SNP_A-5\tX\t0.056\t2.5\t1.0\t0\trs5\t7000\t\n"
    )


def test_write_sex_chromosome_tables_legacy_prints_values_as_read(tmp_path):
    # Arrange
    markers, _ = annotation.read_annotation(DATA / "annot_illumina_legacy.txt")
    markers = annotation.filter_annotation(markers, "CEU")

    # Act
    write_sex_chromosome_tables(tmp_path, markers, "CEU")

    # Assert
    assert (tmp_path / "chrY_SNPs.txt").read_text() == (
        "rs16\tY\tA/G\t-\t0.6\t0.48\trs16\t700\t\n"
    )


@pytest.mark.divergence(48)
def test_legacy_illumina_sex_chromosome_fields_print_the_rs_name() -> None:
    # Arrange: r997 prints the probe ID (rsid); the port prints the rs name (id).
    markers = Markers(
        frame=pl.DataFrame(
            {
                "id": ["rs1"],
                "rsid": ["probe1"],
                "chrom": ["X"],
                "cm": [1.5],
                "pos": [100],
                "snp_type": ["A/G"],
                "CEU": [0.25],
                "CEU_text": ["0.25"],
                "cm_text": ["1.5"],
                "pos_text": ["100"],
            }
        ),
        format=AnnotationFormat.ILLUMINA_LEGACY,
    )

    # Act
    fields = sex_chromosome_fields(markers, "CEU").row(0)

    # Assert
    assert fields[0] == "rs1"
    assert fields[6] == "rs1"
