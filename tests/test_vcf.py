"""Tests for reading genotypes at annotation sites from VCF and gVCF files."""

from pathlib import Path

import numpy as np
import polars as pl
import pytest

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.genotypes.vcf import VcfFilters, alt_copies, read_vcf
from pylinkdatagen.model import MISSING, AnnotationFormat, Markers

HEADER = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##contig=<ID=chrX,length=1000>
##INFO=<ID=END,Number=1,Type=Integer,Description="End">
##FILTER=<ID=LowQual,Description="Low quality">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3
"""
RECORDS = [
    "chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t1/1:30:99\t0/0:30:99",
    "chr1\t150\t.\tA\t<NON_REF>\t.\t.\tEND=350\tGT:DP:GQ\t0/0:20:30\t0/0:5:30\t./.:0:0",
    "chr1\t400\t.\tC\tT\t50\tLowQual\t.\tGT:DP:GQ\t0/1:30:99\t0/1:30:99\t0/1:30:99",
    "chrX\t50\t.\tT\tC\t50\tPASS\t.\tGT:DP:GQ\t1:30:99\t0/1:30:99\t0/0:30:99",
]


def markers() -> Markers:
    frame = pl.DataFrame(
        {
            "id": ["1:100:G:A", "1:300:C:T", "1:400:C:T", "1:500:A:G", "X:50:T:C"],
            "chrom": ["1", "1", "1", "1", "X"],
            "pos": [100, 300, 400, 500, 50],
            "ref": ["G", "C", "C", "A", "T"],
            "alt": ["A", "T", "T", "G", "C"],
            "allele_a": ["A", "C", "C", "A", "C"],
            "allele_b": ["G", "T", "T", "G", "T"],
        }
    )
    return Markers(frame=frame, format=AnnotationFormat.LINKDATAGEN, freq_allele="B")


@pytest.fixture
def vcf_path(tmp_path: Path) -> Path:
    path = tmp_path / "family.vcf"
    path.write_text(HEADER + "\n".join(RECORDS) + "\n")
    return path


def ids() -> tuple[tuple[str, str], ...]:
    return (("F", "S1"), ("F", "S2"), ("F", "S3"))


def test_reads_snvs_blocks_and_haploid_calls_as_allele_b_copies(vcf_path: Path) -> None:
    # Arrange
    samples = ["S1", "S2", "S3"]

    # Act
    genotypes, report = read_vcf([vcf_path], markers(), samples, ids())

    # Assert
    m = MISSING
    expected = np.array(
        [
            [1, 0, 2],  # ALT is allele A, so B copies = 2 - ALT copies
            [0, m, m],  # reference block: S2 too shallow, S3 no call
            [m, m, m],  # record failed FILTER
            [m, m, m],  # not covered
            [0, 1, 2],  # haploid ALT counts as homozygous
        ]
    )
    np.testing.assert_array_equal(genotypes.calls, expected)
    assert report.failed_filter == 1
    assert report.block_sites == 1


def test_absent_as_ref_calls_uncovered_sites_homozygous_reference(
    vcf_path: Path,
) -> None:
    # Arrange
    samples = ["S1", "S2", "S3"]

    # Act
    genotypes, _ = read_vcf([vcf_path], markers(), samples, ids(), absent_as_ref=True)

    # Assert
    np.testing.assert_array_equal(genotypes.calls[3], [0, 0, 0])  # ref A is allele A
    np.testing.assert_array_equal(
        genotypes.calls[2], [MISSING] * 3
    )  # failed, not absent


def test_filters_can_be_relaxed(vcf_path: Path) -> None:
    # Arrange
    filters = VcfFilters(min_dp=0, min_gq=0, pass_only=False)

    # Act
    genotypes, _ = read_vcf([vcf_path], markers(), ["S1", "S2", "S3"], ids(), filters)

    # Assert
    np.testing.assert_array_equal(genotypes.calls[1], [0, 0, MISSING])
    np.testing.assert_array_equal(genotypes.calls[2], [1, 1, 1])


def test_output_follows_requested_sample_order(vcf_path: Path) -> None:
    # Arrange
    samples = ["S3", "S1"]

    # Act
    genotypes, _ = read_vcf([vcf_path], markers(), samples, (("F", "S3"), ("F", "S1")))

    # Assert
    np.testing.assert_array_equal(genotypes.calls[0], [2, 1])


def test_missing_sample_is_an_error(vcf_path: Path) -> None:
    # Arrange
    samples = ["S1", "S9"]

    # Act / Assert
    with pytest.raises(InputError, match="S9"):
        read_vcf([vcf_path], markers(), samples, (("F", "S1"), ("F", "S9")))


def test_alt_copies_drops_calls_with_other_alleles() -> None:
    # Arrange
    gt = np.array([[0, 2], [2, 2], [-1, -1], [1, -2]])

    # Act
    counts = alt_copies(gt, alt_index=2)

    # Assert
    np.testing.assert_array_equal(counts, [1, 2, MISSING, MISSING])


def test_thresholds_on_undeclared_format_fields_are_ignored(tmp_path: Path) -> None:
    # Arrange
    header = "\n".join(
        line
        for line in HEADER.splitlines()
        if "ID=DP" not in line and "ID=GQ" not in line
    )
    path = tmp_path / "gt_only.vcf"
    path.write_text(header + "\nchr1\t100\t.\tG\tA\t50\tPASS\t.\tGT\t0/1\t1/1\t0/0\n")

    # Act
    genotypes, _ = read_vcf([path], markers(), ["S1", "S2", "S3"], ids())

    # Assert
    np.testing.assert_array_equal(genotypes.calls[0], [1, 0, 2])


@pytest.mark.parametrize("other_first", [False, True])
def test_other_alt_at_same_position_sets_its_carriers_missing(
    tmp_path: Path, other_first: bool
) -> None:
    # Arrange
    site = "chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t0/0:30:99\t0/0:30:99"
    other = "chr1\t100\t.\tG\tT\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:99\t0/1:30:99\t0/0:30:99"
    records = [other, site] if other_first else [site, other]
    path = tmp_path / "split.vcf"
    path.write_text(HEADER + "\n".join(records) + "\n")

    # Act
    genotypes, report = read_vcf([path], markers(), ["S1", "S2", "S3"], ids())

    # Assert
    np.testing.assert_array_equal(genotypes.calls[0], [1, MISSING, 2])
    assert report.other_allele_calls == 1
