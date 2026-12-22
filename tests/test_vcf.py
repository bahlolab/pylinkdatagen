"""Tests for reading genotypes at annotation sites from VCF and gVCF files."""

import gzip
import os
import shutil
import subprocess
import warnings
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pytest
from builders import markers_from, vcf_header
from cyvcf2 import VCF

from pylinkdatagen.errors import InputError, LinkdatagenWarning
from pylinkdatagen.io.genotypes import vcf as vcf_io
from pylinkdatagen.io.genotypes.vcf import (
    AbsentFill,
    VcfFilters,
    VcfReport,
    allele_columns,
    alt_copies,
    read_vcf,
)
from pylinkdatagen.model import MISSING, Genotypes, Markers

GVCF_LINES = (
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##FILTER=<ID=LowQual,Description="Low quality">',
    '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="SV length">',
)
HEADER = vcf_header(["S1", "S2", "S3"], extra=GVCF_LINES)
RECORDS = [
    "chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t1/1:30:99\t0/0:30:99",
    "chr1\t150\t.\tA\t<NON_REF>\t.\t.\tEND=350\tGT:DP:GQ\t0/0:20:30\t0/0:5:30\t./.:0:0",
    "chr1\t400\t.\tC\tT\t50\tLowQual\t.\tGT:DP:GQ\t0/1:30:99\t0/1:30:99\t0/1:30:99",
    "chrX\t50\t.\tT\tC\t50\tPASS\t.\tGT:DP:GQ\t1:30:99\t0/1:30:99\t0/0:30:99",
]


def markers() -> Markers:
    return make_markers(
        {
            "id": ["1:100:G:A", "1:300:C:T", "1:400:C:T", "1:360:A:G", "X:50:T:C"],
            "chrom": ["1", "1", "1", "1", "X"],
            "pos": [100, 300, 400, 360, 50],
            "ref": ["G", "C", "C", "A", "T"],
            "alt": ["A", "T", "T", "G", "C"],
            "allele_a": ["A", "C", "C", "A", "C"],
            "allele_b": ["G", "T", "T", "G", "T"],
        }
    )


def make_markers(columns: dict[str, list]) -> Markers:
    return markers_from(columns)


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
    # Arrange: the reference block is dropped, as --absent-as-ref stops on a gVCF
    samples = ["S1", "S2", "S3"]
    variant_only = vcf_path.with_name("variants.vcf")
    variant_only.write_text(HEADER + "\n".join(RECORDS[:1] + RECORDS[2:]) + "\n")

    # Act
    genotypes, _ = read_vcf(
        [variant_only], markers(), samples, ids(), absent=AbsentFill()
    )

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


def single_sample_header(name: str) -> str:
    return vcf_header([name], extra=GVCF_LINES)


@pytest.mark.divergence(27)
def test_single_sample_haploid_alt_is_homozygous(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "male.g.vcf"
    path.write_text(
        single_sample_header("M")
        + "chrX\t50\t.\tT\tC\t50\tPASS\t.\tGT:DP:GQ\t1:30:99\n"
    )

    # Act
    genotypes, _ = read_vcf([path], markers(), ["M"], (("F", "M"),))

    # Assert
    assert genotypes.calls[4, 0] == 0  # two copies of ALT C, which is allele A


@pytest.mark.divergence(27)
def test_all_haploid_record_reads_each_call(tmp_path: Path) -> None:
    # Arrange
    record = "chrX\t50\t.\tT\tC\t50\tPASS\t.\tGT:DP:GQ\t1:30:99\t0:30:99\t.:30:99"
    path = tmp_path / "males.vcf"
    path.write_text(HEADER + record + "\n")

    # Act
    genotypes, _ = read_vcf([path], markers(), ["S1", "S2", "S3"], ids())

    # Assert
    np.testing.assert_array_equal(genotypes.calls[4], [0, 2, MISSING])


@pytest.mark.parametrize(
    ("gt", "expected"),
    [
        ([[1, 0]], [[1, -2]]),  # haploid, unphased flag dropped
        ([[0, 1]], [[0, -2]]),  # haploid, phased flag dropped
        ([[0, 1, 0], [1, -2, 0]], [[0, 1], [1, -2]]),  # mixed ploidy keeps the pad
        ([[0, 1, 1, 0]], [[-1, -1]]),  # triploid is a no-call
    ],
)
def test_allele_columns_drop_the_phase_flag(gt: list, expected: list) -> None:
    # Arrange
    array = np.array(gt, dtype=np.int16)

    # Act
    alleles = allele_columns(array)

    # Assert
    np.testing.assert_array_equal(alleles, expected)


@pytest.mark.parametrize(
    "record",
    [
        "chr1\t360\t.\tC\tG\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:99\t0/0:30:99\t0/1:30:99",
        "chr1\t360\t.\tAT\tA\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:99\t0/0:30:99\t0/1:30:99",
    ],
    ids=["ref_mismatch", "indel"],
)
def test_absent_as_ref_never_fills_an_observed_unusable_record(
    tmp_path: Path, record: str
) -> None:
    # Arrange: no reference block, as --absent-as-ref stops on a gVCF
    records = RECORDS[:1] + RECORDS[2:3] + [record] + RECORDS[3:]
    path = tmp_path / "unusable.vcf"
    path.write_text(HEADER + "\n".join(records) + "\n")

    # Act
    genotypes, report = read_vcf(
        [path], markers(), ["S1", "S2", "S3"], ids(), absent=AbsentFill()
    )

    # Assert
    np.testing.assert_array_equal(genotypes.calls[3], [MISSING] * 3)
    assert report.ref_mismatch + report.indel_records == 1


def test_absent_as_ref_skips_chromosomes_a_file_has_no_records_on(
    tmp_path: Path,
) -> None:
    # Arrange
    path = tmp_path / "chr1_only.vcf"
    path.write_text(HEADER + RECORDS[0] + "\n")

    # Act
    genotypes, report = read_vcf(
        [path], markers(), ["S1", "S2", "S3"], ids(), absent=AbsentFill(window=100)
    )

    # Assert
    np.testing.assert_array_equal(genotypes.calls[4], [MISSING] * 3)
    np.testing.assert_array_equal(genotypes.calls[3], [MISSING] * 3)  # past window
    assert report.uncovered_chromosomes == ["X"]
    assert report.imputed_ref == 0


@pytest.mark.divergence(27)
def test_every_annotation_site_at_a_position_is_genotyped(tmp_path: Path) -> None:
    # Arrange
    sites = make_markers(
        {
            "id": ["1:100:G:A", "1:100:G:T"],
            "chrom": ["1", "1"],
            "pos": [100, 100],
            "ref": ["G", "G"],
            "alt": ["A", "T"],
            "allele_a": ["A", "G"],
            "allele_b": ["G", "T"],
        }
    )
    record = (
        "chr1\t100\t.\tG\tT\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:99\t0/1:30:99\t1/1:30:99"
    )
    path = tmp_path / "multi.vcf"
    path.write_text(HEADER + record + "\n")

    # Act
    genotypes, _ = read_vcf([path], sites, ["S1", "S2", "S3"], ids())

    # Assert
    np.testing.assert_array_equal(genotypes.calls[0], [MISSING, MISSING, MISSING])
    np.testing.assert_array_equal(genotypes.calls[1], [0, 1, 2])


class StubVcf:
    seqnames = ("chr1", "chrUn_1", "chrX")

    def __call__(self, region: str) -> list[str]:
        return [f"{region}:record"]


def test_indexed_files_are_read_only_on_annotation_chromosomes(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Arrange
    monkeypatch.setattr(vcf_io, "is_indexed", lambda path: True)
    monkeypatch.setattr(vcf_io, "check_index_gives_first_record", lambda v, p: None)
    monkeypatch.setattr(vcf_io, "loaded_index", lambda path: None)

    # Act
    found = list(vcf_io.records(StubVcf(), Path("x.vcf.gz"), {"1", "X"}))  # type: ignore[arg-type]

    # Assert
    assert found == ["chr1:record", "chrX:record"]


DELETION = (
    "chr1\t298\t.\tCAGT\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t0/0:30:99\t1/1:30:99"
)
"""Deletes bases 299 to 301, spanning the site at 300; S1 and S3 carry it."""
SITE_300 = "chr1\t300\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:99\t0/0:30:99\t0/0:30:99"


def write_vcf(path: Path, records: list[str]) -> Path:
    path.write_text(HEADER + "\n".join(records) + "\n")
    return path


@pytest.mark.divergence(35)
@pytest.mark.parametrize("deletion_first", [True, False])
def test_deletion_starting_upstream_sets_its_carriers_missing(
    tmp_path: Path, deletion_first: bool
) -> None:
    # Arrange
    records = [DELETION, SITE_300] if deletion_first else [SITE_300, DELETION]
    path = write_vcf(tmp_path / "joint.vcf", records)

    # Act
    genotypes, report = read_vcf([path], markers(), ["S1", "S2", "S3"], ids())

    # Assert
    np.testing.assert_array_equal(genotypes.calls[1], [MISSING, 0, MISSING])
    assert report.deletion_records == 1
    assert report.deleted_calls == 2
    assert report.indel_records == 0  # no annotation site at the deletion's POS


def test_absent_as_ref_never_fills_a_site_inside_a_carriers_deletion(
    tmp_path: Path,
) -> None:
    # Arrange: site 300 has no record of its own, but lies within the file's span
    path = write_vcf(tmp_path / "joint.vcf", [RECORDS[0], DELETION, RECORDS[2]])

    # Act
    genotypes, report = read_vcf(
        [path], markers(), ["S1", "S2", "S3"], ids(), absent=AbsentFill()
    )

    # Assert
    np.testing.assert_array_equal(genotypes.calls[1], [MISSING, 0, MISSING])
    assert report.imputed_ref == 1 + 3  # S2 at 300, everyone at 360


@pytest.mark.divergence(35)
@pytest.mark.parametrize(
    ("alt", "info"),
    [("<DEL>", "END=320"), ("<DEL>", "SVLEN=-70"), ("<CN0>", "END=320")],
    ids=["del_end", "del_svlen", "cn0"],
)
def test_symbolic_deletion_spans_to_its_end(
    tmp_path: Path, alt: str, info: str
) -> None:
    # Arrange
    sv = f"chr1\t250\t.\tA\t{alt}\t50\tPASS\t{info}\tGT:DP:GQ\t0/1:30:99\t0/0:30:99\t0/0:30:99"
    path = write_vcf(tmp_path / "sv.vcf", [sv, SITE_300])

    # Act
    genotypes, report = read_vcf([path], markers(), ["S1", "S2", "S3"], ids())

    # Assert
    np.testing.assert_array_equal(genotypes.calls[1], [MISSING, 0, 0])
    assert report.deletion_records == 1


@pytest.mark.parametrize(
    "record",
    [
        "chr1\t298\t.\tCAGT\tC\t50\tLowQual\t.\tGT:DP:GQ\t0/1:30:99\t0/0:30:99\t0/0:30:99",
        "chr1\t299\t.\tA\tAGGG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t0/0:30:99\t0/0:30:99",
        "chr1\t296\t.\tCA\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t0/0:30:99\t0/0:30:99",
    ],
    ids=["failed_filter", "insertion", "ends_before_site"],
)
def test_records_that_do_not_delete_the_site_leave_its_calls(
    tmp_path: Path, record: str
) -> None:
    # Arrange
    path = write_vcf(tmp_path / "harmless.vcf", [record, SITE_300])

    # Act
    genotypes, report = read_vcf([path], markers(), ["S1", "S2", "S3"], ids())

    # Assert
    np.testing.assert_array_equal(genotypes.calls[1], [0, 0, 0])
    assert report.deleted_calls == 0
    assert report.failed_filter == 0  # no annotation site at the record's POS


def test_haploid_deletion_carrier_is_missing_at_spanned_x_site(tmp_path: Path) -> None:
    # Arrange
    deletion = (
        "chrX\t48\t.\tGAT\tG\t50\tPASS\t.\tGT:DP:GQ\t1:30:99\t0/0:30:99\t0/0:30:99"
    )
    path = write_vcf(tmp_path / "x.vcf", [deletion, RECORDS[3]])

    # Act
    genotypes, _ = read_vcf([path], markers(), ["S1", "S2", "S3"], ids())

    # Assert
    np.testing.assert_array_equal(genotypes.calls[4], [MISSING, 1, 2])


@pytest.mark.divergence(35)
def test_gvcf_reference_block_inside_a_deletion_does_not_call_the_carrier(
    tmp_path: Path,
) -> None:
    # Arrange: GATK gVCFs emit reference blocks over the bases a deletion removes
    path = tmp_path / "carrier.g.vcf"
    path.write_text(
        single_sample_header("C")
        + "chr1\t298\t.\tCAGT\tC,<NON_REF>\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\n"
        + "chr1\t299\t.\tA\t<NON_REF>\t.\t.\tEND=350\tGT:DP:GQ\t0/0:30:99\n"
    )

    # Act
    genotypes, report = read_vcf([path], markers(), ["C"], (("F", "C"),))

    # Assert
    assert genotypes.calls[1, 0] == MISSING
    assert report.block_sites == 1
    assert report.deleted_calls == 1


@pytest.mark.divergence(35)
@pytest.mark.parametrize(
    "record",
    [
        # A removes 300 to 302; AC only 301 to 302; ACGTA inserts; TCGT changes 299
        (
            "chr1\t299\t.\tACGT\tA,AC,ACGTA,TCGT\t50\tPASS\t.\tGT:DP:GQ"
            "\t0/1:30:99\t2/3:30:99\t0/4:30:99"
        ),
        # S1 carries the deletion; S2 and S3 only the SNP allele
        (
            "chr1\t250\t.\tA\tT,<DEL>\t50\tPASS\tEND=320\tGT:DP:GQ"
            "\t0/2:30:99\t0/1:30:99\t1/1:30:99"
        ),
    ],
    ids=["sequence_alleles", "snp_and_symbolic"],
)
def test_only_carriers_of_an_allele_that_removes_the_site_are_missing(
    tmp_path: Path, record: str
) -> None:
    # Arrange
    path = write_vcf(tmp_path / "multi.vcf", [record, SITE_300])

    # Act
    genotypes, report = read_vcf([path], markers(), ["S1", "S2", "S3"], ids())

    # Assert
    np.testing.assert_array_equal(genotypes.calls[1], [MISSING, 0, 0])
    assert report.deleted_calls == 1


def test_deletion_call_failing_depth_or_quality_does_not_mask(tmp_path: Path) -> None:
    # Arrange: S1's deletion call is too shallow and too uncertain to use
    deletion = DELETION.replace("0/1:30:99", "0/1:2:3")
    path = write_vcf(tmp_path / "joint.vcf", [deletion, SITE_300])

    # Act
    genotypes, report = read_vcf([path], markers(), ["S1", "S2", "S3"], ids())

    # Assert
    np.testing.assert_array_equal(genotypes.calls[1], [0, 0, MISSING])
    assert report.deleted_calls == 1


def test_keep_filtered_uses_failing_deletion_records(tmp_path: Path) -> None:
    # Arrange
    deletion = DELETION.replace("PASS", "LowQual")
    path = write_vcf(tmp_path / "joint.vcf", [deletion, SITE_300])
    filters = VcfFilters(pass_only=False)

    # Act
    genotypes, _ = read_vcf([path], markers(), ["S1", "S2", "S3"], ids(), filters)

    # Assert
    np.testing.assert_array_equal(genotypes.calls[1], [MISSING, 0, MISSING])


WIDE_HEADER = vcf_header(
    ["S1", "S2", "S3"], contigs=(("chr1", 100_000), ("chrX", 100_000))
)
SPREAD_SITES = (1_000, 12_500, 30_000, 30_500)
"""Sites near the record at 2,000; between windows; at and near the record at 30,000."""
SPREAD_RECORDS = [
    # S1 is called, S2 is a no-call, S3 fails --min-dp
    "chr1\t2000\t.\tT\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t./.:.:.\t0/0:5:99",
    "chr1\t30000\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t0/1:30:99\t0/1:30:99",
]


def spread_markers() -> Markers:
    n = len(SPREAD_SITES) + 1
    return make_markers(
        {
            "id": [f"1:{p}:A:G" for p in SPREAD_SITES] + ["X:50:A:G"],
            "chrom": ["1"] * (n - 1) + ["X"],
            "pos": [*SPREAD_SITES, 50],
            "ref": ["A"] * n,
            "alt": ["G"] * n,
            "allele_a": ["A"] * n,
            "allele_b": ["G"] * n,
        }
    )


def read_spread(
    tmp_path: Path, absent: AbsentFill | None
) -> tuple[Genotypes, VcfReport]:
    path = tmp_path / "joint.vcf"
    path.write_text(WIDE_HEADER + "\n".join(SPREAD_RECORDS) + "\n")
    return read_vcf([path], spread_markers(), ["S1", "S2", "S3"], ids(), absent=absent)


def test_absent_calls_are_filled_only_near_the_samples_own_usable_calls(
    tmp_path: Path,
) -> None:
    # Arrange
    absent = AbsentFill(window=10_000)

    # Act
    genotypes, report = read_spread(tmp_path, absent)

    # Assert
    m = MISSING
    np.testing.assert_array_equal(
        genotypes.calls,
        [
            [0, m, m],  # 1 kb from S1's call; S2 no-call, S3 too shallow there
            [m, m, m],  # over 10 kb from every record
            [1, 1, 1],
            [0, 0, 0],  # 500 bp from everyone's call
            [m, m, m],  # no records on X
        ],
    )
    assert report.imputed_ref_per_sample == {"S1": 2, "S2": 1, "S3": 1}
    assert report.imputed_ref == 4


def test_a_smaller_window_fills_fewer_absent_calls(tmp_path: Path) -> None:
    # Arrange
    absent = AbsentFill(window=100)

    # Act
    genotypes, report = read_spread(tmp_path, absent)

    # Assert
    np.testing.assert_array_equal(genotypes.calls[0], [MISSING] * 3)
    assert report.imputed_ref_per_sample == {"S1": 0, "S2": 0, "S3": 0}


def test_absent_calls_are_filled_only_inside_a_callable_bed(tmp_path: Path) -> None:
    # Arrange: chr1 1-15,000 and X 1-1,000 callable for everyone
    bed = tmp_path / "callable.bed"
    bed.write_text("chr1\t0\t15000\nchrX\t0\t1000\n")
    absent = AbsentFill(beds={"S1": bed, "S2": bed, "S3": bed})

    # Act
    genotypes, report = read_spread(tmp_path, absent)

    # Assert
    m = MISSING
    np.testing.assert_array_equal(
        genotypes.calls,
        [
            [0, 0, 0],  # inside the BED, whatever the records say nearby
            [0, 0, 0],  # inside the BED, far from any record
            [1, 1, 1],
            [m, m, m],  # next to a record, but outside the BED
            [m, m, m],  # in the BED, but the file has no records on X
        ],
    )
    assert report.imputed_ref == 6


def test_samples_without_a_bed_fall_back_to_the_window(tmp_path: Path) -> None:
    # Arrange: only S2 has a BED, callable 20,001-31,000
    bed = tmp_path / "S2.bed.gz"
    bed.write_bytes(gzip.compress(b"track name=S2\n1\t20000\t31000\tCALLABLE\n"))
    absent = AbsentFill(window=10_000, beds={"S2": bed})

    # Act
    genotypes, report = read_spread(tmp_path, absent)

    # Assert
    m = MISSING
    np.testing.assert_array_equal(genotypes.calls[0], [0, m, m])
    np.testing.assert_array_equal(genotypes.calls[1], [m, m, m])
    np.testing.assert_array_equal(genotypes.calls[3], [0, 0, 0])
    assert report.imputed_ref_per_sample == {"S1": 2, "S2": 1, "S3": 1}


def test_bed_for_a_sample_not_being_read_is_an_error(tmp_path: Path) -> None:
    # Arrange
    bed = tmp_path / "callable.bed"
    bed.write_text("chr1\t0\t15000\n")
    absent = AbsentFill(beds={"S9": bed})

    # Act / Assert
    with pytest.raises(InputError, match="S9"):
        read_spread(tmp_path, absent)


@pytest.mark.parametrize(("absent", "flagged"), [(AbsentFill(), True), (None, False)])
def test_files_with_over_100_samples_are_flagged_only_when_filling(
    tmp_path: Path, absent: AbsentFill | None, flagged: bool
) -> None:
    # Arrange
    samples = [f"S{i}" for i in range(1, 102)]
    calls = "\t".join(["0/1:30:99"] * len(samples))
    path = tmp_path / "cohort.vcf"
    path.write_text(
        vcf_header(samples) + f"chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t{calls}\n"
    )

    # Act
    _, report = read_vcf([path], markers(), ["S1"], (("F", "S1"),), absent=absent)

    # Assert
    assert report.cohort_files == ([str(path)] if flagged else [])


def write_records(path: Path, records: Sequence[str]) -> Path:
    path.write_text(HEADER + "\n".join(records) + "\n")
    return path


SITE_300_CALL = (
    "chr1\t300\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t0/1:30:99\t0/1:30:99"
)


@pytest.mark.parametrize(
    "parts",
    [
        pytest.param((RECORDS[:3], RECORDS[3:]), id="by-chromosome"),
        pytest.param((RECORDS[:2], RECORDS[2:]), id="blocks-of-chr1"),
    ],
)
def test_files_with_disjoint_records_give_the_calls_of_one_file(
    tmp_path: Path, vcf_path: Path, parts: tuple[list[str], list[str]]
) -> None:
    # Arrange
    split = [
        write_records(tmp_path / f"part{i}.vcf", part) for i, part in enumerate(parts)
    ]
    combined, _ = read_vcf([vcf_path], markers(), ["S1", "S2", "S3"], ids())

    # Act
    genotypes, _ = read_vcf(split, markers(), ["S1", "S2", "S3"], ids())

    # Assert
    np.testing.assert_array_equal(genotypes.calls, combined.calls)


def test_sample_with_records_at_a_site_in_two_files_is_an_error(
    tmp_path: Path, vcf_path: Path
) -> None:
    # Arrange
    second = write_records(tmp_path / "second.vcf", RECORDS[:1])

    # Act
    with pytest.raises(InputError) as error:
        read_vcf([vcf_path, second], markers(), ["S2"], (("F", "S2"),))

    # Assert
    message = str(error.value)
    assert f"sample S2 has records at 1:100 in both {vcf_path} and {second}" in message


def test_reference_block_over_a_site_another_file_called_is_an_error(
    tmp_path: Path,
) -> None:
    # Arrange
    calls = write_records(tmp_path / "calls.vcf", [SITE_300_CALL])
    block = write_records(tmp_path / "block.vcf", RECORDS[1:2])

    # Act
    with pytest.raises(InputError) as error:
        read_vcf([calls, block], markers(), ["S1", "S2", "S3"], ids())

    # Assert
    assert f"sample S1 has records at 1:300 in both {calls} and {block}" in str(
        error.value
    )


def test_unrequested_sample_at_a_site_in_two_files_is_allowed(tmp_path: Path) -> None:
    # Arrange
    record = "chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t1/1:30:99\n"
    paths = []
    for sample in ("S1", "S2"):
        path = tmp_path / f"{sample}.vcf"
        path.write_text(vcf_header([sample, "S9"]) + record)
        paths.append(path)

    # Act
    genotypes, _ = read_vcf(paths, markers(), ["S1", "S2"], (("F", "S1"), ("F", "S2")))

    # Assert
    assert genotypes.calls[0].tolist() == [1, 1]


def test_unique_files_drop_repeats_of_one_file(tmp_path: Path) -> None:
    # Arrange
    real = tmp_path / "family.vcf"
    real.write_text("")
    (tmp_path / "sub").mkdir()
    link = tmp_path / "link.vcf"
    link.symlink_to(real)
    dotted = tmp_path / "sub" / ".." / "family.vcf"
    other = tmp_path / "other.vcf"
    other.write_text("")

    # Act
    kept, repeats = vcf_io.unique_files([real, link, other, dotted])

    # Assert
    assert kept == [real, other]
    assert repeats == [(link, real), (dotted, real)]


MIN_DP_LINE = '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum depth">'


def read_one_record(tmp_path: Path, header: str, record: str) -> np.ndarray:
    path = tmp_path / "sample.g.vcf"
    path.write_text(header + record + "\n")
    genotypes, _ = read_vcf([path], markers(), ["S1", "S2", "S3"], ids())
    return genotypes.calls[1]


@pytest.mark.divergence(42)
def test_deepvariant_block_without_dp_is_filtered_on_min_dp(tmp_path: Path) -> None:
    # Arrange: DeepVariant declares DP for variant records but blocks carry MIN_DP
    header = vcf_header(["S1", "S2", "S3"], extra=(*GVCF_LINES, MIN_DP_LINE))
    block = "chr1\t150\t.\tA\t<*>\t0\t.\tEND=350\tGT:GQ:MIN_DP\t0/0:30:9\t0/0:30:10\t0/0:30:."

    # Act
    calls = read_one_record(tmp_path, header, block)

    # Assert: below --min-dp and a missing MIN_DP are both missing calls
    np.testing.assert_array_equal(calls, [MISSING, 0, MISSING])


def test_min_dp_alone_in_the_header_keeps_the_depth_test(tmp_path: Path) -> None:
    # Arrange
    header = "\n".join(
        line for line in HEADER.splitlines() if "ID=DP" not in line
    ).replace("##FORMAT=<ID=GQ", MIN_DP_LINE + "\n##FORMAT=<ID=GQ")
    block = "chr1\t150\t.\tA\t<*>\t0\t.\tEND=350\tGT:GQ:MIN_DP\t0/0:30:9\t0/0:30:10\t0/0:30:40"

    # Act
    calls = read_one_record(tmp_path, header + "\n", block)

    # Assert
    np.testing.assert_array_equal(calls, [MISSING, 0, 0])


def test_gatk_block_with_dp_and_min_dp_is_filtered_on_dp(tmp_path: Path) -> None:
    # Arrange
    header = vcf_header(["S1", "S2", "S3"], extra=(*GVCF_LINES, MIN_DP_LINE))
    block = (
        "chr1\t150\t.\tA\t<NON_REF>\t.\t.\tEND=350\tGT:DP:GQ:MIN_DP"
        "\t0/0:20:30:5\t0/0:5:30:20\t0/0:10:30:10"
    )

    # Act
    calls = read_one_record(tmp_path, header, block)

    # Assert: DP decides, whatever MIN_DP says
    np.testing.assert_array_equal(calls, [0, MISSING, 0])


def test_merged_block_uses_min_dp_for_samples_without_dp(tmp_path: Path) -> None:
    # Arrange: as from `bcftools merge -g`, S1 has DP, S2 only MIN_DP, S3 neither
    header = vcf_header(["S1", "S2", "S3"], extra=(*GVCF_LINES, MIN_DP_LINE))
    block = (
        "chr1\t150\t.\tA\t<NON_REF>\t.\t.\tEND=350\tGT:DP:GQ:MIN_DP"
        "\t0/0:20:30:.\t0/0:.:30:20\t0/0:.:30:."
    )

    # Act
    calls = read_one_record(tmp_path, header, block)

    # Assert
    np.testing.assert_array_equal(calls, [0, 0, MISSING])


GRCH37_CONTIGS = (("chr1", 249_250_621), ("chrX", 155_270_560))
GRCH38_CONTIGS = (("chr1", 248_956_422), ("chrX", 156_040_895))


def write_with_contigs(path: Path, contigs: tuple[tuple[str, int], ...]) -> Path:
    path.write_text(
        vcf_header(["S1", "S2", "S3"], contigs, GVCF_LINES) + "\n".join(RECORDS) + "\n"
    )
    return path


@pytest.mark.parametrize("build", ["GRCh38", "hg38", "GRCh38.p14"])
def test_vcf_on_another_build_than_the_annotation_is_an_error(
    tmp_path: Path, build: str
) -> None:
    # Arrange
    path = write_with_contigs(tmp_path / "grch37.vcf", GRCH37_CONTIGS)

    # Act / Assert
    with pytest.raises(InputError, match=r"grch37\.vcf.*GRCh37.*GRCh38"):
        read_vcf([path], markers(), ["S1", "S2", "S3"], ids(), build=build)


def test_each_file_is_opened_once_to_check_its_build_and_read_it(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange: a stream such as <(bcftools view ...) can only be opened once
    path = write_with_contigs(tmp_path / "grch38.vcf", GRCH38_CONTIGS)
    opened: list[str] = []

    def counting_vcf(name: str, *args: object, **kwargs: object) -> VCF:
        opened.append(name)
        return VCF(name, *args, **kwargs)

    monkeypatch.setattr(vcf_io, "VCF", counting_vcf)

    # Act
    genotypes, _ = read_vcf(
        [path], markers(), ["S1", "S2", "S3"], ids(), build="GRCh38"
    )

    # Assert
    assert opened == [str(path)]
    assert genotypes.calls[0].tolist() == [1, 0, 2]


@pytest.mark.parametrize(
    ("contigs", "build", "unknown"),
    [
        (GRCH38_CONTIGS, "GRCh38", False),
        (GRCH37_CONTIGS, "GRCh37", False),
        ((("chr1", 1000), ("chrX", 1000)), "GRCh38", True),
        ((), "GRCh38", True),
        (GRCH37_CONTIGS, None, False),
        (GRCH37_CONTIGS, "T2T-CHM13", False),
    ],
    ids=["grch38", "grch37", "test_lengths", "no_contigs", "no_build", "other_build"],
)
def test_files_whose_build_cannot_be_told_are_read_and_noted(
    tmp_path: Path,
    contigs: tuple[tuple[str, int], ...],
    build: str | None,
    unknown: bool,
) -> None:
    # Arrange
    path = write_with_contigs(tmp_path / "family.vcf", contigs)

    # Act
    genotypes, report = read_vcf(
        [path], markers(), ["S1", "S2", "S3"], ids(), build=build
    )

    # Assert
    assert genotypes.calls[0].tolist() == [1, 0, 2]
    assert report.unknown_build_files == ([str(path)] if unknown else [])


def test_lowercase_ref_and_alt_match_the_annotation(tmp_path: Path) -> None:
    # Arrange: soft-masked references give lowercase bases
    record = (
        "chr1\t100\t.\tg\ta\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t1/1:30:99\t0/0:30:99"
    )
    path = write_vcf(tmp_path / "soft_masked.vcf", [record])

    # Act
    genotypes, report = read_vcf([path], markers(), ["S1", "S2", "S3"], ids())

    # Assert
    assert report.ref_mismatch == 0
    assert report.sites_called == 1
    assert genotypes.calls[0].tolist() == [1, 0, 2]


@pytest.mark.parametrize(
    ("called", "other", "mismatched", "compared", "fraction"),
    [(97, 1, 2, 100, 0.02), (100, 0, 0, 100, 0.0), (0, 0, 0, 0, 0.0),
     (0, 0, 3, 3, 1.0)],
)  # fmt: skip
def test_ref_mismatch_fraction_is_of_snp_records_compared(
    called: int, other: int, mismatched: int, compared: int, fraction: float
) -> None:
    # Arrange
    report = VcfReport(
        sites_called=called, other_allele_records=other, ref_mismatch=mismatched
    )

    # Act
    counts = vcf_io.ref_counts(report)

    # Assert
    assert counts.compared == compared
    assert counts.fraction == pytest.approx(fraction)


def test_ref_mismatches_above_the_limit_stop_with_the_counts() -> None:
    # Arrange
    report = VcfReport(sites_called=980, ref_mismatch=20)

    # Act / Assert
    with pytest.raises(InputError, match=r"20 of 1000 .*2\.0%.*--max-ref-mismatch"):
        vcf_io.check_ref_mismatch(report, vcf_io.MAX_REF_MISMATCH)
    vcf_io.check_ref_mismatch(report, 0.02)
    vcf_io.check_ref_mismatch(VcfReport(), 0.0)


def test_too_few_records_compared_only_warn() -> None:
    # Arrange
    report = VcfReport(sites_called=98, ref_mismatch=2)

    # Act / Assert
    with pytest.warns(vcf_io.RefMismatchWarning, match=r"2 of 100"):
        vcf_io.check_ref_mismatch(report, vcf_io.MAX_REF_MISMATCH)


def many_sites(n: int) -> Markers:
    pos = [100 * (i + 1) for i in range(n)]
    return make_markers(
        {
            "id": [f"1:{p}:G:A" for p in pos],
            "chrom": ["1"] * n,
            "pos": pos,
            "ref": ["G"] * n,
            "alt": ["A"] * n,
            "allele_a": ["A"] * n,
            "allele_b": ["G"] * n,
        }
    )


@pytest.mark.divergence(43)
def test_a_file_stops_once_its_mismatches_pass_the_limit(tmp_path: Path) -> None:
    # Arrange: mismatches first, then enough matches that the whole file would pass
    bad, good = vcf_io.MIN_REF_COMPARED, vcf_io.MIN_REF_COMPARED + 100
    calls = "GT:DP:GQ\t0/1:30:99\t0/0:30:99\t0/0:30:99"
    lines = [
        f"chr1\t{100 * (i + 1)}\t.\t{'C' if i < bad else 'G'}\tA\t50\tPASS\t.\t{calls}"
        for i in range(bad + good)
    ]
    path = write_vcf(tmp_path / "wrong_build.vcf", lines)
    filters = VcfFilters(max_ref_mismatch=0.5)

    # Act / Assert
    message = rf"wrong_build\.vcf.*{bad} of {bad} "
    with pytest.raises(InputError, match=message):
        read_vcf([path], many_sites(bad + good), ["S1"], (("F", "S1"),), filters)


GVCF_BLOCK = "chr1\t150\t.\tA\t<NON_REF>\t.\t.\tEND=350\tGT:DP:GQ\t0/0:30:99"
GVCF_VARIANT = "chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99"


def gvcf_header(declaration: str) -> str:
    return vcf_header(["S1"], extra=(*GVCF_LINES, declaration))


@pytest.mark.parametrize(
    "declaration",
    [
        '##ALT=<ID=NON_REF,Description="Any non-reference allele">',
        "##GVCFBlock0-1=minGQ=0(inclusive),maxGQ=1(exclusive)",
        '##ALT=<ID=*,Description="Represents allele(s) other than observed.">',
    ],
)
def test_absent_as_ref_runs_on_a_joint_vcf_with_gvcf_header_lines(
    tmp_path: Path, declaration: str
) -> None:
    # Arrange: GATK joint calls and `bcftools call` keep these lines with no blocks
    path = tmp_path / "S1.vcf"
    path.write_text(gvcf_header(declaration) + GVCF_VARIANT + "\n")

    # Act
    genotypes, _ = read_vcf(
        [path], markers(), ["S1"], (("F", "S1"),), absent=AbsentFill()
    )

    # Assert
    assert genotypes.calls[0, 0] == 1


def test_absent_as_ref_stops_on_a_gvcf_found_from_its_records(tmp_path: Path) -> None:
    # Arrange: no gVCF line in the header, but a record has a <NON_REF> ALT
    path = tmp_path / "S1.g.vcf"
    path.write_text(single_sample_header("S1") + GVCF_BLOCK + "\n")

    # Act
    with pytest.raises(InputError) as stop:
        read_vcf([path], markers(), ["S1"], (("F", "S1"),), absent=AbsentFill())

    # Assert
    assert str(path) in str(stop.value)
    assert "cannot be filled as reference" in str(stop.value)


def test_absent_as_ref_stops_on_a_reference_block_with_alt_dot(
    tmp_path: Path,
) -> None:
    # Arrange: Strelka2 and `bcftools view -a` write blocks as ALT `.` with END
    path = tmp_path / "S1.genome.vcf"
    block = "chr1\t150\t.\tA\t.\t.\tPASS\tEND=350\tGT:DP:GQ\t0/0:30:99"
    path.write_text(gvcf_header("##source=strelka2") + block + "\n")

    # Act
    with pytest.raises(InputError) as stop:
        read_vcf([path], markers(), ["S1"], (("F", "S1"),), absent=AbsentFill())

    # Assert
    assert "reference block with INFO/END" in str(stop.value)


def test_absent_as_ref_ignores_gvcf_records_off_the_annotation(
    tmp_path: Path,
) -> None:
    # Arrange: an indexed copy would never read chrM, so the plain file must not stop
    path = tmp_path / "S1.vcf"
    path.write_text(
        vcf_header(["S1"], contigs=(("chr1", 100_000), ("chrM", 16_569)))
        + GVCF_VARIANT
        + "\nchrM\t1\t.\tG\t<NON_REF>\t.\t.\tEND=500\tGT:DP:GQ\t0/0:30:99\n"
    )

    # Act
    genotypes, _ = read_vcf(
        [path], markers(), ["S1"], (("F", "S1"),), absent=AbsentFill()
    )

    # Assert
    assert genotypes.calls[0, 0] == 1


def test_a_gvcf_reads_without_absent_as_ref(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "S1.g.vcf"
    path.write_text(
        gvcf_header('##ALT=<ID=NON_REF,Description="Any">') + GVCF_BLOCK + "\n"
    )

    # Act
    genotypes, report = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert
    assert genotypes.calls[1, 0] == 0
    assert report.block_sites == 1


def test_absent_as_ref_runs_on_bcftools_all_sites_records(tmp_path: Path) -> None:
    # Arrange: `bcftools call -m` writes a homozygous reference site with ALT `.`
    path = tmp_path / "S1.vcf"
    path.write_text(
        gvcf_header(
            '##ALT=<ID=*,Description="Represents allele(s) other than observed.">'
        )
        + "chr1\t100\t.\tG\t.\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:99\n"
    )

    # Act
    genotypes, _ = read_vcf(
        [path], markers(), ["S1"], (("F", "S1"),), absent=AbsentFill()
    )

    # Assert
    assert genotypes.calls[0, 0] == 2


def test_absent_as_ref_still_runs_on_a_variant_only_vcf_with_a_star_allele(
    tmp_path: Path,
) -> None:
    # Arrange: a lone `*` ALT is a spanning deletion, not a gVCF marker
    path = tmp_path / "S1.vcf"
    path.write_text(
        single_sample_header("S1")
        + "chr1\t100\t.\tG\tA,*\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\n"
    )

    # Act
    genotypes, _ = read_vcf(
        [path], markers(), ["S1"], (("F", "S1"),), absent=AbsentFill()
    )

    # Assert
    assert genotypes.calls[0, 0] == 1


SAMPLE_CALLS = "GT:DP:GQ\t0/1:30:99\t1/1:30:99\t0/0:30:99"
SHALLOW_S2 = "GT:DP:GQ\t0/1:30:99\t1/1:5:99\t0/0:30:99"
HOM_REF = "GT:DP:GQ\t0/0:30:99\t0/0:30:99\t0/0:30:99"


def read_records(tmp_path: Path, records: list[str]) -> tuple[np.ndarray, VcfReport]:
    """Read the three-sample VCF of `records`: the calls and the report."""
    path = write_vcf(tmp_path / "records.vcf", records)
    genotypes, report = read_vcf([path], markers(), ["S1", "S2", "S3"], ids())
    return genotypes.calls, report


@pytest.mark.divergence(22)
def test_chromosome_x_records_are_kept(tmp_path: Path) -> None:
    # Arrange
    record = f"chrX\t50\t.\tT\tC\t50\tPASS\t.\t{SAMPLE_CALLS}"

    # Act
    calls, _ = read_records(tmp_path, [record])

    # Assert
    assert calls[4].tolist() == [1, 0, 2]


@pytest.mark.divergence(23)
def test_sites_are_matched_by_position_not_by_the_id_column(tmp_path: Path) -> None:
    # Arrange: the ID column names the annotation SNP at 300, not the one at 100
    record = f"chr1\t100\t1:300:C:T\tG\tA\t50\tPASS\t.\t{SAMPLE_CALLS}"

    # Act
    calls, _ = read_records(tmp_path, [record])

    # Assert
    assert calls[0].tolist() == [1, 0, 2]
    assert calls[1].tolist() == [MISSING] * 3


@pytest.mark.divergence(24)
def test_a_sample_failing_a_filter_is_missing_alone(tmp_path: Path) -> None:
    # Arrange: S2 is too shallow, S1 and S3 pass
    record = f"chr1\t100\t.\tG\tA\t50\tPASS\t.\t{SHALLOW_S2}"

    # Act
    calls, report = read_records(tmp_path, [record])

    # Assert
    assert calls[0].tolist() == [1, MISSING, 2]
    assert report.failed_calls == 1


@pytest.mark.divergence(39)
def test_a_record_failing_filter_is_unused_but_refcall_is_a_valid_call(
    tmp_path: Path,
) -> None:
    # Arrange: a LowQual SNP at 100 and a DeepVariant RefCall at 400
    low_qual = f"chr1\t100\t.\tG\tA\t50\tLowQual\t.\t{SAMPLE_CALLS}"
    ref_call = f"chr1\t400\t.\tC\tT\t0\tRefCall\t.\t{HOM_REF}"

    # Act
    calls, report = read_records(tmp_path, [low_qual, ref_call])

    # Assert
    assert calls[0].tolist() == [MISSING] * 3
    assert calls[2].tolist() == [0, 0, 0]
    assert report.failed_filter == 1


@pytest.mark.divergence(21)
@pytest.mark.divergence(40)
def test_info_quality_fields_do_not_filter_a_call(tmp_path: Path) -> None:
    # Arrange: INFO text with INDEL and values that fail r997's thresholds, on an SNV
    info = "INDEL;DP=26;DP4=0,0,1,1;MQ=5;FQ=0;PV4=0,0,0,0"
    record = f"chr1\t100\t.\tG\tA\t50\tPASS\t{info}\t{SAMPLE_CALLS}"

    # Act
    calls, report = read_records(tmp_path, [record])

    # Assert
    assert calls[0].tolist() == [1, 0, 2]
    assert report.failed_calls == 0


@pytest.mark.divergence(41)
def test_gvcf_blocks_call_reference_and_non_ref_alt_records_are_read(
    tmp_path: Path,
) -> None:
    # Arrange: a variant record with a <NON_REF> ALT, then a block over 300
    variant = f"chr1\t100\t.\tG\tA,<NON_REF>\t50\t.\t.\t{SAMPLE_CALLS}"
    block = f"chr1\t150\t.\tA\t<NON_REF>\t.\t.\tEND=350\t{HOM_REF}"

    # Act
    calls, report = read_records(tmp_path, [variant, block])

    # Assert
    assert calls[0].tolist() == [1, 0, 2]
    assert calls[1].tolist() == [0, 0, 0]  # site 300, inside the block
    assert calls[3].tolist() == [MISSING] * 3  # site 360, past the block
    assert report.block_sites == 1


@pytest.mark.divergence(43)
def test_a_record_with_ref_and_alt_swapped_from_the_annotation_is_not_called(
    tmp_path: Path,
) -> None:
    # Arrange: the annotation has REF G and ALT A at 100
    swapped = f"chr1\t100\t.\tA\tG\t50\tPASS\t.\t{SAMPLE_CALLS}"

    # Act
    calls, report = read_records(tmp_path, [swapped])

    # Assert
    assert calls[0].tolist() == [MISSING] * 3
    assert report.ref_mismatch == 1


@pytest.mark.divergence(20)
def test_each_site_is_recoded_from_its_own_alleles(tmp_path: Path) -> None:
    # Arrange: site 100 is G>A; the record at 300 carries G and A, which would
    # match a table left over from site 100, but site 300 is C>T
    first = f"chr1\t100\t.\tG\tA\t50\tPASS\t.\t{SAMPLE_CALLS}"
    stale = f"chr1\t300\t.\tG\tA\t50\tPASS\t.\t{SAMPLE_CALLS}"

    # Act
    calls, report = read_records(tmp_path, [first, stale])

    # Assert
    assert calls[0].tolist() == [1, 0, 2]
    assert calls[1].tolist() == [MISSING] * 3
    assert report.ref_mismatch == 1


def test_annotation_without_ref_alleles_is_rejected_for_vcf_input(
    vcf_path: Path,
) -> None:
    # Arrange
    array_markers = make_markers(
        {
            "id": ["rs1"],
            "chrom": ["1"],
            "pos": [100],
            "ref": [None],
            "alt": [None],
            "allele_a": ["A"],
            "allele_b": ["G"],
        }
    )

    # Act / Assert
    with pytest.raises(InputError, match="--finalreport"):
        read_vcf([vcf_path], array_markers, ["S1"], (("F", "S1"),))


def test_annotation_with_some_missing_ref_alleles_is_rejected_with_a_count(
    vcf_path: Path,
) -> None:
    # Arrange
    partial = make_markers(
        {
            "id": ["rs1", "rs2", "rs3"],
            "chrom": ["1", "1", "1"],
            "pos": [100, 200, 300],
            "ref": ["G", None, None],
            "alt": ["A", None, None],
            "allele_a": ["A", "A", "A"],
            "allele_b": ["G", "G", "G"],
        }
    )

    # Act / Assert
    with pytest.raises(InputError, match="2 of 3 annotation markers"):
        read_vcf([vcf_path], partial, ["S1"], (("F", "S1"),))


@pytest.mark.divergence(43)
def test_single_base_record_with_no_alt_and_a_wrong_ref_is_not_called(
    tmp_path: Path,
) -> None:
    # Arrange: the site at 100 has REF G; the all-sites record says REF T
    path = tmp_path / "S1.vcf"
    path.write_text(
        single_sample_header("S1")
        + "chr1\t100\t.\tT\t.\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:99\n"
    )

    # Act
    genotypes, report = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert
    assert genotypes.calls[0, 0] == MISSING
    assert report.ref_mismatch == 1


def test_single_base_record_with_no_alt_and_a_matching_ref_is_called_reference(
    tmp_path: Path,
) -> None:
    # Arrange: lowercase REF, as from a soft-masked reference, still matches
    path = tmp_path / "S1.vcf"
    path.write_text(
        single_sample_header("S1")
        + "chr1\t100\t.\tg\t.\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:99\n"
    )

    # Act
    genotypes, report = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert
    assert genotypes.calls[0, 0] == 2
    assert report.ref_mismatch == 0


def test_reference_block_with_a_wrong_ref_base_is_still_called(tmp_path: Path) -> None:
    # Arrange: a block's REF is only its first base, so it is not compared
    path = tmp_path / "S1.vcf"
    path.write_text(
        single_sample_header("S1")
        + "chr1\t90\t.\tT\t.\t.\tPASS\tEND=110\tGT:DP:GQ\t0/0:30:99\n"
    )

    # Act
    genotypes, report = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert
    assert genotypes.calls[0, 0] == 2
    assert report.ref_mismatch == 0


def write_indexed(path: Path, records: list[str], samples: Sequence[str]) -> Path:
    """Write a bgzipped VCF and its tabix index next to it."""
    plain = path.with_suffix("")
    plain.write_text(vcf_header(samples, extra=GVCF_LINES) + "\n".join(records) + "\n")
    subprocess.run(["bgzip", "-f", str(plain)], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", str(path)], check=True)
    return path


def set_mtimes(path: Path, file_ns: int, index_ns: int) -> None:
    os.utime(path, ns=(file_ns, file_ns))
    os.utime(f"{path}.tbi", ns=(index_ns, index_ns))


needs_htslib = pytest.mark.skipif(
    shutil.which("bgzip") is None or shutil.which("tabix") is None,
    reason="bgzip and tabix are needed to index a VCF",
)
SECOND = 1_000_000_000


def rewritten_vcf(tmp_path: Path, name: str, samples: list[str]) -> Path:
    """An indexed file whose content was then replaced, keeping the old index.

    The old content has many chrM records before chr1, so the old index points the
    chr1 fetch to the wrong place in the new, shorter file.
    """
    contigs = "##contig=<ID=chrM,length=100000>\n"
    columns = "\t".join("0/1:30:99" for _ in samples)
    old = [
        f"chrM\t{i}\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t{columns}" for i in range(1, 3000)
    ]
    old.append(f"chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t{columns}")
    path = tmp_path / name
    plain = path.with_suffix("")
    header = vcf_header(samples, extra=GVCF_LINES).replace(
        "##FORMAT=<ID=GT", contigs + "##FORMAT=<ID=GT", 1
    )
    plain.write_text(header + "\n".join(old) + "\n")
    subprocess.run(["bgzip", "-f", str(plain)], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", str(path)], check=True)
    hom = "\t".join("1/1:30:99" for _ in samples)
    plain.write_text(header + f"chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t{hom}\n")
    subprocess.run(["bgzip", "-f", str(plain)], check=True)
    now = path.stat().st_mtime_ns
    set_mtimes(path, now, now - 10 * SECOND)
    return path


@needs_htslib
def test_a_rewritten_multi_sample_vcf_with_its_old_index_stops_the_run(
    tmp_path: Path,
) -> None:
    # Arrange
    path = rewritten_vcf(tmp_path, "family.vcf.gz", ["S1", "S2"])

    # Act
    with pytest.raises(InputError) as stop:
        read_vcf([path], markers(), ["S1", "S2"], (("F", "S1"), ("F", "S2")))

    # Assert
    assert "family.vcf.gz" in str(stop.value)
    assert "Index the file again" in str(stop.value)


@needs_htslib
def test_a_rewritten_per_person_vcf_stops_the_run_even_when_another_is_fine(
    tmp_path: Path,
) -> None:
    # Arrange: S2 has a correct index, S1 has an old one
    stale = rewritten_vcf(tmp_path, "S1.vcf.gz", ["S1"])
    good = write_indexed(
        tmp_path / "S2.vcf.gz",
        ["chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:99"],
        ["S2"],
    )

    # Act
    with pytest.raises(InputError) as stop:
        read_vcf([good, stale], markers(), ["S1", "S2"], (("F", "S1"), ("F", "S2")))

    # Assert
    assert "S1.vcf.gz" in str(stop.value)


@needs_htslib
@pytest.mark.parametrize("index_offset_s", [0, 5], ids=["same_time", "newer_index"])
def test_a_correct_index_with_the_same_or_a_newer_time_does_not_stop_the_run(
    tmp_path: Path, index_offset_s: int
) -> None:
    # Arrange
    path = write_indexed(
        tmp_path / "S1.vcf.gz",
        ["chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:99"],
        ["S1"],
    )
    now = path.stat().st_mtime_ns
    set_mtimes(path, now, now + index_offset_s * SECOND)

    # Act
    genotypes, _ = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert
    assert genotypes.calls[0, 0] == 0


class FailingVcf:
    seqnames = ("chr1",)

    def __call__(self, region: str) -> list[str]:
        raise OSError("bad index")


def test_a_failed_indexed_read_is_reported_as_a_failed_read_of_the_file(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Arrange
    monkeypatch.setattr(vcf_io, "is_indexed", lambda path: True)
    monkeypatch.setattr(vcf_io, "check_index_gives_first_record", lambda v, p: None)
    monkeypatch.setattr(vcf_io, "loaded_index", lambda path: None)

    # Act
    with pytest.raises(InputError) as stop:
        list(vcf_io.records(FailingVcf(), Path("x.vcf.gz"), {"1"}))  # type: ignore[arg-type]

    # Assert
    assert "x.vcf.gz" in str(stop.value)
    assert "reading chr1 failed (bad index)" in str(stop.value)
    assert "A wrong index can be the cause" in str(stop.value)


def stale_tbi_fresh_csi(tmp_path: Path) -> Path:
    """A file with a correct `.csi` index beside an older, wrong `.tbi`."""
    path = write_indexed(
        tmp_path / "S1.vcf.gz",
        ["chrX\t50\t.\tT\tC\t50\tPASS\t.\tGT:DP:GQ\t1:30:99"],
        ["S1"],
    )
    old = f"{path}.tbi"
    shutil.copy(old, tmp_path / "keep.tbi")
    other = write_indexed(
        tmp_path / "other.vcf.gz",
        ["chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:99"],
        ["S1"],
    )
    shutil.copy(f"{other}.tbi", old)  # a wrong .tbi: it lists chr1 only
    subprocess.run(["tabix", "-f", "-C", "-p", "vcf", str(path)], check=True)
    now = path.stat().st_mtime_ns
    os.utime(old, ns=(now - 10 * SECOND, now - 10 * SECOND))
    return path


@needs_htslib
def test_a_fresh_csi_beside_an_old_tbi_gives_no_warning_and_is_read(
    tmp_path: Path,
) -> None:
    # Arrange
    path = stale_tbi_fresh_csi(tmp_path)

    # Act
    with warnings.catch_warnings():
        warnings.simplefilter("error", LinkdatagenWarning)
        genotypes, _ = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert: the chrX record is found through the .csi
    assert genotypes.calls[4, 0] == 0


@needs_htslib
def test_an_index_older_than_its_file_warns_before_any_file_is_read(
    tmp_path: Path,
) -> None:
    # Arrange: the first file stops the run, the second has a correct, older index
    stale = rewritten_vcf(tmp_path, "S1.vcf.gz", ["S1"])
    older = write_indexed(
        tmp_path / "S2.vcf.gz",
        ["chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:99"],
        ["S2"],
    )
    now = older.stat().st_mtime_ns
    set_mtimes(older, now, now - 5 * SECOND)

    # Act
    with (
        pytest.warns(LinkdatagenWarning, match=r"S2.vcf.gz: its index S2.vcf.gz.tbi"),
        pytest.raises(InputError),
    ):
        read_vcf([stale, older], markers(), ["S1", "S2"], (("F", "S1"), ("F", "S2")))

    # Assert: the warning for the second file came although the first file stopped


@needs_htslib
def test_a_correct_but_older_index_still_reads_the_file(tmp_path: Path) -> None:
    # Arrange
    path = write_indexed(
        tmp_path / "S1.vcf.gz",
        ["chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:99"],
        ["S1"],
    )
    now = path.stat().st_mtime_ns
    set_mtimes(path, now, now - 5 * SECOND)

    # Act
    with pytest.warns(LinkdatagenWarning, match="older than the file"):
        genotypes, _ = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert
    assert genotypes.calls[0, 0] == 0


@needs_htslib
def test_a_file_with_no_requested_contig_does_not_stop_the_run(
    tmp_path: Path,
) -> None:
    # Arrange: a chrX-only file read in a run that also has chr1 sites in another
    only_x = write_indexed(
        tmp_path / "S1.vcf.gz",
        ["chrX\t50\t.\tT\tC\t50\tPASS\t.\tGT:DP:GQ\t1:30:99"],
        ["S1"],
    )
    only_chr1 = write_indexed(
        tmp_path / "S2.vcf.gz",
        ["chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:99"],
        ["S2"],
    )
    chr1_only = markers().frame.filter(markers().frame["chrom"] == "1")
    sub = markers_from({c: chr1_only[c].to_list() for c in chr1_only.columns})

    # Act
    genotypes, _ = read_vcf(
        [only_x, only_chr1], sub, ["S1", "S2"], (("F", "S1"), ("F", "S2"))
    )

    # Assert
    assert genotypes.calls[0, 1] == 0


@needs_htslib
@pytest.mark.parametrize("keep", [0.5, 0.0], ids=["truncated", "zero_bytes"])
def test_a_damaged_index_stops_the_run_and_names_the_file(
    tmp_path: Path, keep: float
) -> None:
    # Arrange
    path = write_indexed(
        tmp_path / "S1.vcf.gz",
        ["chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:99"],
        ["S1"],
    )
    index = Path(f"{path}.tbi")
    index.write_bytes(index.read_bytes()[: int(index.stat().st_size * keep)])

    # Act
    with pytest.raises(InputError) as stop:
        read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert
    assert "S1.vcf.gz" in str(stop.value)
    assert "Index the file again" in str(stop.value)


def test_many_matching_one_base_records_keep_a_few_mismatches_under_the_limit(
    tmp_path: Path,
) -> None:
    # Arrange: 990 SNP calls, 2,000 matching and 20 differing one-base records
    n = 3010
    frame = {
        "id": [f"1:{i}:G:A" for i in range(1, n + 1)],
        "chrom": ["1"] * n,
        "pos": list(range(1, n + 1)),
        "ref": ["G"] * n,
        "alt": ["A"] * n,
        "allele_a": ["A"] * n,
        "allele_b": ["G"] * n,
    }
    lines = []
    for pos in range(1, n + 1):
        if pos <= 990:
            lines.append(f"chr1\t{pos}\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99")
        else:
            base = "T" if pos > n - 20 else "G"
            lines.append(f"chr1\t{pos}\t.\t{base}\t.\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:99")
    path = tmp_path / "S1.vcf"
    path.write_text(single_sample_header("S1") + "\n".join(lines) + "\n")

    # Act
    _, report = read_vcf([path], markers_from(frame), ["S1"], (("F", "S1"),))

    # Assert: 20 of 3,010 compared is 0.7%, under the 1% limit
    assert report.ref_mismatch == 20
    assert report.ref_only_matched == 2000


needs_bcftools = pytest.mark.skipif(
    shutil.which("bgzip") is None
    or shutil.which("tabix") is None
    or shutil.which("bcftools") is None,
    reason="bgzip, tabix and bcftools are needed to index a VCF or BCF",
)


def make_indexed(
    path: Path,
    records: list[str],
    contigs: tuple[tuple[str, int], ...],
    index: bool = True,
) -> Path:
    """Write `records` as a bgzipped VCF (`.vcf.gz`) or a BCF (`.bcf`), and index it."""
    plain = path.parent / "plain.vcf"
    plain.write_text(
        vcf_header(["S1"], contigs=contigs, extra=GVCF_LINES)
        + "\n".join(records)
        + "\n"
    )
    if path.suffix == ".bcf":
        subprocess.run(
            ["bcftools", "view", "-Ob", "-o", str(path), str(plain)], check=True
        )
        if index:
            subprocess.run(["bcftools", "index", "-f", str(path)], check=True)
    else:
        with path.open("wb") as out:
            subprocess.run(["bgzip", "-f", "-c", str(plain)], check=True, stdout=out)
        if index:
            subprocess.run(["tabix", "-f", "-p", "vcf", str(path)], check=True)
    plain.unlink()
    return path


def line(chrom: str, pos: int, ref: str = "G", alt: str = "A") -> str:
    return f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:99"


CONTIGS = (("chrM", 100000), ("chr1", 1000), ("chrX", 1000))
FILLER = [line("chrM", i, "A", "C") for i in range(1, 20001)]


def read_one(path: Path) -> None:
    read_vcf([path], markers(), ["S1"], (("F", "S1"),))


@needs_bcftools
@pytest.mark.parametrize("suffix", [".vcf.gz", ".bcf"])
def test_case_a_a_rewritten_file_with_its_old_index_stops(
    tmp_path: Path, suffix: str
) -> None:
    # Arrange: old content has chrM records before chr1; the new has chr1 only
    path = make_indexed(tmp_path / f"S1{suffix}", [*FILLER, line("chr1", 100)], CONTIGS)
    suffix_index = ".csi" if suffix == ".bcf" else ".tbi"
    old_index = Path(f"{path}{suffix_index}").read_bytes()
    make_indexed(path, [line("chr1", 100)], CONTIGS, index=False)
    Path(f"{path}{suffix_index}").write_bytes(old_index)

    # Act
    with pytest.raises(InputError) as stop:
        read_one(path)

    # Assert
    message = str(stop.value)
    assert f"S1{suffix}" in message
    assert "Index the file again" in message
    if suffix == ".bcf":
        assert "bcftools index -f" in message
        assert "tabix" not in message


@needs_bcftools
def test_case_b_a_damaged_index_stops_when_the_header_has_no_contig_lines(
    tmp_path: Path,
) -> None:
    # Arrange
    path = make_indexed(tmp_path / "S1.vcf.gz", [line("chr1", 100)], ())
    Path(f"{path}.tbi").write_bytes(b"")

    # Act
    with pytest.raises(InputError) as stop:
        read_one(path)

    # Assert
    assert "its index cannot be loaded" in str(stop.value)


@needs_bcftools
def test_case_c_a_contig_the_index_lists_but_the_file_lacks_stops(
    tmp_path: Path,
) -> None:
    # Arrange: chr1 is read through the old index, chrX is lost
    path = make_indexed(
        tmp_path / "S1.vcf.gz",
        [line("chr1", 100), *FILLER, line("chrX", 50, "T", "C")],
        CONTIGS,
    )
    old_index = Path(f"{path}.tbi").read_bytes()
    make_indexed(
        path, [line("chr1", 100), line("chrX", 50, "T", "C")], CONTIGS, index=False
    )
    Path(f"{path}.tbi").write_bytes(old_index)

    # Act
    with pytest.raises(InputError) as stop:
        read_one(path)

    # Assert
    assert "its index lists chrX" in str(stop.value)


@needs_bcftools
@pytest.mark.parametrize("suffix", [".vcf.gz", ".bcf"])
def test_case_d_the_index_of_another_file_stops(tmp_path: Path, suffix: str) -> None:
    # Arrange: the index of a chrM-only file sits beside a file with chr1 records
    path = make_indexed(tmp_path / f"S1{suffix}", FILLER, CONTIGS)
    suffix_index = ".csi" if suffix == ".bcf" else ".tbi"
    old_index = Path(f"{path}{suffix_index}").read_bytes()
    make_indexed(path, [line("chr1", 100)], CONTIGS, index=False)
    Path(f"{path}{suffix_index}").write_bytes(old_index)

    # Act
    with pytest.raises(InputError) as stop:
        read_one(path)

    # Assert
    assert "does not give the file's first record" in str(stop.value)


@needs_bcftools
@pytest.mark.parametrize("suffix", [".vcf.gz", ".bcf"])
def test_a_correct_index_passes_the_first_record_probe(
    tmp_path: Path, suffix: str
) -> None:
    # Arrange
    path = make_indexed(
        tmp_path / f"S1{suffix}",
        [line("chrM", 5, "A", "C"), line("chr1", 100)],
        CONTIGS,
    )

    # Act
    genotypes, _ = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert
    assert genotypes.calls[0, 0] == 0


@needs_bcftools
def test_a_bcf_warning_names_a_bcf_index_command(tmp_path: Path) -> None:
    # Arrange
    path = make_indexed(tmp_path / "S1.bcf", [line("chr1", 100)], CONTIGS)
    now = path.stat().st_mtime_ns
    os.utime(f"{path}.csi", ns=(now - 5 * SECOND, now - 5 * SECOND))

    # Act
    with pytest.warns(LinkdatagenWarning) as caught:
        read_one(path)

    # Assert
    text = str(caught[0].message)
    assert "bcftools index -f" in text
    assert "tabix" not in text


def test_a_one_base_record_with_only_a_star_alt_has_its_ref_compared(
    tmp_path: Path,
) -> None:
    # Arrange: the site at 100 has REF G
    path = tmp_path / "S1.vcf"
    path.write_text(
        single_sample_header("S1")
        + "chr1\t100\t.\tT\t*\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:99\n"
    )

    # Act
    genotypes, report = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert
    assert genotypes.calls[0, 0] == MISSING
    assert report.ref_mismatch == 1


STAR_RECORD = "chr1\t100\t.\tG\t*\t50\tPASS\t.\tGT:DP:GQ\t{gt}:30:99"
SNP_RECORD = "chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t{gt}:30:99"


@pytest.mark.parametrize(
    ("snp_gt", "expected"), [("1/1", 0), ("0/1", 1)], ids=["hom_alt", "het"]
)
@pytest.mark.parametrize("snp_first", [True, False], ids=["snp_first", "star_first"])
def test_a_reference_only_record_does_not_replace_a_snp_call_in_either_order(
    tmp_path: Path, snp_gt: str, expected: int, snp_first: bool
) -> None:
    # Arrange: bcftools norm -m- splits `G A,*` into a SNP and a `*` record
    snp = SNP_RECORD.format(gt=snp_gt)
    star = STAR_RECORD.format(gt="0/0")
    path = tmp_path / "S1.vcf"
    path.write_text(
        single_sample_header("S1")
        + "\n".join([snp, star] if snp_first else [star, snp])
        + "\n"
    )

    # Act
    genotypes, _ = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert: the call is the SNP record's, as B copies
    assert genotypes.calls[0, 0] == expected


def test_a_reference_block_still_calls_reference_over_a_site_without_a_snp(
    tmp_path: Path,
) -> None:
    # Arrange: the gVCF block covers the site at 100 and no SNP record is there
    path = tmp_path / "S1.vcf"
    path.write_text(
        single_sample_header("S1")
        + "chr1\t90\t.\tG\t<NON_REF>\t.\tPASS\tEND=110\tGT:DP:GQ\t0/0:30:99\n"
    )

    # Act
    genotypes, _ = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert
    assert genotypes.calls[0, 0] == 2


def test_two_files_with_records_for_one_sample_at_a_site_still_stop(
    tmp_path: Path,
) -> None:
    # Arrange: a reference-only record in one file, a SNP record in another
    first = tmp_path / "a.vcf"
    first.write_text(single_sample_header("S1") + STAR_RECORD.format(gt="0/0") + "\n")
    second = tmp_path / "b.vcf"
    second.write_text(single_sample_header("S1") + SNP_RECORD.format(gt="1/1") + "\n")

    # Act / Assert
    with pytest.raises(InputError):
        read_vcf([first, second], markers(), ["S1"], (("F", "S1"),))


@needs_bcftools
def test_a_contig_the_index_does_not_list_is_not_fetched(tmp_path: Path) -> None:
    # Arrange: the header lists chrM, chr1 and chrX; the file has chr1 only
    path = make_indexed(tmp_path / "S1.vcf.gz", [line("chr1", 100)], CONTIGS)

    # Act
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        genotypes, _ = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert: no "no intervals found" warning for chrX
    assert genotypes.calls[0, 0] == 0


@pytest.mark.parametrize("snp_first", [True, False], ids=["snp_first", "star_first"])
def test_a_split_star_site_gives_the_calls_of_the_unsplit_record(
    tmp_path: Path, snp_first: bool
) -> None:
    # Arrange: samples 0/1, 0/2, 1/2 and 2/2 at `G A,*`, whole and split as by
    # `bcftools norm -m-` into a `G A` record and a `G *` record
    samples = ["S1", "S2", "S3", "S4"]
    header = vcf_header(samples, extra=GVCF_LINES)

    def record(alt: str, gts: list[str]) -> str:
        cols = "\t".join(f"{g}:30:99" for g in gts)
        return f"chr1\t100\t.\tG\t{alt}\t50\tPASS\t.\tGT:DP:GQ\t{cols}\n"

    whole = tmp_path / "whole.vcf"
    whole.write_text(header + record("A,*", ["0/1", "0/2", "1/2", "2/2"]))
    snp = record("A", ["0/1", "0/0", "1/0", "0/0"])
    star = record("*", ["0/0", "0/1", "0/1", "1/1"])
    split = tmp_path / "split.vcf"
    split.write_text(header + (snp + star if snp_first else star + snp))
    ids = tuple(("F", s) for s in samples)

    # Act
    expected, _ = read_vcf([whole], markers(), samples, ids)
    found, _ = read_vcf([split], markers(), samples, ids)

    # Assert
    assert found.calls[0].tolist() == expected.calls[0].tolist()
    assert found.calls[0].tolist() == [1, MISSING, MISSING, MISSING]


@pytest.mark.parametrize(
    "kind", ["text", "gzip", "empty", "no-column-line", "cut-gzip"]
)
def test_open_vcf_stops_on_a_file_that_is_not_a_vcf(tmp_path: Path, kind: str) -> None:
    # Arrange
    path = tmp_path / "other.vcf.gz"
    header = b"##fileformat=VCFv4.2\n##contig=<ID=1>\n" * 50
    content = {
        "text": b"not a vcf\n",
        "gzip": gzip.compress(b"other text\n"),
        "empty": b"",
        "no-column-line": b"##fileformat=VCFv4.2\n",
        "cut-gzip": gzip.compress(header)[:40],
    }[kind]
    path.write_bytes(content)

    # Act
    with pytest.raises(InputError) as caught:
        vcf_io.open_vcf(path)

    # Assert
    assert str(caught.value) == f"{path} is not a readable VCF or BCF file"


def test_open_vcf_stops_on_a_folder(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "folder.vcf"
    path.mkdir()

    # Act
    with pytest.raises(InputError) as caught:
        vcf_io.open_vcf(path)

    # Assert
    assert str(caught.value) == f"{path} is not a readable VCF or BCF file"


MIXED_GENOTYPES = ("0/0", "0/1", "1/1", "1|0", "./.", "0/.", "1/2", "0/2", "1", ".")


def mixed_records() -> list[str]:
    """Plain SNVs of every genotype, with records that the batched reader hands on."""
    records = []
    for i in range(40):
        pos = 1_000 + 10 * i
        calls = [MIXED_GENOTYPES[(i + j) % 10] for j in range(3)]
        depths = (30, 5 if i % 7 == 0 else 30, 30)
        quality = (99, 99, 10 if i % 11 == 0 else 99)
        row = "\t".join(f"{g}:{d}:{q}" for g, d, q in zip(calls, depths, quality))
        alt = "A,T" if i % 5 == 0 else "A"
        status = "LowQual" if i % 13 == 0 else "PASS"
        records.append(f"chr1\t{pos}\t.\tG\t{alt}\t50\t{status}\t.\tGT:DP:GQ\t{row}")
    records.append(
        "chr1\t1105\t.\tGT\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t1/1:30:99\t0/0:30:99"
    )
    records.append(
        "chr1\t1210\t.\tG\t.\t.\t.\t.\tGT:DP:GQ\t0/0:30:99\t0/0:30:99\t0/0:3:99"
    )
    records.append(
        "chr1\t1220\t.\tG\tT\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t1/1:30:99\t0/0:30:99"
    )
    records.append(
        "chr1\t1220\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t1/1:30:99\t0/0:30:99"
    )
    records.append(
        "chr1\t1500\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t1/1:30:99\t0/0:30:99"
    )
    records.extend(ref_only_records())
    return sorted(records, key=lambda line: int(line.split("\t")[1]))


def ref_only_records() -> list[str]:
    """One-base records with no ALT: every genotype, REF mismatches, a repeated site."""
    records = []
    alts = (".", "<*>", "*", "<NON_REF>")
    for i in range(20):
        pos = 1_600 + 10 * i
        calls = [MIXED_GENOTYPES[(i + j) % 10] for j in range(3)]
        depth = 5 if i % 6 == 0 else 30
        row = "\t".join(f"{g}:{depth}:99" for g in calls)
        ref = "C" if i % 9 == 4 else "g" if i % 4 == 1 else "G"
        status = "LowQual" if i == 7 else "PASS"
        alt = alts[i % 4]
        records.append(
            f"chr1\t{pos}\t.\t{ref}\t{alt}\t50\t{status}\t.\tGT:DP:GQ\t{row}"
        )
    records.append(
        "chr1\t1500\t.\tG\t.\t.\t.\t.\tGT:DP:GQ\t0/0:30:99\t0/1:30:99\t./.:30:99"
    )
    records.append(
        "chr1\t1600\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t1/1:30:99\t0/0:30:99"
    )
    return records


@pytest.mark.parametrize("limit", [1, 3, 4_096])
def test_batched_reading_gives_the_same_calls_as_reading_record_by_record(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, limit: int
) -> None:
    # Arrange
    path = tmp_path / "mixed.vcf"
    path.write_text(HEADER + "\n".join(mixed_records()) + "\n")
    positions = sorted(
        {1_000 + 10 * i for i in range(40)}
        | {1105, 1210, 1220, 1500}
        | {1_600 + 10 * i for i in range(20)}
    )
    sites = make_markers(
        {
            "id": [f"1:{p}:G:A" for p in positions],
            "chrom": ["1"] * len(positions),
            "pos": positions,
            "ref": ["G"] * len(positions),
            "alt": ["A"] * len(positions),
            "allele_a": ["A"] * len(positions),
            "allele_b": ["G"] * len(positions),
        }
    )
    samples = ["S1", "S2", "S3"]
    with monkeypatch.context() as record_by_record:
        record_by_record.setattr(vcf_io.SiteBatch, "take", lambda *_: False)
        expected_calls, expected_report = read_vcf([path], sites, samples, ids())
    monkeypatch.setattr(vcf_io, "BATCH_CELLS", 3 * limit)

    # Act
    genotypes, report = read_vcf([path], sites, samples, ids())

    # Assert
    assert np.array_equal(genotypes.calls, expected_calls.calls)
    assert report == expected_report


@needs_bcftools
@pytest.mark.parametrize("suffix", [".vcf.gz", ".bcf"])
def test_an_old_index_that_gives_the_first_record_but_other_counts_stops(
    tmp_path: Path, suffix: str
) -> None:
    # Arrange: the file lost one chr1 record after it was indexed; its first record
    # is unchanged, so only the count of the index shows the difference
    chr1 = [line("chr1", 100), line("chr1", 200), line("chr1", 300)]
    path = make_indexed(tmp_path / f"S1{suffix}", [*chr1, line("chrX", 50)], CONTIGS)
    suffix_index = ".csi" if suffix == ".bcf" else ".tbi"
    old_index = Path(f"{path}{suffix_index}").read_bytes()
    make_indexed(path, [*chr1[:2], line("chrX", 50)], CONTIGS, index=False)
    Path(f"{path}{suffix_index}").write_bytes(old_index)

    # Act
    with pytest.raises(InputError) as stop:
        read_one(path)

    # Assert
    message = str(stop.value)
    assert "its index counts 3 records on chr1 but 2 were read" in message
    assert "Index the file again" in message


@needs_bcftools
@pytest.mark.parametrize("suffix", [".vcf.gz", ".bcf"])
def test_a_right_index_passes_the_count_check(tmp_path: Path, suffix: str) -> None:
    # Arrange
    records = [line("chr1", 100), line("chr1", 200), line("chrX", 50, "T", "C")]
    path = make_indexed(tmp_path / f"S1{suffix}", [*FILLER, *records], CONTIGS)

    # Act
    _, report = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert: 1:100 and X:50 are annotation sites
    assert report.sites_called == 2


@pytest.mark.divergence(43)
@pytest.mark.parametrize("alt", ["<NON_REF>", "<*>"])
def test_single_base_gvcf_record_with_a_wrong_ref_is_not_called(
    tmp_path: Path, alt: str
) -> None:
    # Arrange: the site at 100 has REF G; the BP_RESOLUTION record says REF T
    path = tmp_path / "S1.g.vcf"
    path.write_text(
        single_sample_header("S1")
        + f"chr1\t100\t.\tT\t{alt}\t.\t.\t.\tGT:DP:GQ\t0/0:30:99\n"
    )

    # Act
    genotypes, report = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert
    assert genotypes.calls[0, 0] == MISSING
    assert report.ref_mismatch == 1
    assert report.ref_only_matched == 0


@pytest.mark.parametrize("alt", ["<NON_REF>", "<*>"])
def test_single_base_gvcf_record_with_a_matching_ref_counts_as_compared(
    tmp_path: Path, alt: str
) -> None:
    # Arrange
    path = tmp_path / "S1.g.vcf"
    path.write_text(
        single_sample_header("S1")
        + f"chr1\t100\t.\tG\t{alt}\t.\t.\t.\tGT:DP:GQ\t0/0:30:99\n"
    )

    # Act
    genotypes, report = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert
    assert genotypes.calls[0, 0] == 2
    assert report.ref_mismatch == 0
    assert report.ref_only_matched == 1


@pytest.mark.parametrize("alt", ["<NON_REF>", "<*>"])
def test_single_base_gvcf_record_with_ref_n_is_called_and_not_compared(
    tmp_path: Path, alt: str
) -> None:
    # Arrange: `bcftools merge -g` without a FASTA writes REF N at a block split
    path = tmp_path / "S1.g.vcf"
    path.write_text(
        single_sample_header("S1")
        + f"chr1\t100\t.\tN\t{alt}\t.\t.\tEND=100\tGT:DP:GQ\t0/0:30:99\n"
    )

    # Act
    genotypes, report = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert
    assert genotypes.calls[0, 0] == 2
    assert report.ref_mismatch == 0
    assert report.ref_only_matched == 0


@pytest.mark.divergence(43)
def test_single_base_record_with_ref_n_and_no_alt_is_still_a_mismatch(
    tmp_path: Path,
) -> None:
    # Arrange: not a gVCF record, so REF N is compared as any other base is
    path = tmp_path / "S1.vcf"
    path.write_text(
        single_sample_header("S1")
        + "chr1\t100\t.\tN\t.\t.\t.\t.\tGT:DP:GQ\t0/0:30:99\n"
    )

    # Act
    genotypes, report = read_vcf([path], markers(), ["S1"], (("F", "S1"),))

    # Assert
    assert genotypes.calls[0, 0] == MISSING
    assert report.ref_mismatch == 1


@pytest.mark.divergence(43)
@pytest.mark.parametrize("snp_first", [True, False])
def test_single_base_non_ref_record_keeps_the_snp_call_of_the_same_site(
    tmp_path: Path, snp_first: bool
) -> None:
    # Arrange: `G A,<NON_REF>` split by `bcftools norm -m-` into two records
    snp = "chr1\t100\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t0/0:30:99\t0/1:30:99"
    non_ref = "chr1\t100\t.\tG\t<NON_REF>\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:99\t0/0:30:99\t0/1:30:99"
    path = write_vcf(
        tmp_path / "split.vcf", [snp, non_ref] if snp_first else [non_ref, snp]
    )

    # Act
    genotypes, _ = read_vcf([path], markers(), ["S1", "S2", "S3"], ids())

    # Assert: S1 keeps its SNP call; S3 carries another allele, so it is missing
    np.testing.assert_array_equal(genotypes.calls[0], [1, 2, MISSING])
