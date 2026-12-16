import bz2
import gzip
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pytest
from hypothesis import given
from hypothesis import strategies as st

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.genotypes import brlmm, illumina
from pylinkdatagen.model import SampleMap

DATA = Path(__file__).parent / "data"
IDS = (("F", "1"), ("F", "2"))
COMPRESSIONS = pytest.mark.parametrize(
    "compress", [None, gzip.compress, bz2.compress], ids=["plain", "gzip", "bzip2"]
)


def write_calls(
    directory: Path, text: str, compress: Callable[[bytes], bytes] | None
) -> Path:
    """A calls file holding `text`, compressed by `compress` if given."""
    path = directory / "calls.txt"
    data = text.encode()
    path.write_bytes(compress(data) if compress else data)
    return path


def test_read_brlmm_keeps_affymetrix_markers_and_last_duplicate():
    # Act
    genotypes, tallies = brlmm.read_brlmm(
        DATA / "calls_affy.txt", [3, 1], IDS, affy_only=True
    )

    # Assert
    assert genotypes.marker_ids.to_list() == ["SNP_A-5", "SNP_A-7", "SNP_A-1"]
    assert genotypes.calls.tolist() == [[2, -1], [1, 1], [-1, 2]]
    assert tallies.total.tolist() == [4, 4]
    assert tallies.hom.tolist() == [2, 2]
    assert tallies.het.tolist() == [1, 1]
    assert tallies.miss.tolist() == [1, 1]


@pytest.mark.divergence(33)
def test_read_brlmm_shifts_crlmm_codes(tmp_path):
    # Arrange
    path = tmp_path / "calls.txt"
    path.write_text("rs1\t0\t3\n\nrs2\t2\t1\n")

    # Act
    genotypes, _ = brlmm.read_brlmm(path, [1, 2], IDS, crlmm=True)

    # Assert
    assert genotypes.calls.tolist() == [[-1, 2], [1, 0]]


@pytest.mark.divergence(29)
@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("rs1 0\n", "Line 1 .* has 1 calls"),
        ("rs1 0 1\nrs2 0 3\n", "Line 2 .* genotype call '3'"),
        ("rs1 0 AA\n", "Line 1 .* genotype call 'AA'"),
        ("rs1 0 1.0\n", "Line 1 .* genotype call '1.0'"),
        ("rs1 0 1\n\nrs2 40000 0\n", "Line 3 .* genotype call '40000'"),
    ],
)
@COMPRESSIONS
def test_read_brlmm_rejects_malformed_calls(tmp_path, text, message, compress):
    # Arrange
    path = write_calls(tmp_path, text, compress)

    # Act and assert
    with pytest.raises(InputError, match=message):
        brlmm.read_brlmm(path, [1, 2], IDS)


@given(
    st.lists(
        st.lists(st.sampled_from([-1, 0, 1, 2]), min_size=2, max_size=2), min_size=1
    )
)
def test_read_brlmm_round_trips_calls(tmp_path_factory, rows):
    # Arrange
    path = tmp_path_factory.mktemp("brlmm") / "calls.txt"
    path.write_text("".join(f"rs{i} {a} {b}\n" for i, (a, b) in enumerate(rows)))

    # Act
    genotypes, _ = brlmm.read_brlmm(path, [1, 2], IDS)

    # Assert
    assert genotypes.calls.tolist() == rows


def test_read_final_report_keeps_rs_snps_without_indels():
    # Act
    report = illumina.read_final_report(DATA / "S1.FinalReport.txt")

    # Assert
    assert report.calls == {"rs10": "AC", "rs11": "GG", "rs15": "--", "rs20": "AG"}
    assert (report.rows, report.hom, report.het, report.miss) == (4, 1, 2, 1)


@pytest.mark.parametrize(
    "text",
    [
        "rs1\t0\t1\nrs2\t2\t-1\n",
        "rs1 0 1\nrs2 2 -1\n",
        "rs1  0\t1\n rs2 2 -1 \n",
        "rs1 0 1\n\nrs2 2 -1 0 0\n",
    ],
    ids=["tabs", "spaces", "mixed whitespace", "blank and long lines"],
)
@COMPRESSIONS
def test_read_brlmm_splits_on_any_whitespace(tmp_path, text, compress):
    # Arrange
    path = write_calls(tmp_path, text, compress)

    # Act
    genotypes, _ = brlmm.read_brlmm(path, [1, 2], IDS)

    # Assert
    assert genotypes.marker_ids.to_list() == ["rs1", "rs2"]
    assert genotypes.calls.tolist() == [[0, 1], [2, -1]]


def test_read_brlmm_reads_repeated_columns(tmp_path):
    # Arrange
    path = tmp_path / "calls.txt"
    path.write_text("rs1 0 1 2\n")

    # Act
    genotypes, _ = brlmm.read_brlmm(path, [3, 1, 3], (*IDS, ("F", "3")))

    # Assert
    assert genotypes.calls.tolist() == [[2, 0, 2]]


def test_read_brlmm_reads_gzip(tmp_path):
    # Arrange
    path = tmp_path / "calls.txt.gz"
    path.write_bytes(gzip.compress((DATA / "calls_affy.txt").read_bytes()))

    # Act
    genotypes, tallies = brlmm.read_brlmm(path, [3, 1], IDS, affy_only=True)

    # Assert
    expected, expected_tallies = brlmm.read_brlmm(
        DATA / "calls_affy.txt", [3, 1], IDS, affy_only=True
    )
    assert genotypes.calls.tolist() == expected.calls.tolist()
    assert tallies.total.tolist() == expected_tallies.total.tolist()


def test_read_final_report_reads_bzip2(tmp_path):
    # Arrange
    path = tmp_path / "S1.FinalReport.txt.bz2"
    path.write_bytes(bz2.compress((DATA / "S1.FinalReport.txt").read_bytes()))

    # Act
    report = illumina.read_final_report(path)

    # Assert
    assert report == illumina.read_final_report(DATA / "S1.FinalReport.txt")


def test_read_final_report_falls_back_to_fixed_columns(tmp_path):
    # Arrange
    path = tmp_path / "S.txt"
    path.write_text("[Data]\nID\tName\tX\tA1\tA2\nS\trs1\tz\tC\tT\n")

    # Act
    report = illumina.read_final_report(path)

    # Assert
    assert report.calls == {"rs1": "CT"}


@pytest.mark.divergence(30)
def test_combine_final_reports_requires_same_snps():
    # Arrange
    a = illumina.FinalReport({"rs1": "AA", "rs2": "AG"}, 2, 1, 1, 0)
    b = illumina.FinalReport({"rs1": "GG"}, 1, 1, 0, 0)

    # Act and assert
    with pytest.raises(InputError, match="-removeAIS"):
        illumina.combine_final_reports([a, b], IDS)


@pytest.mark.divergence(30)
def test_combine_final_reports_keeps_common_snps_with_remove_ais():
    # Arrange
    a = illumina.FinalReport({"rs1": "AA", "rs2": "AG"}, 2, 1, 1, 0)
    b = illumina.FinalReport({"rs1": "GG"}, 1, 1, 0, 0)

    # Act
    calls, tallies = illumina.combine_final_reports([a, b], IDS, remove_ais=True)

    # Assert
    assert calls.marker_ids.to_list() == ["rs1"]
    assert calls.calls.tolist() == [["AA", "GG"]]
    assert tallies.total.tolist() == [2, 1]


@pytest.mark.divergence(18)
def test_final_report_paths(tmp_path):
    # Arrange
    listed = SampleMap(columns=(0, 1), files=("0", "S1.txt"))
    numbered = SampleMap(columns=(0, 3))

    # Act
    listed_in_dir = illumina.final_report_paths(str(tmp_path), listed)
    numbered_in_dir = illumina.final_report_paths(str(tmp_path), numbered)
    listed_by_prefix = illumina.final_report_paths("run/batch_", listed)
    numbered_by_prefix = illumina.final_report_paths("run/batch", numbered)

    # Assert
    assert listed_in_dir == [tmp_path / "S1.txt"]
    assert numbered_in_dir == [tmp_path / "_FinalReport3.txt"]
    assert listed_by_prefix == [Path("run/batch_S1.txt")]
    assert numbered_by_prefix == [Path("run/batch_FinalReport3.txt")]


def test_genotype_matrix_is_int8():
    # Act
    genotypes, _ = brlmm.read_brlmm(
        DATA / "calls_affy.txt", [1, 2], IDS, affy_only=True
    )

    # Assert
    assert genotypes.calls.dtype == np.int8


def test_read_final_report_without_a_data_section_is_empty_as_in_r997(
    tmp_path: Path,
) -> None:
    # Arrange
    path = tmp_path / "S1.FinalReport.txt"
    path.write_text("[Header]\nNum SNPs\t0\n")

    # Act
    report = illumina.read_final_report(path)

    # Assert
    assert report.calls == {}
    assert report.rows == 0


def test_r997_path_stops_when_an_indel_in_one_sample_is_called_in_another(
    tmp_path: Path,
) -> None:
    # Arrange: rs1 is `II` in sample A and `AG` in sample B.
    header = "[Data]\nSample ID\tSNP Name\tAllele1 - Top\tAllele2 - Top\n"
    first = tmp_path / "A.FinalReport.txt"
    first.write_text(header + "A\trs1\tI\tI\nA\trs2\tA\tA\n")
    second = tmp_path / "B.FinalReport.txt"
    second.write_text(header + "B\trs1\tA\tG\nB\trs2\tA\tA\n")
    reports = [illumina.read_final_report(first), illumina.read_final_report(second)]

    # Act and assert
    with pytest.raises(InputError, match="different sets of SNPs"):
        illumina.combine_final_reports(reports, (("F", "A"), ("F", "B")))


def test_r997_path_goes_on_with_no_common_snp_under_remove_ais() -> None:
    # Arrange: no SNP is shared, as on origin/main.
    a = illumina.FinalReport({"rs1": "AA"}, 1, 1, 0, 0)
    b = illumina.FinalReport({"rs2": "GG"}, 1, 1, 0, 0)

    # Act
    calls, _ = illumina.combine_final_reports([a, b], IDS, remove_ais=True)

    # Assert
    assert len(calls.marker_ids) == 0


def test_a_position_that_the_annotation_lacks_is_not_compared(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "S.FinalReport.txt"
    path.write_text(
        "[Data]\nSample ID\tSNP Name\tAllele1 - Top\tAllele2 - Top\tChr\tPosition\n"
        "S\trs1\tA\tA\t1\t100\nS\trs2\tA\tA\t1\t200\n"
    )
    reference = {"rs1": ("1", 100), "rs2": ("1", None)}

    # Act
    parsed = illumina.parse_final_report(path, None, reference, pass_through=reference)

    # Assert
    assert (parsed.compared, parsed.agreeing) == (1, 1)


GENOME_STUDIO_COLUMNS = (
    "Sample Index\tSample ID\tSample Name\tSNP Index\tSNP Name\tChr\tPosition\t"
    "GT Score\tGC Score\tAllele1 - AB\tAllele2 - AB\tAllele1 - Top\tAllele2 - Top\t"
    "Allele1 - Forward\tAllele2 - Forward\tAllele1 - Design\tAllele2 - Design\t"
    "Theta\tR\tX Raw\tY Raw\tX\tY\tB Allele Freq\tLog R Ratio\tSNP Aux\tSNP\t"
    "ILMN Strand\tTop Genomic Sequence\tCustomer Strand"
)


def genome_studio_row(name: str, chrom: str, pos: int, top: str, other: str) -> str:
    """A row of the GSA FinalReport layout. The AB, Forward and Design alleles differ
    from the Top ones, so a reader that takes the wrong column gives other calls."""
    fields = [
        "1", "S1", "", "1", name, chrom, str(pos), "0.9", "0.9",
        "A", "B", top[0], top[1], other[0], other[1], "T", "G",
        "0.5", "1.0", "1", "1", "1", "1", "0.5", "0.0", "0", "[A/G]",
        "TOP", "ACGT", "TOP",
    ]  # fmt: skip
    return "\t".join(fields)


def test_a_gsa_final_report_with_an_empty_sample_name_is_read_from_the_top_columns(
    tmp_path: Path,
) -> None:
    # Arrange: one sample per file, an empty `Sample Name`, and a position-style name.
    path = tmp_path / "S1_FinalReport.txt"
    path.write_text(
        "[Header]\nGSGT Version\t2.0.5\nContent\tGSA-24v3-0_A1.bpm\n"
        "Num SNPs\t654027\nNum Samples\t96\nFile\t9 of 96\n"
        f"[Data]\n{GENOME_STUDIO_COLUMNS}\n"
        + genome_studio_row("rs1", "1", 100, "AG", "TC")
        + "\n"
        + genome_studio_row("1:103380393", "1", 103380393, "CC", "GG")
        + "\n"
        + genome_studio_row("GSA-rs7", "2", 700, "AA", "TT")
        + "\n"
    )
    reference = {"rs1": ("1", 100), "1:103380393": ("1", 103380393)}

    # Act
    parsed = illumina.parse_final_report(path, None, reference, pass_through=reference)

    # Assert: the sample is named by `Sample ID`, the calls are the Top alleles, the
    # position-style name is matched through the reference, and the other is counted.
    assert parsed.names == ("S1",)
    assert parsed.samples["S1"].calls == {"rs1": "AG", "1:103380393": "CC"}
    assert parsed.skipped == {"GSA-rs7"}
    assert (parsed.compared, parsed.agreeing) == (2, 2)


def test_skipped_names_are_collected_from_the_first_sample_only(tmp_path: Path) -> None:
    # Arrange: S2 has a name that S1 lacks, which no valid file would have.
    path = tmp_path / "two.FinalReport.txt"
    path.write_text(
        "[Data]\nSample ID\tSNP Name\tAllele1 - Top\tAllele2 - Top\n"
        "S1\trs1\tA\tA\nS1\tcnv1\tA\tA\nS2\trs1\tA\tA\nS2\tcnv2\tA\tA\n"
    )

    # Act
    parsed = illumina.parse_final_report(path)

    # Assert
    assert parsed.skipped == {"cnv1"}


def test_an_empty_first_sample_id_does_not_let_later_samples_skipped_names_in(
    tmp_path: Path,
) -> None:
    # Arrange: the first sample has an empty `Sample ID`.
    path = tmp_path / "two.FinalReport.txt"
    path.write_text(
        "[Data]\nSample ID\tSNP Name\tAllele1 - Top\tAllele2 - Top\n"
        "\trs1\tA\tA\n\tcnv1\tA\tA\nS2\trs1\tA\tA\nS2\tcnv2\tA\tA\n"
    )

    # Act
    parsed = illumina.parse_final_report(path)

    # Assert
    assert parsed.skipped == {"cnv1"}
