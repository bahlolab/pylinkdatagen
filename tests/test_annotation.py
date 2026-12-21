import bz2
import gzip
from pathlib import Path

import polars as pl
import pytest

from pylinkdatagen.errors import InputError
from pylinkdatagen.io import annotation
from pylinkdatagen.model import AnnotationFormat

DATA = Path(__file__).parent / "data"
AFFY = DATA / "annot_affy.txt"
LEGACY = DATA / "annot_illumina_legacy.txt"
UNIVERSAL = DATA / "annot_universal.txt"
COMPRESSORS = {".gz": gzip.compress, ".bz2": bz2.compress}


@pytest.mark.parametrize(
    ("path", "expected"),
    [
        (AFFY, AnnotationFormat.AFFY),
        (LEGACY, AnnotationFormat.ILLUMINA_LEGACY),
        (UNIVERSAL, AnnotationFormat.UNIVERSAL),
    ],
)
def test_sniff_format(path, expected):
    # Act
    fmt = annotation.sniff_format(path)

    # Assert
    assert fmt is expected


def test_sniff_format_rejects_unknown_files(tmp_path):
    # Arrange
    path = tmp_path / "x.txt"
    path.write_text("chrom\tpos\n1\t100\n")

    # Act and assert
    with pytest.raises(InputError, match="not recognised"):
        annotation.sniff_format(path)


@pytest.mark.parametrize(
    ("data", "chip", "name"),
    [
        ("a", 6, "annot6.txt"),
        ("i", 2, "annot610.txt"),
        ("i", 7, "annotHapMap2U.txt"),
        ("m", 2, "annotHapMap3U.txt"),
    ],
)
def test_annotation_path(data, chip, name):
    # Act
    path = annotation.annotation_path(data, chip, Path("annot"))

    # Assert
    assert path == Path("annot") / name


def test_annotation_path_rejects_unknown_chip():
    # Act and assert
    with pytest.raises(InputError, match="-chip must be 1 or 2"):
        annotation.annotation_path("m", 3, Path("annot"))


def test_read_affy_keeps_every_line_and_nulls_placeholders():
    # Act
    markers, report = annotation.read_fixed(AFFY, AnnotationFormat.AFFY)

    # Assert
    assert report.total_lines == 7
    unmapped = markers.frame.filter(pl.col("id") == "SNP_A-3").row(0, named=True)
    assert (unmapped["chrom"], unmapped["cm"], unmapped["pos"]) == (None, None, None)


@pytest.mark.parametrize(
    ("path", "pop", "kept"),
    [
        (AFFY, "CEU", ["SNP_A-1", "SNP_A-4", "SNP_A-5", "SNP_A-1"]),
        (LEGACY, "CEU", ["rs10", "rs11", "rs15", "rs16"]),
        (UNIVERSAL, "CEU", ["rs20", "rs21", "rs23", "rs24"]),
    ],
)
def test_filter_annotation_applies_r997_keep_rules(path, pop, kept):
    # Arrange
    markers, _ = annotation.read_annotation(path)

    # Act
    filtered = annotation.filter_annotation(markers, pop)

    # Assert
    assert filtered.frame["id"].to_list() == kept


def test_filter_annotation_keeps_ambiguous_snps_on_request():
    # Arrange
    markers, _ = annotation.read_annotation(LEGACY)

    # Act
    filtered = annotation.filter_annotation(markers, "CEU", keep_ambiguous=True)

    # Assert
    assert "rs12" in filtered.frame["id"].to_list()


def test_filter_annotation_applies_maf_and_regions():
    # Arrange
    markers, _ = annotation.read_annotation(AFFY)

    # Act
    filtered = annotation.filter_annotation(
        markers, "CEU", regions=annotation.parse_regions("1:500-1500,2"), min_maf=0.1
    )

    # Assert
    assert filtered.frame["id"].to_list() == ["SNP_A-1", "SNP_A-1"]


@pytest.mark.divergence(8)
def test_filter_annotation_rejects_empty_result():
    # Arrange: bug 8, r997 carries on with no SNPs for Affymetrix files.
    markers, _ = annotation.read_annotation(AFFY)

    # Act and assert
    with pytest.raises(InputError, match="no usable SNPs"):
        annotation.filter_annotation(markers, "MKK")


def test_dedupe_last_keeps_last_row():
    # Arrange
    markers, _ = annotation.read_annotation(AFFY)
    filtered = annotation.filter_annotation(markers, "CEU")

    # Act
    deduped = annotation.dedupe_last(filtered)

    # Assert
    assert deduped.frame.filter(pl.col("id") == "SNP_A-1")["CEU"].to_list() == [0.25]


def test_read_universal_strips_chr_and_copies_rsid():
    # Act
    markers, report = annotation.read_universal(UNIVERSAL)

    # Assert
    assert report.total_lines == 8
    assert markers.frame["chrom"].to_list() == ["1", "1", "1", "X", "Y"]
    assert markers.frame["rsid"].to_list() == markers.frame["id"].to_list()


def test_read_universal_checks_minimum_revision(tmp_path):
    # Arrange
    path = tmp_path / "annot.txt"
    path.write_text(UNIVERSAL.read_text().replace("revision: 788", "revision: 1200"))

    # Act and assert
    with pytest.raises(InputError, match="Revision 1200 required, but have 997"):
        annotation.read_universal(path)


def test_read_universal_requires_named_columns(tmp_path):
    # Arrange
    path = tmp_path / "annot.txt"
    path.write_text(UNIVERSAL.read_text().replace("TOPBOT", "STRAND2"))

    # Act and assert
    with pytest.raises(InputError, match="Missing columns: TOPBOT"):
        annotation.read_universal(path)


@pytest.mark.divergence(31)
def test_filter_annotation_rejects_frequencies_out_of_range(tmp_path):
    # Arrange
    path = tmp_path / "annot.txt"
    path.write_text(UNIVERSAL.read_text().replace("\t0.6\t", "\t1.6\t"))
    markers, _ = annotation.read_universal(path)

    # Act and assert
    with pytest.raises(InputError, match="out of 0 to 1 range: 1.6"):
        annotation.filter_annotation(markers, "CEU")


def test_filter_annotation_ignores_bad_frequencies_outside_regions(tmp_path):
    # Arrange
    path = tmp_path / "annot.txt"
    path.write_text(UNIVERSAL.read_text().replace("\t0.6\t", "\t1.6\t"))
    markers, _ = annotation.read_universal(path)

    # Act
    filtered = annotation.filter_annotation(
        markers, "CEU", regions=annotation.parse_regions("1")
    )

    # Assert
    assert filtered.frame["id"].to_list() == ["rs20", "rs21"]


@pytest.mark.parametrize("path", [AFFY, LEGACY, UNIVERSAL])
@pytest.mark.parametrize("suffix", [".gz", ".bz2"])
def test_read_annotation_reads_compressed_files(tmp_path, path, suffix):
    # Arrange
    compressed = tmp_path / (path.name + suffix)
    compressed.write_bytes(COMPRESSORS[suffix](path.read_bytes()))

    # Act
    markers, report = annotation.read_annotation(compressed)

    # Assert
    expected, expected_report = annotation.read_annotation(path)
    assert markers.frame.equals(expected.frame)
    assert report == expected_report


@pytest.mark.parametrize(
    ("spec", "expected"),
    [
        ("1", {"1": [(0, 999999999)]}),
        ("chr5:10-20,5:30-40,X", {"5": [(10, 20), (30, 40)], "X": [(0, 999999999)]}),
    ],
)
def test_parse_regions(spec, expected):
    # Act
    regions = annotation.parse_regions(spec)

    # Assert
    assert regions == expected


def test_parse_regions_rejects_bad_items():
    # Act and assert
    with pytest.raises(InputError, match='region "23"'):
        annotation.parse_regions("1,23")


def test_read_regions_file(tmp_path):
    # Arrange
    path = tmp_path / "regions.txt"
    path.write_text("chr1 100 200\n2:5-6\nX\n")

    # Act
    regions = annotation.read_regions_file(path)

    # Assert
    assert regions == {"1": [(100, 200)], "2": [(5, 6)], "X": [(0, 999999999)]}


@pytest.mark.parametrize(
    ("pop", "pop_col", "expected"),
    [(None, None, "CEU"), ("YRI", None, "YRI"), (None, 10, "CHD")],
)
def test_population_column(pop, pop_col, expected):
    # Act
    column = annotation.population_column(AnnotationFormat.AFFY, pop, pop_col)

    # Assert
    assert column == expected


def test_population_column_rejects_unknown_population():
    # Act and assert
    with pytest.raises(InputError, match="XYZ is not known"):
        annotation.population_column(AnnotationFormat.AFFY, "XYZ")


@pytest.mark.divergence(55)
def test_filter_annotation_checks_the_range_before_the_pop_het_window(
    tmp_path: Path,
) -> None:
    # Arrange: a frequency of 1.6 is outside the 0.4 to 0.6 window that would drop it
    path = tmp_path / "annot.txt"
    path.write_text(UNIVERSAL.read_text().replace("\t0.6\t", "\t1.6\t", 1))
    markers, _ = annotation.read_universal(path)

    # Act and assert
    with pytest.raises(InputError, match="out of 0 to 1 range"):
        annotation.filter_annotation(markers, "CEU", pop_het_test=True)


def legacy_text(lines_before_header: int = 0, rows: list[str] | None = None) -> str:
    """A legacy Illumina file with `#` lines before the header and then `rows`."""
    header = LEGACY.read_text().splitlines()[0]
    data = rows or ["rs1\trs1\t1\t*\t0.1\t100\tA/G\t0.3" + "\tNA" * 9 + "\t0.5"]
    comments = [f"# comment {i}" for i in range(lines_before_header)]
    return "\n".join([*comments, header, *data]) + "\n"


def test_comment_lines_before_a_legacy_header_are_not_data(tmp_path):
    # Arrange
    path = tmp_path / "annot.txt"
    path.write_text(legacy_text(lines_before_header=2))

    # Act
    markers, report = annotation.read_annotation(path)

    # Assert
    assert markers.frame["id"].to_list() == ["rs1"]
    assert report.total_lines == 1


@pytest.mark.divergence(66)
def test_a_short_legacy_row_stops_the_read_and_names_its_line(tmp_path):
    # Arrange
    path = tmp_path / "annotShort.txt"
    full = "rs1\trs1\t1\t*\t0.1\t100\tA/G\t0.3" + "\tNA" * 9 + "\t0.5"
    path.write_text(
        legacy_text(rows=[full, "rs2\trs2\t1\t*\t0.2\t200\tA/G\t0.3", full])
    )

    # Act and assert
    with pytest.raises(InputError, match=r"annotShort\.txt.*line 3"):
        annotation.read_annotation(path)


@pytest.mark.parametrize("ending", ["\n", "\r\n"])
def test_a_bare_carriage_return_in_a_comment_line_does_not_hide_rows(tmp_path, ending):
    # Arrange
    header = LEGACY.read_text().splitlines()[0]
    row = "rs{}\trs{}\t1\t*\t0.1\t100\tA/G\t0.3" + "\tNA" * 9 + "\t0.5"
    lines = ["# a\r# b", header, row.format(1, 1), row.format(2, 2)]
    path = tmp_path / "annotCr.txt"
    path.write_bytes(ending.join(lines).encode() + ending.encode())

    # Act
    markers, _ = annotation.read_annotation(path)

    # Assert
    assert markers.frame["id"].to_list() == ["rs1", "rs2"]


def test_a_comment_ending_in_a_bare_carriage_return_before_the_header(tmp_path):
    # Arrange
    header = LEGACY.read_text().splitlines()[0]
    row = "rs{}\trs{}\t1\t*\t0.1\t100\tA/G\t0.3" + "\tNA" * 9 + "\t0.5"
    path = tmp_path / "annotCr2.txt"
    text = f"# a\r{header}\n{row.format(1, 1)}\n{row.format(2, 2)}\n"
    path.write_bytes(text.encode())

    # Act
    markers, _ = annotation.read_annotation(path)

    # Assert
    assert markers.frame["id"].to_list() == ["rs1", "rs2"]


def test_a_unit_separator_byte_in_a_field_reads_normally(tmp_path):
    # Arrange
    header = LEGACY.read_text().splitlines()[0]
    row = "rs{}\trs{}\t1\t*\t0.1\t100\tA/G\t0.3" + "\tNA" * 9 + "\t0.5"
    path = tmp_path / "annotUs.txt"
    path.write_text(
        f"{header}\n{row.format(1, 1)}\n{row.format(2, 2).replace('rs2', 'r\x1fs2', 1)}\n"
    )

    # Act
    markers, _ = annotation.read_annotation(path)

    # Assert
    assert markers.frame.height == 2


ILLUMINA_HEADER = (
    "Probe_set_ID\trs_name\tChrom\tStrand\tHapMapII_genetic_map_position\t"
    "physical_position_build37\tSNP_type\tallele_frequencies_CEU\tASW\tCHB\tCHD\t"
    "GIH\tJPT\tLWK\tMEX\tMKK\tTSI\tYRI"
)
ILLUMINA_ROW = "rs1\trs1\t1\t*\t0.1\t1000\tA/G\t0.3" + "\tNA" * 10


def test_annotation_with_a_header_and_no_rows_reads_as_empty(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "annot610.txt"
    path.write_text(ILLUMINA_HEADER + "\n")

    # Act
    markers, report = annotation.read_annotation(path)

    # Assert
    assert markers.frame.height == 0
    assert report.total_lines == 0


@pytest.mark.parametrize("ending", ["\r", "\r\n"])
def test_annotation_with_rows_and_cr_line_endings(tmp_path: Path, ending: str) -> None:
    # Arrange
    path = tmp_path / "annot610.txt"
    path.write_bytes(ending.join([ILLUMINA_HEADER, ILLUMINA_ROW, ""]).encode())

    # Act
    try:
        markers, _ = annotation.read_annotation(path)
    except InputError as caught:
        # Assert: a CR-only file is refused with a message that names the cause.
        assert ending == "\r"
        assert "CR only" in str(caught)
        assert str(path) in str(caught)
        return

    # Assert
    assert markers.frame.height == 1


@pytest.mark.parametrize(
    "text",
    ["H\rR\rR\n", "H\rR\rR"],
)
def test_annotation_with_any_bare_cr_is_refused(tmp_path: Path, text: str) -> None:
    # Arrange
    path = tmp_path / "annot610.txt"
    path.write_bytes(
        text.replace("H", ILLUMINA_HEADER).replace("R", ILLUMINA_ROW).encode()
    )

    # Act
    with pytest.raises(InputError, match="CR only"):
        annotation.read_annotation(path)

    # Assert: the message names the file.


def test_crlf_annotation_with_a_stray_cr_stops_on_its_columns(tmp_path: Path) -> None:
    # Arrange: this file reaches the reader, which sees a row that is too long.
    path = tmp_path / "annot610.txt"
    text = f"{ILLUMINA_HEADER}\r\n{ILLUMINA_ROW}\r{ILLUMINA_ROW}\r\n"
    path.write_bytes(text.encode())

    # Act
    with pytest.raises(InputError, match="columns"):
        annotation.read_annotation(path)

    # Assert: the message names the file.


@pytest.mark.parametrize("tail", ["\n\n", "\r\n\r\n", "\n  \n", "\n\n\n\n"], ids=repr)
def test_annotation_with_a_header_and_blank_lines_reads_as_empty(
    tmp_path: Path, tail: str
) -> None:
    # Arrange
    path = tmp_path / "annot610.txt"
    path.write_bytes((ILLUMINA_HEADER + tail).encode())

    # Act
    markers, report = annotation.read_annotation(path)

    # Assert
    assert markers.frame.height == 0
    assert report.total_lines == 0
