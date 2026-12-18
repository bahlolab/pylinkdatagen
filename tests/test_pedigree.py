import gzip
from pathlib import Path

import pytest

from pylinkdatagen.errors import InputError
from pylinkdatagen.io import pedigree

TRIO = "F 1 0 0 1 0\nF 2 0 0 2 0\nF 3 1 2 1 2\n"


def write(tmp_path: Path, text: str, name: str = "fam.ped") -> Path:
    path = tmp_path / name
    path.write_text(text)
    return path


@pytest.mark.divergence(19)
@pytest.mark.parametrize(
    ("line", "rule", "expected"),
    [
        ("FID IID PID MID SEX AFF", "auto", True),
        ("fid iid pid mid sex aff", "auto", True),
        ("FID 1 0 0 1 2", "auto", False),
        ("#FID IID PID MID SEX AFF", "auto", True),
        ("FID1 a 0 0 1 2", "auto", False),
        ("FIDO a 0 0 1 2", "auto", False),
        ("#fid iid pid mid sex aff", "auto", True),
        ("F 1 0 0 1 0", "auto", False),
        ("fam ind father mother sex aff", "legacy", True),
        ("FID2 IID PID MID SEX AFF", "legacy", False),
        ("F 1 0 0 1 0", "yes", True),
    ],
)
def test_has_header(line, rule, expected):
    # Act
    result = pedigree.has_header(line, rule)

    # Assert
    assert result is expected


def test_read_pedigree_accepts_crlf_and_header(tmp_path):
    # Arrange
    path = write(tmp_path, "FID IID PID MID SEX AFF\r\n" + TRIO.replace("\n", "\r\n"))

    # Act
    frame = pedigree.read_pedigree(path)

    # Assert
    assert frame.rows() == [
        ("F", "1", "0", "0", "1", "0"),
        ("F", "2", "0", "0", "2", "0"),
        ("F", "3", "1", "2", "1", "2"),
    ]


def test_read_pedigree_reads_gzip(tmp_path):
    # Arrange
    path = tmp_path / "fam.ped.gz"
    path.write_bytes(gzip.compress(TRIO.encode()))

    # Act
    frame = pedigree.read_pedigree(path)

    # Assert
    assert frame.equals(pedigree.read_pedigree(write(tmp_path, TRIO)))


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("F 1 0 0 1\n", r"line 1 has 5 entries instead of 6\."),
        ("F 1 0 0 3 0\n", r"(?s)line 1: .*Invalid value identified: 3"),
    ],
)
def test_read_pedigree_rejects_bad_lines(tmp_path, text, message):
    # Arrange
    path = write(tmp_path, text)

    # Act and assert
    with pytest.raises(InputError, match=message):
        pedigree.read_pedigree(path)


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("F 1 0 0 1 0\nF 3 1 0 1 0\n", "both or neither"),
        ("F 1 0 0 1 0\nF 3 1 1 1 0\n", "parents must be different"),
        ("F 3 3 2 1 0\n", r"Paternal ID \(PID\) must be different"),
        ("F 3 1 3 1 0\n", r"Maternal ID \(MID\) must be different"),
        (TRIO + "F 1 0 0 1 0\n", "Duplicate individuals.*FID = F and IID = 1"),
        ("F 2 0 0 2 0\nF 3 1 2 1 0\n", 'having a father "F 1" who can not be found'),
        (
            "F 1 0 0 2 0\nF 2 0 0 2 0\nF 3 1 2 1 0\n",
            "labelled male \\(1\\).*wrong value = 2",
        ),
        (
            "F 1 0 0 1 0\nF 2 0 0 0 0\nF 3 1 2 1 0\n",
            "labelled female \\(2\\).*wrong value = 0",
        ),
        (
            "F 1 0 0 1 0\nF 2 0 0 2 0\nG 3 1 2 1 0\n",
            'father "G 1" who can not be found',
        ),
    ],
)
def test_build_pedigree_rejects_r997_errors(tmp_path, text, message):
    # Arrange
    frame = pedigree.read_pedigree(write(tmp_path, text))

    # Act and assert
    with pytest.raises(InputError, match=message):
        pedigree.build_pedigree(frame)


@pytest.mark.divergence(34)
def test_build_pedigree_reports_errors_by_check_not_by_row(tmp_path):
    # Arrange: row 1 duplicates row 4 (r997 reports this first); row 3 lacks a mother
    text = "F 1 0 0 1 0\nF 2 0 0 2 0\nF 3 1 0 1 0\nF 1 0 0 1 0\n"
    frame = pedigree.read_pedigree(write(tmp_path, text))

    # Act and assert
    with pytest.raises(InputError, match="both or neither"):
        pedigree.build_pedigree(frame)


def test_build_pedigree_rejects_loops(tmp_path):
    # Arrange: 1 and 2 are each other's grandparent through 3 and 4.
    text = "F 1 3 4 1 0\nF 2 0 0 2 0\nF 3 1 2 1 0\nF 4 0 0 2 0\n"
    frame = pedigree.read_pedigree(write(tmp_path, text))

    # Act and assert
    with pytest.raises(InputError, match="own ancestor"):
        pedigree.build_pedigree(frame)


def test_build_pedigree_resolves_parents(tmp_path):
    # Arrange
    frame = pedigree.read_pedigree(write(tmp_path, TRIO))

    # Act
    ped = pedigree.build_pedigree(frame)

    # Assert
    assert ped.father_idx.tolist() == [-1, -1, 0]
    assert ped.mother_idx.tolist() == [-1, -1, 1]


def test_which_samples_file_reads_first_line_only(tmp_path):
    # Arrange
    path = write(tmp_path, "0 2 1\n5 5 5\n", "wsf")

    # Act
    samples = pedigree.read_which_samples_file(path)

    # Assert
    assert samples.columns == (0, 2, 1)
    assert samples.genotyped() == [1, 2]


@pytest.mark.divergence(33)
def test_which_samples_list_numbers_files_in_order(tmp_path):
    # Arrange
    path = write(tmp_path, "0\r\nA.txt\r\nB.txt\r\n", "wsl")

    # Act
    samples = pedigree.read_which_samples_list(path)

    # Assert
    assert samples.columns == (0, 1, 2)
    assert samples.files == ("0", "A.txt", "B.txt")


def test_sample_ids_follow_pedigree_order(tmp_path):
    # Arrange
    frame = pedigree.read_pedigree(write(tmp_path, TRIO))
    samples = pedigree.read_which_samples_file(write(tmp_path, "2 0 1", "wsf"))

    # Act
    ids = pedigree.sample_ids(frame, samples)

    # Assert
    assert ids == (("F", "1"), ("F", "3"))


def test_check_sample_count_reports_both_lengths(tmp_path):
    # Arrange
    frame = pedigree.read_pedigree(write(tmp_path, TRIO))
    samples = pedigree.read_which_samples_file(write(tmp_path, "0 1", "wsf"))

    # Act and assert
    with pytest.raises(InputError, match="whichsamples file = 2 pedigree file = 3"):
        pedigree.check_sample_count(frame, samples)


@pytest.mark.divergence(13)
@pytest.mark.parametrize(
    ("path", "r997", "expected"),
    [
        ("data/my.fam.ped", False, "my.fam"),
        ("data/my.fam.ped", True, "data/my"),
        ("famA.ped", True, "famA"),
    ],
)
def test_output_stem(path, r997, expected):
    # Act
    stem = pedigree.output_stem(Path(path), r997)

    # Assert
    assert stem == expected


def test_sample_names_read_iid_and_family_qualified_lines(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "names.txt.gz"
    path.write_bytes(gzip.compress(b"1 S1\n\nA 1 S2\n"))

    # Act
    names = pedigree.read_sample_names(path)

    # Assert
    assert names.name("A", "1") == "S2"
    assert names.name("B", "1") == "S1"
    assert names.name("B", "2") == "2"


@pytest.mark.parametrize("text", ["1\n", "A 1 S1 extra\n", "1 S1\n1 S2\n"])
def test_bad_sample_name_lines_are_errors(tmp_path: Path, text: str) -> None:
    # Arrange
    path = tmp_path / "names.txt"
    path.write_text(text)

    # Act / Assert
    with pytest.raises(InputError, match="line"):
        pedigree.read_sample_names(path)


@pytest.mark.parametrize(
    "name", ["fam.ped", "my-fam.v2.ped", "A_1.txt", "fam", "-fam.ped"]
)
def test_check_output_stem_accepts_ascii_letters_digits_dots_dashes_underscores(
    name: str,
) -> None:
    # Act
    pedigree.check_output_stem(Path("data") / name)

    # Assert: no exception
    assert True


@pytest.mark.divergence(62)
@pytest.mark.parametrize(
    "name", ["study genome.ped", "a*b.ped", "a$b.ped", "a;b.ped", "é.ped"]
)
def test_check_output_stem_refuses_names_that_are_unsafe_in_scripts(name: str) -> None:
    # Act
    with pytest.raises(InputError) as raised:
        pedigree.check_output_stem(Path("data") / name)

    # Assert
    assert name in str(raised.value)
    assert "ASCII" in str(raised.value)
    assert "Rename the file" in str(raised.value)


@pytest.mark.parametrize(
    "text", ["", "\n\n", "  \n\t\n", "#FID IID PAT MAT SEX PHENO\n"]
)
def test_read_pedigree_without_individual_names_the_file(
    tmp_path: Path, text: str
) -> None:
    # Arrange
    path = write(tmp_path, text)

    # Act
    with pytest.raises(InputError) as caught:
        pedigree.read_pedigree(path)

    # Assert
    assert str(caught.value) == f"Pedigree file {path} holds no individual"


def test_read_pedigree_error_names_file_and_line(tmp_path: Path) -> None:
    # Arrange
    path = write(tmp_path, "#FID IID PID MID SEX AFF\nf 1 0 0 1 2\nf 2 0 0 1\n")

    # Act
    with pytest.raises(InputError) as caught:
        pedigree.read_pedigree(path)

    # Assert
    assert f"{path} line 3 has 5 entries instead of 6." in str(caught.value)


@pytest.mark.divergence(65)
def test_read_pedigree_skips_blank_lines(tmp_path: Path) -> None:
    # Arrange
    path = write(tmp_path, "f 1 0 0 1 2\n\n  \t\nf 2 0 0 2 1\n\n")

    # Act
    frame = pedigree.read_pedigree(path)

    # Assert
    assert frame["iid"].to_list() == ["1", "2"]


def test_read_pedigree_keeps_first_individual_with_fid_prefix(tmp_path: Path) -> None:
    # Arrange
    path = write(tmp_path, "FID1 a 0 0 1 2\n")

    # Act
    frame = pedigree.read_pedigree(path)

    # Assert
    assert frame.row(0) == ("FID1", "a", "0", "0", "1", "2")


def test_read_pedigree_skips_blank_lines_before_header(tmp_path: Path) -> None:
    # Arrange
    path = write(tmp_path, "\n  \n#FID IID PID MID SEX AFF\nf 1 0 0 1 2\nf 2 0 0 1\n")

    # Act
    with pytest.raises(InputError) as caught:
        pedigree.read_pedigree(path)

    # Assert
    assert f"{path} line 5 has 5 entries" in str(caught.value)
    assert (
        pedigree.read_pedigree(write(tmp_path, "\n#FID a\nf 1 0 0 1 2\n"), "yes").height
        == 1
    )
    assert (
        pedigree.read_pedigree(write(tmp_path, "\n\nf 1 0 0 1 2\n"), "legacy").height
        == 1
    )


def test_read_pedigree_keeps_first_individual_named_fid(tmp_path: Path) -> None:
    # Arrange
    path = write(tmp_path, "FID 1 0 0 1 2\nFID 2 0 0 2 1\n")

    # Act
    frame = pedigree.read_pedigree(path)

    # Assert
    assert frame["iid"].to_list() == ["1", "2"]


def test_read_pedigree_strips_byte_order_mark(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "bom.ped"
    path.write_bytes(b"\xef\xbb\xbfFID IID PID MID SEX AFF\nf 1 0 0 1 2\n")
    bare = tmp_path / "bare.ped"
    bare.write_bytes(b"\xef\xbb\xbff 1 0 0 1 2\n")

    # Act
    frame = pedigree.read_pedigree(path)

    # Assert
    assert frame.row(0) == ("f", "1", "0", "0", "1", "2")
    assert pedigree.read_pedigree(bare)["fid"].to_list() == ["f"]


def test_read_pedigree_counts_lines_by_newline_only(tmp_path: Path) -> None:
    # Arrange
    path = write(tmp_path, "f 1 0 0 1 2\nf\x0c2 0 0 1\r\nf 3 0 0 1\n")

    # Act
    with pytest.raises(InputError) as caught:
        pedigree.read_pedigree(path)

    # Assert
    assert f"{path} line 2 has 7 entries" in str(caught.value) or "line 2" in str(
        caught.value
    )


def test_read_sample_names_strips_byte_order_mark(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "names.txt"
    path.write_bytes(b"\xef\xbb\xbfa name1\n")

    # Act
    names = pedigree.read_sample_names(path)

    # Assert
    assert names.name("f", "a") == "name1"
