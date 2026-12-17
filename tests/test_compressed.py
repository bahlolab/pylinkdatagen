"""Tests for reading delimited files in blocks."""

import gzip
from pathlib import Path

import polars as pl
import pytest

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.compressed import read_tsv_blocks

SCHEMA = {"a": pl.String, "b": pl.String, "c": pl.String}


def read(path: Path, block_bytes: int, skip_lines: int = 0) -> pl.DataFrame:
    return read_tsv_blocks(
        path,
        skip_lines=skip_lines,
        schema=SCHEMA,
        null_values=["NA", ""],
        convert=lambda block: block,
        block_bytes=block_bytes,
    )


@pytest.mark.parametrize(
    "text",
    [
        "1\t2\t3\n4\t5\t6\n7\t8\t9\n",
        "1\t2\t3\n\n7\t8\t9\n",
        "1\t2\t3\n4\tNA\t6\n7\t8\t9",
        "",
    ],
    ids=["plain", "blank-line", "null-token-no-newline", "no-rows"],
)
@pytest.mark.parametrize("compressed", [False, True])
def test_blocks_give_the_same_frame_wherever_they_end(
    tmp_path: Path, text: str, compressed: bool
) -> None:
    # Arrange
    path = tmp_path / "data.tsv"
    if compressed:
        path.write_bytes(gzip.compress(("#header\n" + text).encode()))
    else:
        path.write_text("#header\n" + text)

    # Act
    whole = read(path, block_bytes=10**9, skip_lines=1)
    tiny = read(path, block_bytes=1, skip_lines=1)

    # Assert
    assert tiny.rows() == whole.rows()
    assert tiny.columns == list(SCHEMA)


@pytest.mark.parametrize(
    ("text", "line"),
    [
        ("1\t2\n4\t5\t6\n", 2),
        ("\n1\t2\n", 3),
        ("1\t2\t3\t4\n", 2),
        ("1\t2\t3\n4\t5\t6\n7\t8\n", 4),
        ("1\t2\t3\n4\t5\t6\t7\n8\t9\t0\n", 3),
        ("1\t2\t3\n4\t5\t6\n7\t8", 4),
    ],
    ids=[
        "short-first",
        "short-after-blank-line",
        "long-first",
        "short-last",
        "long-middle",
        "cut-in-the-last-line",
    ],
)
@pytest.mark.parametrize("block_bytes", [1, 12, 10**9])
def test_row_with_the_wrong_column_count_is_an_input_error_with_its_line(
    tmp_path: Path, text: str, line: int, block_bytes: int
) -> None:
    # Arrange: one header line, so the first data row is line 2 of the file.
    path = tmp_path / "data.tsv"
    path.write_text("#header\n" + text)

    # Act / Assert
    with pytest.raises(InputError, match=rf"data\.tsv: line {line} has \d columns"):
        read(path, block_bytes=block_bytes, skip_lines=1)


def test_compressed_file_that_ends_early_is_an_input_error(tmp_path: Path) -> None:
    # Arrange: a gzip file without its last bytes, as an interrupted copy leaves it.
    rows = "".join(f"{n}\t{n}\t{n}\n" for n in range(2000))
    whole = gzip.compress(rows.encode())
    path = tmp_path / "data.tsv.gz"
    path.write_bytes(whole[: len(whole) // 2])

    # Act / Assert
    with pytest.raises(InputError, match=r"data\.tsv\.gz: .*cut short or damaged"):
        read(path, block_bytes=10**9)


def test_value_of_the_wrong_type_is_an_input_error_that_names_the_file(
    tmp_path: Path,
) -> None:
    # Arrange
    path = tmp_path / "data.tsv"
    path.write_text("1\t0.5\n2\t.\n")

    # Act / Assert
    with pytest.raises(InputError, match=r"data\.tsv: .*'b'"):
        read_tsv_blocks(
            path,
            skip_lines=0,
            schema={"a": pl.String, "b": pl.Float64},
            null_values=["NA", ""],
            convert=lambda block: block,
        )


def test_value_that_the_conversion_rejects_is_an_input_error(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "data.tsv"
    path.write_text("1\t2\t3\nx\t5\t6\n")

    # Act / Assert
    with pytest.raises(InputError, match=r"data\.tsv: .*'a'"):
        read_tsv_blocks(
            path,
            skip_lines=0,
            schema=SCHEMA,
            null_values=["NA", ""],
            convert=lambda block: block.with_columns(pl.col("a").cast(pl.Int64)),
        )


@pytest.mark.parametrize("block_bytes", [0, -1])
def test_block_size_below_one_is_rejected(tmp_path: Path, block_bytes: int) -> None:
    # Arrange
    path = tmp_path / "data.tsv"
    path.write_text("1\t2\t3\n")

    # Act / Assert
    with pytest.raises(ValueError, match="block_bytes must be at least 1"):
        read(path, block_bytes=block_bytes)
