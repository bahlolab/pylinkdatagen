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
        "1\t2\t3\n4\t5\n7\t8\t9\n",
        "1\t2\t3\n\n7\t8\t9\n",
        "1\t2\t3\n4\tNA\t6\n7\t8\t9",
        "",
    ],
    ids=["plain", "short-row", "blank-line", "null-token-no-newline", "no-rows"],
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
    "text",
    ["1\t2\n4\t5\t6\n", "\n1\t2\n", "1\t2\t3\t4\n"],
    ids=["short", "short-after-blank-line", "long"],
)
def test_first_row_with_the_wrong_column_count_is_an_input_error(
    tmp_path: Path, text: str
) -> None:
    # Arrange
    path = tmp_path / "data.tsv"
    path.write_text(text)

    # Act / Assert
    with pytest.raises(InputError, match=r"data\.tsv: the first data row has \d"):
        read(path, block_bytes=1)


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


@pytest.mark.parametrize("block_bytes", [0, -1])
def test_block_size_below_one_is_rejected(tmp_path: Path, block_bytes: int) -> None:
    # Arrange
    path = tmp_path / "data.tsv"
    path.write_text("1\t2\t3\n")

    # Act / Assert
    with pytest.raises(ValueError, match="block_bytes must be at least 1"):
        read(path, block_bytes=block_bytes)
