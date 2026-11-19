"""Tests for reading BED intervals and testing positions against them."""

import gzip
from pathlib import Path

import numpy as np
import pytest
from hypothesis import given
from hypothesis import strategies as st

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.bed import in_intervals, read_bed


def test_bed_intervals_become_closed_one_based_ranges(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "callable.bed"
    path.write_text("chr1\t99\t200\tCALLABLE\nchr1\t300\t310\nchr23\t0\t5\n")

    # Act
    intervals = read_bed(path)

    # Assert
    np.testing.assert_array_equal(intervals["1"][0], [100, 301])
    np.testing.assert_array_equal(intervals["1"][1], [200, 310])
    assert set(intervals) == {"1", "X"}


def test_compressed_bed_skips_header_comment_and_blank_lines(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "callable.bed.gz"
    text = "browser position chr1\ntrack name=x\n# note\n\n1\t0\t10\nchr1\t20\t30\n"
    path.write_bytes(gzip.compress(text.encode()))

    # Act
    intervals = read_bed(path)

    # Assert
    np.testing.assert_array_equal(intervals["1"][0], [1, 21])
    np.testing.assert_array_equal(intervals["1"][1], [10, 30])


def test_empty_bed_has_no_intervals(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "empty.bed"
    path.write_text("")

    # Act
    intervals = read_bed(path)

    # Assert
    assert intervals == {}


def test_malformed_bed_line_is_an_error(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "bad.bed"
    path.write_text("chr1\t0\t10\nchr1 20 30\n")

    # Act / Assert
    with pytest.raises(InputError, match="1 lines"):
        read_bed(path)


def test_positions_in_overlapping_and_nested_intervals() -> None:
    # Arrange: unsorted, with 5-8 nested inside 1-20
    first = np.array([30, 1, 5])
    last = np.array([40, 20, 8])
    pos = np.array([0, 1, 10, 20, 21, 29, 30, 40, 41])

    # Act
    inside = in_intervals(pos, first, last)

    # Assert
    np.testing.assert_array_equal(
        inside, [False, True, True, True, False, False, True, True, False]
    )


def test_no_intervals_hold_no_positions() -> None:
    # Arrange
    empty = np.array([], dtype=np.int64)

    # Act
    inside = in_intervals(np.array([1, 2]), empty, empty)

    # Assert
    np.testing.assert_array_equal(inside, [False, False])


@given(
    st.lists(st.tuples(st.integers(0, 60), st.integers(0, 20)), min_size=1, max_size=8),
    st.lists(st.integers(-5, 90), min_size=1, max_size=30),
)
def test_in_intervals_matches_a_direct_check(
    spans: list[tuple[int, int]], positions: list[int]
) -> None:
    # Arrange
    first = np.array([start for start, _ in spans])
    last = np.array([start + length for start, length in spans])
    pos = np.array(positions)

    # Act
    inside = in_intervals(pos, first, last)

    # Assert
    expected = [any(a <= p <= b for a, b in zip(first, last)) for p in positions]
    assert inside.tolist() == expected
