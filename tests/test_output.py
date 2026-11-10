"""Tests for atomic output writing."""

import gzip
from pathlib import Path

from pylinkdatagen.io.output import part_path, write_lines, write_text


def test_write_lines_adds_terminators_and_leaves_no_part_file(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "table.txt"

    # Act
    write_lines(path, ["a", "b"], header="H")

    # Assert
    assert path.read_text() == "H\na\nb\n"
    assert not part_path(path).exists()


def test_write_text_can_compress(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "file.gz"

    # Act
    write_text(path, "as given", compress=True)

    # Assert
    assert gzip.decompress(path.read_bytes()) == b"as given"
