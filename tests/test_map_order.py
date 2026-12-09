"""Tests for the check that genetic positions rise along each chromosome."""

import polars as pl
import pytest

from pylinkdatagen.errors import InputError
from pylinkdatagen.map_order import require_map_order


def markers(cm: list[float | None], ids: list[str] | None = None) -> pl.DataFrame:
    """Chromosome 1 markers every 1 kb with the given cM values."""
    pos = [1_000 * (i + 1) for i in range(len(cm))]
    return pl.DataFrame(
        {
            "id": ids or [f"1:{p}:A:G" for p in pos],
            "chrom": ["1"] * len(cm),
            "pos": pos,
            "cm": cm,
        },
        schema_overrides={"cm": pl.Float64},
    )


def test_nan_genetic_position_counts_as_missing() -> None:
    # Arrange
    frame = markers([0.1, float("nan"), 0.3])

    # Act / Assert
    with pytest.raises(InputError, match=r"1:2000:A:G at 1:2000 .*no genetic position"):
        require_map_order(frame, "annotation")


def test_markers_at_one_position_are_checked_in_id_order() -> None:
    # Arrange
    frame = markers([1.0, 1.1], ids=["1:5000:A:G", "1:5000:A:C"]).with_columns(
        pl.lit(5_000, dtype=pl.Int64).alias("pos")
    )

    # Act / Assert
    with pytest.raises(InputError) as raised:
        require_map_order(frame, "annotation")
    message = str(raised.value)
    assert "marker 1:5000:A:G at 1:5000 (1.0 cM) has a smaller" in message
    assert "marker 1:5000:A:C at 1:5000 (1.1 cM)" in message


def test_error_prints_genetic_positions_in_full() -> None:
    # Arrange
    frame = markers([150.0004, 150.0001])

    # Act / Assert
    with pytest.raises(InputError, match=r"\(150\.0001 cM\).*\(150\.0004 cM\)"):
        require_map_order(frame, "annotation")


def test_each_chromosome_starts_afresh() -> None:
    # Arrange
    frame = pl.concat(
        [
            markers([1.0, 2.0]),
            pl.DataFrame(
                {"id": ["X:10:A:G"], "chrom": ["X"], "pos": [10], "cm": [0.5]}
            ),
        ]
    )

    # Act
    require_map_order(frame, "annotation")

    # Assert: no error was raised


def test_map_points_without_ids_are_named_by_location() -> None:
    # Arrange
    frame = markers([0.0, 2.0, 1.0]).drop("id")

    # Act / Assert
    with pytest.raises(InputError, match=r"map\.txt: point at 1:3000 \(1\.0 cM\)"):
        require_map_order(frame, "map.txt")
