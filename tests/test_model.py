"""Tests for the shared data model helpers."""

import numpy as np
import polars as pl

from pylinkdatagen.model import (
    AnnotationFormat,
    Genotypes,
    Markers,
    SampleMap,
    subset_rows,
)


def markers(ids: list[str], fmt: AnnotationFormat = AnnotationFormat.AFFY) -> Markers:
    frame = pl.DataFrame({"id": ids, "rsid": [f"rs{i}" for i in range(len(ids))]})
    return Markers(frame=frame, format=fmt, freq_allele="B")


def test_subset_rows_keeps_markers_and_genotypes_aligned() -> None:
    # Arrange
    m = markers(["a", "b", "c"])
    g = Genotypes(pl.Series(["a", "b", "c"]), (("F", "1"),), np.array([[0], [1], [2]]))

    # Act
    kept_markers, kept = subset_rows(m, g, np.array([True, False, True]))

    # Assert
    assert kept_markers.frame["id"].to_list() == ["a", "c"]
    assert kept_markers.freq_allele == "B"
    assert kept.marker_ids.to_list() == ["a", "c"]
    np.testing.assert_array_equal(kept.calls, [[0], [2]])


def test_duplicate_id_names_the_first_repeat() -> None:
    # Act / Assert
    assert markers(["a", "b", "b"]).duplicate_id() == "b"
    assert markers(["a", "b"]).duplicate_id() is None


def test_sample_map_genotyped_mask_marks_rows_with_a_column() -> None:
    # Arrange
    samples = SampleMap(columns=(0, 3, 0, 1))

    # Act
    mask = samples.genotyped_mask()

    # Assert
    assert mask.tolist() == [False, True, False, True]


def test_sample_map_column_of_row_uses_the_place_in_genotyped() -> None:
    # Arrange: a whichSamplesFile can give columns that are not 1..n.
    samples = SampleMap(columns=(0, 7, 0, 2, 5))

    # Act
    columns = samples.column_of_row()

    # Assert
    assert columns.tolist() == [-1, 0, -1, 1, 2]


def test_sample_map_columns_of_keeps_genotyped_rows_only() -> None:
    # Arrange
    samples = SampleMap(columns=(1, 0, 2, 3))

    # Act
    columns = samples.columns_of(np.array([1, 3]))

    # Assert
    assert columns.tolist() == [2]
