"""Tests for the shared data model helpers."""

import numpy as np
import polars as pl

from pylinkdatagen.model import AnnotationFormat, Genotypes, Markers, subset_rows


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


def test_name_column_follows_the_layout() -> None:
    # Act / Assert
    assert markers(["a"]).name_column == "id"
    assert markers(["a"], AnnotationFormat.ILLUMINA_LEGACY).name_column == "rsid"
