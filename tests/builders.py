"""Builders for small synthetic inputs shared by the unit tests."""

import polars as pl
from simulate_family import vcf_header

from pylinkdatagen.model import AnnotationFormat, Markers

__all__ = ["markers_from", "vcf_header"]


def markers_from(
    columns: dict[str, list],
    fmt: AnnotationFormat = AnnotationFormat.LINKDATAGEN,
    freq_allele: str = "B",
) -> Markers:
    """Markers over a frame built from `columns`."""
    return Markers(frame=pl.DataFrame(columns), format=fmt, freq_allele=freq_allele)
