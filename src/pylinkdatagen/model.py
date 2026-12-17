"""In-memory data model shared by every stage: markers, genotypes, pedigree, samples."""

import dataclasses
from dataclasses import dataclass
from enum import StrEnum
from typing import Self

import numpy as np
import polars as pl

# Populations in the legacy annotation files, in file column order.
HAPMAP_POPULATIONS = (
    "CEU",
    "ASW",
    "CHB",
    "CHD",
    "GIH",
    "JPT",
    "LWK",
    "MEX",
    "MKK",
    "TSI",
    "YRI",
)

TEXT_SUFFIX = "_text"
"""Suffix of `Markers` columns that keep a numeric column's values as read."""

MISSING = -1
"""Genotype code for a missing call; 0, 1 and 2 count copies of allele B."""


class AnnotationFormat(StrEnum):
    """Annotation layouts: the three r997 reads, and the build-agnostic version 2."""

    AFFY = "affy"
    ILLUMINA_LEGACY = "illumina_legacy"
    UNIVERSAL = "universal"
    LINKDATAGEN = "linkdatagen"


@dataclass(frozen=True)
class Markers:
    """Annotated markers in annotation-file order.

    `frame` has `id` (the key genotypes are matched on: probe ID for Affymetrix,
    rs ID otherwise), `rsid`, `chrom` (without a `chr` prefix), `pos`, `cm`,
    `allele_a`, `allele_b`, `snp_type`, `strand`, `topbot` and one frequency column
    per population. Columns a format lacks are null. Frequencies are of
    `freq_allele`, which is allele A in every legacy format. `pos`, `cm` and the
    frequencies also appear as read, under the same name with `TEXT_SUFFIX`; the
    version-2 reader keeps those copies for only the populations it is asked for,
    and never for the sex-specific maps `cm_male` and `cm_female`.
    """

    frame: pl.DataFrame
    format: AnnotationFormat
    freq_allele: str = "A"
    unfiltered_ids: frozenset[str] | None = None
    """Every marker ID of the annotation file, set by the reader of a version-2 array
    annotation that `annot from-manifest` wrote, whose filters remove some markers
    and which may name markers other than `rs123`; None otherwise."""

    def with_frame(self, frame: pl.DataFrame) -> "Markers":
        """The same layout and frequency allele over a different frame."""
        return dataclasses.replace(self, frame=frame)

    def duplicate_id(self) -> str | None:
        """The first marker ID that appears more than once, if any."""
        ids = self.frame["id"]
        duplicated = ids.filter(ids.is_duplicated())
        return duplicated[0] if len(duplicated) else None


@dataclass(frozen=True)
class MarkerCalls:
    """Calls, markers by samples, with the ID of each marker row."""

    marker_ids: pl.Series
    sample_ids: tuple[tuple[str, str], ...]
    calls: np.ndarray

    def take(self, rows: np.ndarray) -> Self:
        """The marker rows at the indices `rows`, in that order."""
        return dataclasses.replace(
            self, marker_ids=self.marker_ids.gather(rows), calls=self.calls[rows]
        )


@dataclass(frozen=True)
class Genotypes(MarkerCalls):
    """Genotype calls coded -1 (missing), 0, 1, 2."""


@dataclass(frozen=True)
class AlleleCalls(MarkerCalls):
    """Raw allele-pair calls (such as `AG`, `--`) before recoding to 0/1/2."""


@dataclass(frozen=True)
class CallTallies:
    """Per-sample counts of homozygous, heterozygous and missing calls as read."""

    hom: np.ndarray
    het: np.ndarray
    miss: np.ndarray
    total: np.ndarray


@dataclass(frozen=True)
class Pedigree:
    """Pedigree rows in file order, with parent row indices (-1 for founders)."""

    frame: pl.DataFrame
    father_idx: np.ndarray
    mother_idx: np.ndarray


@dataclass(frozen=True)
class SampleMap:
    """Which genotype column (or file) holds each pedigree row's calls.

    `columns[i]` is 0 when pedigree row i is not genotyped, otherwise a 1-based
    column of the genotype matrix after the marker ID. `files[i]` is the call file
    for row i when samples were given as a list of files.
    """

    columns: tuple[int, ...]
    files: tuple[str, ...] | None = None

    def genotyped(self) -> list[int]:
        """Pedigree rows with genotypes, in pedigree order (the output column order)."""
        return [i for i, column in enumerate(self.columns) if column != 0]

    def genotyped_mask(self) -> np.ndarray:
        """True for pedigree rows with genotypes."""
        return np.array(self.columns) != 0

    def column_of_row(self) -> np.ndarray:
        """Each row's genotype matrix column (its place in `genotyped()`), or -1."""
        typed = self.genotyped_mask()
        return np.where(typed, np.cumsum(typed) - 1, -1)

    def columns_of(self, rows: np.ndarray) -> np.ndarray:
        """Genotype matrix columns of the genotyped rows among `rows`."""
        return np.flatnonzero(np.isin(self.genotyped(), rows))


def subset_rows(
    markers: Markers, genotypes: Genotypes, keep: np.ndarray
) -> tuple[Markers, Genotypes]:
    """Row-aligned markers and genotypes, keeping the rows where `keep` is true.

    When every row is kept, the inputs are returned without a copy.
    """
    if keep.all():
        return markers, genotypes
    frame = markers.frame.filter(pl.Series(keep))
    return markers.with_frame(frame), genotypes.take(np.flatnonzero(keep))
