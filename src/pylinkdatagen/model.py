"""In-memory data model shared by every stage: markers, genotypes, pedigree, samples."""

from dataclasses import dataclass
from enum import StrEnum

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
    frequencies also appear as read, under the same name with `TEXT_SUFFIX`.
    """

    frame: pl.DataFrame
    format: AnnotationFormat
    freq_allele: str = "A"


@dataclass(frozen=True)
class Genotypes:
    """Genotype calls, markers by samples, coded -1 (missing), 0, 1, 2."""

    marker_ids: np.ndarray
    sample_ids: tuple[tuple[str, str], ...]
    calls: np.ndarray


@dataclass(frozen=True)
class AlleleCalls:
    """Raw allele-pair calls (such as `AG`, `--`) before recoding to 0/1/2."""

    marker_ids: np.ndarray
    sample_ids: tuple[tuple[str, str], ...]
    calls: np.ndarray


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
