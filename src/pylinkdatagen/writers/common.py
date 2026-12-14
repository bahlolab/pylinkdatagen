"""What every linkage-program writer takes, and r997's rules for laying out outputs.

r997 groups markers into 23 chromosome slots (`split_snps_to_chromos`, linkdatagen.pl
L3887): numbered chromosomes keep their number, names ending in X go to slot 23 and
everything else (Y, MT, XY) to slot 24, which no linkage writer prints.
"""

from collections.abc import Collection, Iterable
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.chromosomes import (
    OTHER,
    X_CHROMOSOME,
    chromosome_numbers,
    included_chromosomes,
)
from pylinkdatagen.model import AnnotationFormat, Genotypes, Markers, SampleMap

OTHER_CHROMOSOME = 24
"""Slot of Y, MT and other chromosomes without a number, never written."""


@dataclass(frozen=True)
class LinkageData:
    """Selected markers with their genotypes and the pedigree, ready for a writer.

    `markers` has one row per selected marker in output order (by slot, then
    position) with `slot` (1-23, see `linkage_chromosome`), `chrom` (as annotated),
    `name` (the marker name printed in MERLIN files), `rsid`, `cm`, `pos` and
    `freq`, the population frequency of `freq_allele`. `calls` holds the matching
    genotypes, one column per genotyped pedigree row; `genotyped[j]` is the pedigree
    row of column j. `chromosomes` lists the slots to write, in order, including any
    that have no selected markers. `stem` names the files, as in `merlin_1_<stem>.ped`.
    """

    markers: pl.DataFrame
    calls: np.ndarray
    pedigree: pl.DataFrame
    genotyped: tuple[int, ...]
    chromosomes: tuple[int, ...]
    stem: str
    freq_allele: str = "A"

    def slot_rows(self, slot: int) -> np.ndarray:
        """Rows of `markers` (and `calls`) on one chromosome slot, in order."""
        return np.flatnonzero(self.markers["slot"].to_numpy() == slot)

    def slot_markers(self, slot: int) -> pl.DataFrame:
        """`markers` on one chromosome slot, in order."""
        return self.markers[self.slot_rows(slot)]

    def written_rows(self) -> np.ndarray:
        """Rows on every slot in `chromosomes`, slot by slot: the whole-genome order."""
        return np.concatenate(
            [self.slot_rows(c) for c in self.chromosomes] or [np.array([], int)]
        )

    def calls_column(self) -> dict[int, int]:
        """Pedigree row to `calls` column, for genotyped rows."""
        return {row: column for column, row in enumerate(self.genotyped)}


def linkage_chromosome(chrom: pl.Expr) -> pl.Expr:
    """r997's chromosome slot: its chromosome number, with others in slot 24."""
    number = chromosome_numbers(chrom)
    return pl.when(number == OTHER).then(OTHER_CHROMOSOME).otherwise(number)


def output_chromosomes(
    present: Iterable[int],
    regions: Collection[str] | None = None,
    include_x: bool = True,
) -> tuple[int, ...]:
    """Slots r997's writers print files for.

    `present` are the slots holding markers before selection. An autosome is written
    when it is present and, with `-regions`, named in them. X is written when it is
    present and no regions are given, or whenever regions name X, even with no X
    markers. `include_x=False` is r997's `-noX`.
    """
    have = set(present)
    autosomes = [
        c for c in included_chromosomes(regions) if c < X_CHROMOSOME and c in have
    ]
    x_wanted = ("X" in regions) if regions else X_CHROMOSOME in have
    return tuple(autosomes + ([X_CHROMOSOME] if include_x and x_wanted else []))


def output_directory(prefix: str | None, program: str) -> Path:
    """r997's directory for a program's files: `<prefix>_<program>` or `<program>`."""
    return Path(f"{prefix}_{program}" if prefix is not None else program)


def allele_one_frequency(freq: np.ndarray, freq_allele: str) -> np.ndarray:
    """Frequency of allele 1 (A) from the annotation's frequency of `freq_allele`."""
    match freq_allele:
        case "A":
            return freq
        case "B":
            return 1 - freq
        case _:
            raise ValueError(f"frequency allele must be A or B, not {freq_allele!r}")


def marker_fields(markers: Markers, pop: str) -> pl.DataFrame:
    """The fields writers print, in r997's terms, for every annotated marker.

    `name` is the marker ID and `rsid` its field 6 (the marker ID when the layout has
    no separate rs name). Legacy Illumina markers print the rs name in both, where
    r997 prints `Probe_set_ID` (divergence 48).
    """
    legacy = markers.format is AnnotationFormat.ILLUMINA_LEGACY
    return markers.frame.select(
        linkage_chromosome(pl.col("chrom")).alias("slot"),
        "chrom",
        pl.col("id").alias("name"),
        (pl.col("id") if legacy else pl.coalesce("rsid", "id")).alias("rsid"),
        "cm",
        "pos",
        pl.col(pop).alias("freq"),
    )


def linkage_data(
    markers: Markers,
    genotypes: Genotypes,
    rows: np.ndarray,
    pedigree: pl.DataFrame,
    samples: SampleMap,
    pop: str,
    chromosomes: tuple[int, ...],
    stem: str,
) -> LinkageData:
    """Assemble a writer's input from matched markers and the selected rows.

    `markers` and `genotypes` are row-aligned (as `match.intersect` returns them);
    `rows` are the selected rows in output order. Markers on slots outside
    `chromosomes` are kept but not written.
    """
    genotyped = tuple(samples.genotyped())
    if genotypes.calls.shape[1] != len(genotyped):
        raise ValueError("genotypes need one column per genotyped pedigree row.")
    return LinkageData(
        markers=marker_fields(markers.with_frame(markers.frame[rows]), pop),
        calls=genotypes.calls[rows],
        pedigree=pedigree,
        genotyped=genotyped,
        chromosomes=chromosomes,
        stem=stem,
        freq_allele=markers.freq_allele,
    )


def individual_calls(
    data: LinkageData, rows: np.ndarray, table: np.ndarray
) -> list[str]:
    """Each pedigree row's calls at `rows` as text, all missing when ungenotyped.

    `table` gives the text of each call code + 1, missing first.
    """
    columns = data.calls_column()
    return [
        "".join(table[data.calls[rows, columns[i]] + 1].tolist())
        if i in columns
        else table[0] * len(rows)
        for i in range(data.pedigree.height)
    ]
