"""Sort markers into chromosomes and select one marker per genetic-map bin.

Follows r997 `split_snps_to_chromos` and `print_ordered_snps` (linkdatagen.pl
L3887-4033) and `select_per_bin` (L4040-4390), with ties broken as in the
`r997-tiebreak` oracle: markers at the same position by ID, and markers of equal
heterozygosity by position. Bug 1 (`minDist 0` selects nothing) is fixed; bug 4 (the
last marker of a chromosome binned alone) is reproduced when `last_marker_alone` is
set, which only the oracle tests do. Their tables are written by `selection_tables`.
"""

from collections.abc import Collection, Iterator
from dataclasses import dataclass
from typing import Protocol

import numpy as np
import polars as pl

from pylinkdatagen import stats
from pylinkdatagen.chromosomes import (
    OTHER,
    X_CHROMOSOME,
    chromosome_rank,
    included_chromosomes,
)
from pylinkdatagen.errors import InputError
from pylinkdatagen.model import Genotypes, Markers


class Uniform(Protocol):
    """A source of uniform numbers, called as Perl's `rand(n)`."""

    def rand(self, n: float = 1.0) -> float: ...


@dataclass(frozen=True)
class OrderedMarkers:
    """Markers sorted by chromosome number, position and ID.

    `chromosome[i]` is the r997 chromosome number of row i of `markers.frame`: 1 to
    22, 23 for X, or `OTHER`. `included` lists the chromosomes from 1 to 23 that
    regions leave in the output, in order. `source_rows[i]` is the row of the
    unsorted markers that became row i. `starts[c - 1]` is the first row of
    chromosome c (1 to 23), and `starts[23]` is the first row of other chromosomes.
    """

    markers: Markers
    chromosome: np.ndarray
    included: tuple[int, ...]
    source_rows: np.ndarray
    starts: np.ndarray

    def genotypes(self, genotypes: Genotypes) -> Genotypes:
        """Genotypes row-aligned with the unsorted markers, put in sorted order."""
        return genotypes.take(self.source_rows)

    def rows(self, chrom: int) -> range:
        """The rows of chromosome 1 to 23, or of `OTHER`, which are contiguous."""
        if chrom == OTHER:
            return range(int(self.starts[X_CHROMOSOME]), len(self.chromosome))
        if not 1 <= chrom <= X_CHROMOSOME:
            raise ValueError(f"chromosome number must be 1 to 23 or OTHER, not {chrom}")
        return range(int(self.starts[chrom - 1]), int(self.starts[chrom]))

    def present(self) -> set[int]:
        """The chromosomes from 1 to 23 that have at least one marker."""
        return {chrom for chrom in range(1, X_CHROMOSOME + 1) if self.rows(chrom)}


@dataclass(frozen=True)
class Bin:
    """One bin of the r997 bin walk.

    `rows` are the candidate rows of the ordered markers. `upper` is r997's running
    bin end after the bin closes; r997 labels the bin `(upper - binsize, upper)`,
    one bin width beyond the interval its candidates come from. `chosen` is the
    selected row, or None when the bin is empty or no candidate is far enough from
    the previous selection.
    """

    chrom: int
    upper: float
    rows: range
    chosen: int | None


@dataclass(frozen=True)
class Selection:
    """Markers chosen from the ordered markers, with the bins they came from.

    `rows` index `OrderedMarkers.markers.frame` in selection order, and `het` holds
    their heterozygosity. With `binsize` 0 every marker is kept and `bins` is empty.
    """

    rows: np.ndarray
    het: np.ndarray
    bins: tuple[Bin, ...]
    chromosomes: tuple[int, ...]
    binsize: float
    min_dist: float
    random: bool


def marker_order(frame: pl.DataFrame) -> pl.DataFrame:
    """Rows in r997's output order: chromosome number, position, then ID.

    Other chromosomes come after X. A missing position sorts as 0, as Perl compares
    it, and ties keep their input order.
    """
    return frame.sort(
        chromosome_rank(pl.col("chrom")),
        pl.col("pos").fill_null(0),
        "id",
        maintain_order=True,
    )


def sort_markers(
    markers: Markers, regions: Collection[str] | None = None
) -> OrderedMarkers:
    """Order markers by chromosome number, then position, then ID.

    Markers on other chromosomes come last. A missing position sorts as 0, as Perl
    compares it.
    """
    frame = marker_order(
        markers.frame.with_columns(
            pl.int_range(pl.len(), dtype=pl.Int64).alias("_source")
        )
    )
    # Other chromosomes sort after X, then are renumbered OTHER.
    chromosome = (
        frame.select(chromosome_rank(pl.col("chrom"))).to_series().to_numpy().copy()
    )
    starts = np.searchsorted(chromosome, np.arange(1, X_CHROMOSOME + 2))
    chromosome[chromosome > X_CHROMOSOME] = OTHER
    source_rows = frame["_source"].to_numpy()
    frame = frame.drop("_source")
    return OrderedMarkers(
        markers=markers.with_frame(frame),
        chromosome=chromosome,
        included=included_chromosomes(regions),
        source_rows=source_rows,
        starts=starts,
    )


def heterozygosity(markers: Markers, pop: str) -> np.ndarray:
    """`2p(1 - p)` from population `pop`'s allele frequency."""
    p = pl.col(pop)
    return markers.frame.select(stats.heterozygosity(p).alias("het"))["het"].to_numpy()


def default_min_dist(binsize: float) -> float:
    """r997's `-minDist` default: half the bin size, at most 0.2 cM."""
    return min(binsize * 0.5, 0.2)


def bin_walk(
    cm: list[float], binsize: float, last_marker_alone: bool
) -> Iterator[tuple[float, int, int]]:
    """r997's walk over one chromosome's bins, as `(upper, start, stop)` row spans.

    Markers are added while their cM is below the running bin end, which grows by
    `binsize` each time a bin closes, so a gap yields empty bins. With
    `last_marker_alone` (bug 4) a bin closes on reaching the last marker, which then
    forms a bin of its own.
    """
    if binsize <= 0:
        raise ValueError(f"bin size must be positive, not {binsize}")
    n = len(cm)
    keep_until = n - 1 if last_marker_alone else n
    upper = binsize
    start = j = 0
    while j < n:
        if cm[j] < upper:
            j += 1
            if j < keep_until:
                continue
        upper += binsize
        yield upper, start, j
        start = j


def best_candidate(
    rows: range, het: list[float], cm: list[float], last_cm: float, min_dist: float
) -> int | None:
    """The most heterozygous row at least `min_dist` cM past `last_cm`.

    Ties go to the earlier row. With `min_dist` 0 the most heterozygous row is taken
    whatever its position (bug 1 fixed).
    """
    ranked = sorted(rows, key=lambda j: (-het[j], j))
    if min_dist <= 0:
        return ranked[0] if ranked else None
    return next((j for j in ranked if cm[j] - last_cm >= min_dist), None)


def random_candidate(
    rows: range, cm: list[float], last_cm: float, min_dist: float, rng: Uniform
) -> int | None:
    """A uniform choice among rows from the first one `min_dist` past `last_cm` on.

    Draws `int(rng.rand(k))` for k eligible rows, as r997 does, and draws nothing
    when no row is eligible.
    """
    first = next((j for j in rows if cm[j] - last_cm >= min_dist), None)
    if first is None:
        return None
    return first + int(rng.rand(rows.stop - first))


def select_chromosome(
    chrom: int,
    span: range,
    cm: list[float],
    het: list[float],
    binsize: float,
    min_dist: float,
    rng: Uniform | None,
    last_marker_alone: bool,
) -> list[Bin]:
    """Walk one chromosome's bins and choose a marker from each."""
    bins = []
    last_cm = 0.0
    walk = bin_walk(cm[span.start : span.stop], binsize, last_marker_alone)
    for upper, start, stop in walk:
        rows = range(span.start + start, span.start + stop)
        # Both helpers return None for an empty bin, and draw no random number.
        chosen = (
            random_candidate(rows, cm, last_cm, min_dist, rng)
            if rng is not None
            else best_candidate(rows, het, cm, last_cm, min_dist)
        )
        if chosen is not None:
            last_cm = cm[chosen]
        bins.append(Bin(chrom, upper, rows, chosen))
    return bins


def map_positions(markers: Markers) -> list[float]:
    """cM positions, with missing ones as 0 as Perl numifies them."""
    cm = markers.frame["cm"].fill_null(0.0)
    if cm.is_nan().any():
        raise InputError("Genetic map positions must not be NaN.")
    return cm.to_list()


def select_markers(
    ordered: OrderedMarkers,
    pop: str,
    binsize: float,
    min_dist: float,
    random: Uniform | None = None,
    last_marker_alone: bool = False,
) -> Selection:
    """Choose one marker per bin of `binsize` cM on each included chromosome.

    By default the most heterozygous marker at least `min_dist` cM past the previous
    selection on its chromosome is chosen; with `random` a uniform choice is made
    among the markers past that distance. `binsize` 0 keeps every marker, including
    those on other chromosomes, as r997 does.
    """
    if binsize < 0 or min_dist < 0:
        raise InputError("bin size and minimum distance must not be negative")
    het = heterozygosity(ordered.markers, pop)
    if binsize == 0:
        rows = np.arange(len(het))
        return Selection(rows, het, (), ordered.included, binsize, min_dist, False)
    cm = map_positions(ordered.markers)
    het_list = het.tolist()
    bins = [
        b
        for chrom in ordered.included
        for b in select_chromosome(
            chrom,
            ordered.rows(chrom),
            cm,
            het_list,
            binsize,
            min_dist,
            random,
            last_marker_alone,
        )
    ]
    rows = np.array([b.chosen for b in bins if b.chosen is not None], dtype=np.int64)
    return Selection(
        rows,
        het[rows],
        tuple(bins),
        ordered.included,
        binsize,
        min_dist,
        random is not None,
    )
