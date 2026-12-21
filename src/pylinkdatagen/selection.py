"""Sort markers into chromosomes and select one marker per genetic-map bin.

Follows r997 `split_snps_to_chromos` and `print_ordered_snps` (linkdatagen.pl
L3887-4033) and `select_per_bin` (L4040-4390), with ties broken as in the
`r997-tiebreak` oracle: markers at the same position by ID, and markers of equal
heterozygosity by position. Bug 1 (`minDist 0` selects nothing) is fixed; bug 4 (the
last marker of a chromosome binned alone) is reproduced when `last_marker_alone` is
set, which only the oracle tests do. Their tables are written by `selection_tables`.
"""

import random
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


class SeededUniform:
    """A reproducible `Uniform` on Python's Mersenne Twister, the same on every platform."""

    def __init__(self, seed: int) -> None:
        self._random = random.Random(seed)

    def rand(self, n: float = 1.0) -> float:
        """The next value, uniform on [0, n)."""
        return n * self._random.random()


@dataclass(frozen=True)
class OrderedMarkers:
    """Markers sorted by chromosome number (1 to 23, or `OTHER`), position and ID.

    `starts[c - 1]` is the first row of chromosome c, `starts[23]` of other ones.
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
        if chrom == OTHER:
            return range(int(self.starts[X_CHROMOSOME]), len(self.chromosome))
        if not 1 <= chrom <= X_CHROMOSOME:
            raise ValueError(f"chromosome number must be 1 to 23 or OTHER, not {chrom}")
        return range(int(self.starts[chrom - 1]), int(self.starts[chrom]))

    def present(self) -> set[int]:
        return {chrom for chrom in range(1, X_CHROMOSOME + 1) if self.rows(chrom)}


@dataclass(frozen=True)
class Bin:
    """One bin of the r997 bin walk. `chosen` is None when no candidate qualifies.

    r997 labels the bin `(upper - binsize, upper)`, one bin width beyond its rows.
    """

    chrom: int
    upper: float
    rows: range
    chosen: int | None


@dataclass(frozen=True)
class Selection:
    """Rows chosen from the ordered markers, with the bins they came from.

    With `binsize` 0 every marker is kept and `bins` is empty.
    """

    rows: np.ndarray
    het: np.ndarray
    bins: tuple[Bin, ...]
    chromosomes: tuple[int, ...]
    binsize: float
    min_dist: float
    random: bool


def marker_order(frame: pl.DataFrame) -> pl.DataFrame:
    """Rows by chromosome number, position (missing as 0), then ID, ties stable."""
    return frame.sort(
        chromosome_rank(pl.col("chrom")),
        pl.col("pos").fill_null(0),
        "id",
        maintain_order=True,
    )


def sort_markers(
    markers: Markers, regions: Collection[str] | None = None
) -> OrderedMarkers:
    """Order markers as `marker_order` does, keeping the source rows."""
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
    p = pl.col(pop)
    return markers.frame.select(stats.heterozygosity(p).alias("het"))["het"].to_numpy()


def default_min_dist(binsize: float) -> float:
    """r997's `-minDist` default: half the bin size, at most 0.2 cM."""
    return min(binsize * 0.5, 0.2)


def bin_walk(
    cm: list[float], binsize: float, last_marker_alone: bool
) -> Iterator[tuple[float, int, int]]:
    """r997's walk over one chromosome's bins, as `(upper, start, stop)` row spans.

    A gap yields empty bins. `last_marker_alone` reproduces bug 4.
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
    """The most heterozygous row (earliest on ties) `min_dist` cM past `last_cm`.

    With `min_dist` 0 any position qualifies (bug 1 fixed).
    """
    ranked = sorted(rows, key=lambda j: (-het[j], j))
    if min_dist <= 0:
        return ranked[0] if ranked else None
    return next((j for j in ranked if cm[j] - last_cm >= min_dist), None)


def random_candidate(
    rows: range, cm: list[float], last_cm: float, min_dist: float, rng: Uniform
) -> int | None:
    """A uniform choice among rows from the first one `min_dist` past `last_cm` on.

    Draws `int(rng.rand(k))` for k eligible rows, and nothing when none is eligible.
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

    The most heterozygous one, or with `random` a uniform choice. `binsize` 0 keeps
    every marker, including those on other chromosomes.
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
