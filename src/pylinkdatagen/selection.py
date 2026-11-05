"""Sort markers into chromosomes and select one marker per genetic-map bin.

Follows r997 `split_snps_to_chromos` and `print_ordered_snps` (linkdatagen.pl
L3887-4033) and `select_per_bin` (L4040-4390), with ties broken as in the
`r997-tiebreak` oracle: markers at the same position by ID, and markers of equal
heterozygosity by position. Bug 1 (`minDist 0` selects nothing) is fixed; bug 4 (the
last marker of a chromosome binned alone) is reproduced when `last_marker_alone` is
set, as compat mode does. The writers produce r997's table layouts, including the
malformed `missingMarkers.txt` lines of bug 7.
"""

import re
from collections.abc import Collection, Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Protocol

import numpy as np
import polars as pl

from pylinkdatagen.errors import InputError
from pylinkdatagen.formats import fixed4, perl_g
from pylinkdatagen.model import Markers
from pylinkdatagen.tables import format_field, sex_chromosome_fields, write_rows

X_CHROMOSOME = 23
"""r997 numbers chromosomes 1 to 22, then X as 23."""

OTHER = 0
"""Chromosome number for markers r997 never orders or selects (Y, MT, XY, ...)."""

ORDERED_FIELDS = 8
"""`orderedSNPs.txt` prints the first eight annotation fields of each marker."""

SEPARATOR = "-" * 25


class Uniform(Protocol):
    """A source of uniform numbers, called as Perl's `rand(n)`."""

    def rand(self, n: float = 1.0) -> float: ...


@dataclass(frozen=True)
class OrderedMarkers:
    """Markers sorted by chromosome number, position and ID.

    `chromosome[i]` is the r997 chromosome number of row i of `markers.frame`: 1 to
    22, 23 for X, or `OTHER`. `included` lists the chromosomes from 1 to 23 that
    regions leave in the output, in order.
    """

    markers: Markers
    chromosome: np.ndarray
    included: tuple[int, ...]

    def rows(self, chrom: int) -> range:
        """The rows of one chromosome, which are contiguous."""
        found = np.flatnonzero(self.chromosome == chrom)
        return range(int(found[0]), int(found[-1]) + 1) if len(found) else range(0)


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


def chromosome_number(chrom: str | None) -> int:
    """r997's chromosome number for an annotation chromosome name.

    Names with no digit are X (23) when they end in X and `OTHER` otherwise; names
    with a digit take the number at their start, as Perl numifies them.
    """
    if chrom is None:
        return OTHER
    if not re.search(r"\d", chrom):
        return X_CHROMOSOME if chrom.endswith("X") else OTHER
    found = re.match(r"\s*(\d+)", chrom)
    number = int(found[1]) if found else OTHER
    return number if 1 <= number <= X_CHROMOSOME else OTHER


def included_chromosomes(regions: Collection[str] | None) -> tuple[int, ...]:
    """Chromosomes 1 to 23 that r997 outputs given the `-regions` chromosome names."""
    if not regions:
        return tuple(range(1, X_CHROMOSOME + 1))
    return tuple(
        c
        for c in range(1, X_CHROMOSOME + 1)
        if str(c) in regions or (c == X_CHROMOSOME and "X" in regions)
    )


def sort_markers(
    markers: Markers, regions: Collection[str] | None = None
) -> OrderedMarkers:
    """Order markers by chromosome number, then position, then ID.

    Markers on other chromosomes come last. A missing position sorts as 0, as Perl
    compares it.
    """
    # Other chromosomes sort after X, then are renumbered OTHER.
    names = markers.frame["chrom"].unique().drop_nulls().to_list()
    numbers = {n: chromosome_number(n) or X_CHROMOSOME + 1 for n in names}
    frame = markers.frame.with_columns(
        pl.col("chrom")
        .replace_strict(numbers, default=X_CHROMOSOME + 1, return_dtype=pl.Int64)
        .alias("_chrom"),
        pl.col("pos").fill_null(0).alias("_pos"),
    ).sort("_chrom", "_pos", "id", maintain_order=True)
    chromosome = frame["_chrom"].to_numpy().copy()
    chromosome[chromosome > X_CHROMOSOME] = OTHER
    frame = frame.drop("_chrom", "_pos")
    return OrderedMarkers(
        markers=Markers(frame, markers.format, markers.freq_allele),
        chromosome=chromosome,
        included=included_chromosomes(regions),
    )


def heterozygosity(markers: Markers, pop: str) -> np.ndarray:
    """`2p(1 - p)` from population `pop`'s allele frequency."""
    p = pl.col(pop)
    return markers.frame.select((2 * p * (1 - p)).alias("het"))["het"].to_numpy()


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
        chosen = None
        if rows and rng is not None:
            chosen = random_candidate(rows, cm, last_cm, min_dist, rng)
        elif rows:
            chosen = best_candidate(rows, het, cm, last_cm, min_dist)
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


def write_total_counts(path: Path, ordered: OrderedMarkers) -> None:
    """`SNP_TotalCountPerChromosome.txt`: markers on each included chromosome."""
    counts = np.bincount(ordered.chromosome, minlength=X_CHROMOSOME + 1)
    rows = (f"{c}\t{counts[c]}" for c in ordered.included)
    write_rows(path, "Chr\t#_SNPs", rows)


def ordered_lines(ordered: OrderedMarkers, pop: str) -> Iterator[str]:
    """The lines of `orderedSNPs.txt` after its header."""
    fields = sex_chromosome_fields(ordered.markers, pop)
    fields = fields.select(fields.columns[:ORDERED_FIELDS]).rows()
    for chrom in ordered.included:
        span = ordered.rows(chrom)
        if not span:
            continue
        for i in span:
            yield f"{chrom}\t" + "".join(f"{format_field(v)}\t" for v in fields[i])
        yield from (SEPARATOR, str(len(span)), SEPARATOR)


def write_ordered_snps(path: Path, ordered: OrderedMarkers, pop: str) -> None:
    """`orderedSNPs.txt`: each included chromosome's markers in order, then a count."""
    header = "Chr\tSNP\tChr(annot)\tAllele\tPos(cM)\tAllele freq\tHet\trs\tbppos"
    write_rows(path, header, ordered_lines(ordered, pop))


def write_selected_snps(
    path: Path, ordered: OrderedMarkers, selection: Selection
) -> None:
    """`selectedSNPs.txt`: IDs of the selected markers.

    r997 writes these in hash order; they are written here in selection order.
    """
    ids = ordered.markers.frame["id"].gather(selection.rows)
    write_rows(path, None, ids.to_list())


def average_het(hets: np.ndarray) -> str:
    """Mean heterozygosity summed in selection order, as `%1.4f`, or `na`."""
    if len(hets) == 0:
        return "na"
    total = 0.0
    for h in hets.tolist():
        total += h
    return fixed4(total / len(hets))


def chromosome_hets(
    ordered: OrderedMarkers, selection: Selection
) -> dict[int, np.ndarray]:
    """Heterozygosity of the selected markers on each included chromosome."""
    chroms = ordered.chromosome[selection.rows]
    return {c: selection.het[chroms == c] for c in selection.chromosomes}


def write_selected_counts(
    path: Path, ordered: OrderedMarkers, selection: Selection
) -> None:
    """`SNP_SelectedCountPerChromosome.txt`: selected markers and mean heterozygosity."""
    rows = (
        f"{c}\t{len(h)}\t{average_het(h)}"
        for c, h in chromosome_hets(ordered, selection).items()
    )
    write_rows(path, "Chr\t#_SNPs\tAverage_Heterozygosity", rows)


def bin_label(upper: float, binsize: float) -> str:
    """r997's bin interval text."""
    return f"({perl_g(upper - binsize)},{perl_g(upper)})"


def missing_marker_text(b: Bin, selection: Selection) -> str:
    """What r997 writes to `missingMarkers.txt` for one bin, newlines included.

    In random mode only empty bins are reported. Otherwise an empty bin prints just
    its chromosome number with no newline (bug 7), and a bin with candidates prints
    its label, then a note when none is far enough from the previous selection.
    """
    label = bin_label(b.upper, selection.binsize)
    if selection.random:
        return "" if b.rows else f"{b.chrom}No snp in interval {label}\n"
    if not b.rows:
        return str(b.chrom)
    text = f"chr{b.chrom} bin {label}\n"
    if b.chosen is None:
        text += (
            "There is no marker in this bin with distance from previous SNP greater "
            f"than or equal to {perl_g(selection.min_dist)} cM.\n"
        )
    return text


def write_missing_markers(
    path: Path, ordered: OrderedMarkers, selection: Selection
) -> None:
    """`missingMarkers.txt` in r997's layout, malformed lines included (bug 7).

    With `binsize` 0 only the header is written.
    """
    with path.open("w") as handle:
        handle.write("Chromosome\tInterval\n")
        if selection.binsize == 0:
            return
        hets = chromosome_hets(ordered, selection)
        bins = iter(selection.bins)
        pending = next(bins, None)
        for chrom in selection.chromosomes:
            while pending is not None and pending.chrom == chrom:
                handle.write(missing_marker_text(pending, selection))
                pending = next(bins, None)
            handle.write(
                f"# of Snps chosen from chromosome {chrom} is {len(hets[chrom])}\n"
                f"Average heterozygosity of chosen snps = {average_het(hets[chrom])}\n\n"
            )
