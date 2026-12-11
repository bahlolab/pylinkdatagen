"""The tables r997 writes when sorting and selecting markers.

Layouts follow r997 `print_ordered_snps` and `select_per_bin` (linkdatagen.pl
L4003-4390), including the malformed `missingMarkers.txt` lines of bug 7. The
numbers come from `pylinkdatagen.selection`.
"""

from collections.abc import Iterator
from pathlib import Path

import numpy as np

from pylinkdatagen import stats
from pylinkdatagen.chromosomes import X_CHROMOSOME
from pylinkdatagen.formats import fixed4, perl_g
from pylinkdatagen.io.output import write_lines
from pylinkdatagen.selection import Bin, OrderedMarkers, Selection
from pylinkdatagen.tables import sex_chromosome_fields, tab_terminated

ORDERED_FIELDS = 8
"""`orderedSNPs.txt` prints the first eight annotation fields of each marker."""

SEPARATOR = "-" * 25


def write_total_counts(path: Path, ordered: OrderedMarkers) -> None:
    """`SNP_TotalCountPerChromosome.txt`: markers on each included chromosome."""
    counts = np.bincount(ordered.chromosome, minlength=X_CHROMOSOME + 1)
    rows = (f"{c}\t{counts[c]}" for c in ordered.included)
    write_lines(path, rows, header="Chr\t#_SNPs")


def ordered_lines(ordered: OrderedMarkers, pop: str) -> Iterator[str]:
    """The lines of `orderedSNPs.txt` after its header."""
    frame = sex_chromosome_fields(ordered.markers, pop)
    fields = frame.select(frame.columns[:ORDERED_FIELDS])
    for chrom in ordered.included:
        span = ordered.rows(chrom)
        if not span:
            continue
        # Markers are sorted by chromosome, so each span is a contiguous range.
        for row in fields.slice(span.start, len(span)).iter_rows():
            yield f"{chrom}\t{tab_terminated(row)}"
        yield from (SEPARATOR, str(len(span)), SEPARATOR)


def write_ordered_snps(path: Path, ordered: OrderedMarkers, pop: str) -> None:
    """`orderedSNPs.txt`: each included chromosome's markers in order, then a count."""
    header = "Chr\tSNP\tChr(annot)\tAllele\tPos(cM)\tAllele freq\tHet\trs\tbppos"
    write_lines(path, ordered_lines(ordered, pop), header=header)


def write_selected_snps(
    path: Path, ordered: OrderedMarkers, selection: Selection
) -> None:
    """`selectedSNPs.txt`: IDs of the selected markers.

    r997 writes these in hash order; they are written here in selection order.
    """
    ids = ordered.markers.frame[ordered.markers.name_column].gather(selection.rows)
    write_lines(path, ids.to_list())


def average_het(hets: np.ndarray) -> str:
    """Mean heterozygosity summed in selection order, as `%1.4f`, or `na`."""
    if len(hets) == 0:
        return "na"
    return fixed4(stats.sequential_mean(hets))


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
    write_lines(path, rows, header="Chr\t#_SNPs\tAverage_Heterozygosity")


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


def missing_marker_lines(
    ordered: OrderedMarkers, selection: Selection
) -> Iterator[str]:
    """`missingMarkers.txt` text after its header, malformed lines included (bug 7).

    With `binsize` 0 there is nothing after the header.
    """
    if selection.binsize == 0:
        return
    hets = chromosome_hets(ordered, selection)
    bins = iter(selection.bins)
    pending = next(bins, None)
    for chrom in selection.chromosomes:
        while pending is not None and pending.chrom == chrom:
            yield missing_marker_text(pending, selection)
            pending = next(bins, None)
        yield (
            f"# of Snps chosen from chromosome {chrom} is {len(hets[chrom])}\n"
            f"Average heterozygosity of chosen snps = {average_het(hets[chrom])}\n\n"
        )


def write_missing_markers(
    path: Path, ordered: OrderedMarkers, selection: Selection
) -> None:
    """`missingMarkers.txt` in r997's layout."""
    write_lines(
        path,
        missing_marker_lines(ordered, selection),
        header="Chromosome\tInterval\n",
        terminator="",
    )
