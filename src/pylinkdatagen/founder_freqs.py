"""Allele frequencies estimated from the founders: r997's `-freq` and `alleleFreqs.txt`.

A founder adds two alleles per marker, a male on X one. Unlike r997, which prints the
annotation's frequency as read, both frequencies are of allele 1 (allele A).
"""

from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.io.output import write_lines
from pylinkdatagen.model import MISSING, Genotypes, Markers, Pedigree, SampleMap
from pylinkdatagen.qc import MALE, pedigree_sexes
from pylinkdatagen.selection import OrderedMarkers, heterozygosity
from pylinkdatagen.tables import sex_chromosome_fields
from pylinkdatagen.writers.common import allele_one_frequency

HEADER = (
    "Chr\tSNP\tbp\tcM\tpopAlleleFreq\tfndrsAlleleFreq\tcntAllele1\tcntHets\t"
    "cntAllele2\tcntMiss\tpopHetero"
)


COUNT_TYPE = np.int32
COUNT_FIELDS = ("allele1", "hets", "allele2", "missing")
CHUNK = 200_000
"""Markers formatted at a time, so no list of every line is held."""


@dataclass(frozen=True)
class FounderCounts:
    """Allele observations among the genotyped founders, one entry per marker."""

    allele1: np.ndarray
    hets: np.ndarray
    allele2: np.ndarray
    missing: np.ndarray

    def take(self, rows: np.ndarray) -> "FounderCounts":
        return FounderCounts(
            self.allele1[rows], self.hets[rows], self.allele2[rows], self.missing[rows]
        )

    def frequency(self) -> np.ndarray:
        """Allele 1 frequency among the observed alleles, NaN where none was observed."""
        observed = self.allele1 + self.allele2
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(observed > 0, self.allele1 / observed, np.nan)


def founder_counts(
    genotypes: Genotypes,
    pedigree: Pedigree,
    samples: SampleMap,
    on_x: np.ndarray,
) -> FounderCounts:
    """Count alleles among the genotyped founders; males count one allele on `on_x` rows."""
    rows = np.array(samples.genotyped(), dtype=int)
    founder = pedigree.father_idx[rows] < 0
    male = (pedigree_sexes(pedigree) == MALE)[rows][founder]
    calls = genotypes.calls[:, founder]
    n = calls.shape[0]
    counts = {k: np.zeros(n, dtype=COUNT_TYPE) for k in COUNT_FIELDS}
    # Autosomes first with every founder diploid; only the X rows need the males.
    for selected, hemizygous in ((~on_x, np.zeros_like(male)), (on_x, male)):
        block = count_block(calls[selected], hemizygous)
        for key in COUNT_FIELDS:
            counts[key][selected] = block[key]
    return FounderCounts(**counts)


def count_block(calls: np.ndarray, hemizygous: np.ndarray) -> dict[str, np.ndarray]:
    """Counts for rows of `calls`; founders in `hemizygous` add one allele, not two."""
    ploidy = np.where(hemizygous, 1, 2).astype(np.int8)
    diploid = ~hemizygous

    def total(call: np.ndarray) -> np.ndarray:
        return (call * ploidy).sum(axis=1, dtype=COUNT_TYPE)

    het = ((calls == 1) & diploid).sum(axis=1, dtype=COUNT_TYPE)
    return {
        "allele1": total(calls == 0) + het,
        "hets": het,
        "allele2": total(calls == 2) + het,
        "missing": total(calls == MISSING),
    }


def on_x_chromosome(markers: Markers) -> np.ndarray:
    """Whether each marker's chromosome name ends in X, as r997 tests it."""
    ends_with_x = pl.col("chrom").str.ends_with("X").fill_null(False)
    return markers.frame.select(ends_with_x)["chrom"].to_numpy()


def allele_freq_lines(
    ordered: OrderedMarkers, counts: FounderCounts, pop: str
) -> Iterator[str]:
    """`alleleFreqs.txt` lines after the header; `counts` align with `ordered.markers`."""
    fields = sex_chromosome_fields(ordered.markers, pop).select(
        pl.col("f0").alias("name"), pl.col("f3").alias("cm"), pl.col("f7").alias("pos")
    )
    freq = ordered.markers.frame[pop].to_numpy()
    panel = allele_one_frequency(freq, ordered.markers.freq_allele)
    het = heterozygosity(ordered.markers, pop)
    founders = counts.frequency()
    for chrom in ordered.included:
        rows = ordered.rows(chrom)
        for start in range(rows.start, rows.stop, CHUNK):
            span = slice(start, min(start + CHUNK, rows.stop))
            yield from chunk_lines(
                str(chrom),
                fields[span],
                panel[span],
                founders[span],
                het[span],
                counts,
                span,
            )


def chunk_lines(
    chrom: str,
    fields: pl.DataFrame,
    panel: np.ndarray,
    founders: np.ndarray,
    het: np.ndarray,
    counts: FounderCounts,
    span: slice,
) -> list[str]:
    """The lines of one chromosome's rows in `span`, formatted as vectors."""
    observed = ["NA" if np.isnan(v) else f"{v:1.4f}" for v in founders.tolist()]
    table = pl.DataFrame(
        {
            "name": fields["name"].fill_null("NA"),
            "pos": fields["pos"].fill_null("NA"),
            "cm": fields["cm"].fill_null("NA"),
            "panel": [f"{v:1.3f}" for v in panel.tolist()],
            "observed": observed,
            "allele1": pl.Series(counts.allele1[span]).cast(pl.String),
            "hets": pl.Series(counts.hets[span]).cast(pl.String),
            "allele2": pl.Series(counts.allele2[span]).cast(pl.String),
            "missing": pl.Series(counts.missing[span]).cast(pl.String),
            "het": [f"{v:f}" for v in het.tolist()],
        }
    )
    line = pl.concat_str(pl.lit(chrom), pl.all(), separator="\t")
    return table.select(line.alias("line"))["line"].to_list()


def write_allele_freqs(
    path: Path,
    ordered: OrderedMarkers,
    counts: FounderCounts,
    pop: str,
) -> None:
    """`alleleFreqs.txt`: each included chromosome's markers with the founder counts."""
    write_lines(path, allele_freq_lines(ordered, counts, pop), header=HEADER)
