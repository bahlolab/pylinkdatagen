"""Allele frequencies estimated from the founders: r997's `-freq` and `alleleFreqs.txt`.

Follows r997 `allele_freqs` (linkdatagen.pl L3765-3881). Every genotyped founder, a
pedigree row with no parents, adds two allele observations at each marker. A male on X
adds one, because he is hemizygous: a heterozygous male X call is a genotyping error
and adds nothing, and a missing one adds one missing observation. The file lists the
markers left after the Mendel and WFHBS steps, before selection, in the order of
`orderedSNPs.txt`.

Unlike r997, which prints the annotation's frequency as it reads it, the frequency
of the panel and the founder estimate are both of allele 1 (allele A), the allele that
the MERLIN and PLINK files call 1. They are the same as r997's for the original
annotations, whose frequencies are of allele A.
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
from pylinkdatagen.tables import format_field, sex_chromosome_fields
from pylinkdatagen.writers.common import allele_one_frequency

HEADER = (
    "Chr\tSNP\tbp\tcM\tpopAlleleFreq\tfndrsAlleleFreq\tcntAllele1\tcntHets\t"
    "cntAllele2\tcntMiss\tpopHetero"
)


@dataclass(frozen=True)
class FounderCounts:
    """Allele observations among the genotyped founders, one entry per marker."""

    allele1: np.ndarray
    hets: np.ndarray
    allele2: np.ndarray
    missing: np.ndarray

    def take(self, rows: np.ndarray) -> "FounderCounts":
        """The counts of the marker rows `rows`, in that order."""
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
    """Count alleles among the genotyped founders at each marker row of `genotypes`.

    `on_x[i]` says whether marker row i is on X, where males count one allele.
    """
    rows = np.array(samples.genotyped(), dtype=int)
    founder = pedigree.father_idx[rows] < 0
    male = (pedigree_sexes(pedigree) == MALE)[rows]
    calls = genotypes.calls[:, founder]
    hemizygous = on_x[:, None] & male[founder][None, :]
    ploidy = np.where(hemizygous, 1, 2)
    diploid = ~hemizygous
    het = diploid & (calls == 1)
    return FounderCounts(
        allele1=(ploidy * (calls == 0) + het).sum(axis=1),
        hets=het.sum(axis=1),
        allele2=(ploidy * (calls == 2) + het).sum(axis=1),
        missing=(ploidy * (calls == MISSING)).sum(axis=1),
    )


def on_x_chromosome(markers: Markers) -> np.ndarray:
    """Whether each marker's chromosome name ends in X, as r997 tests it."""
    ends_with_x = pl.col("chrom").str.ends_with("X").fill_null(False)
    return markers.frame.select(ends_with_x)["chrom"].to_numpy()


def allele_freq_lines(
    ordered: OrderedMarkers, counts: FounderCounts, pop: str
) -> Iterator[str]:
    """The lines of `alleleFreqs.txt` after its header.

    `counts` are row-aligned with `ordered.markers`.
    """
    fields = sex_chromosome_fields(ordered.markers, pop)
    name, cm, pos = (fields[c].to_list() for c in ("f0", "f3", "f7"))
    freq = ordered.markers.frame[pop].to_numpy()
    panel = allele_one_frequency(freq, ordered.markers.freq_allele)
    het = heterozygosity(ordered.markers, pop)
    founders = counts.frequency()
    for chrom in ordered.included:
        for row in ordered.rows(chrom):
            observed = "NA" if np.isnan(founders[row]) else f"{founders[row]:1.4f}"
            yield "\t".join(
                (
                    str(chrom),
                    format_field(name[row]),
                    format_field(pos[row]),
                    format_field(cm[row]),
                    f"{panel[row]:1.3f}",
                    observed,
                    str(counts.allele1[row]),
                    str(counts.hets[row]),
                    str(counts.allele2[row]),
                    str(counts.missing[row]),
                    f"{het[row]:f}",
                )
            )


def write_allele_freqs(
    path: Path,
    ordered: OrderedMarkers,
    counts: FounderCounts,
    pop: str,
) -> None:
    """`alleleFreqs.txt`: each included chromosome's markers with the founder counts."""
    write_lines(path, allele_freq_lines(ordered, counts, pop), header=HEADER)
