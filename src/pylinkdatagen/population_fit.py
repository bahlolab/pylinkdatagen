"""How well each annotation population's allele frequencies fit the family.

`--pop` chooses the frequencies MERLIN uses for untyped founders. When they come
from a population that does not match the family's ancestry, LOD scores can be
inflated. This module scores every population in the annotation against the typed
founders' genotypes so a run can report the best one and warn about a poor choice.
It never changes the frequencies a run uses.

The score is the mean log-likelihood per called genotype under Hardy-Weinberg
proportions with the population's allele-B frequency. With founders drawn from
population A, the expected gap between A and another population B is about twice
their pairwise F_ST (the Kullback-Leibler divergence of the genotype
distributions), so the gap reads on the same scale as F_ST.
"""

import warnings
from dataclasses import dataclass

import numpy as np
import polars as pl

from pylinkdatagen.chromosomes import AUTOSOMES
from pylinkdatagen.model import MISSING, Genotypes, Markers, Pedigree, SampleMap

FREQUENCY_CLIP = 1e-3
"""Frequencies are kept in [FREQUENCY_CLIP, 1 - FREQUENCY_CLIP] so that a genotype
the population never showed costs a finite log-likelihood."""

MAX_FIT_MARKERS = 100_000
"""At most this many evenly spaced markers are scored, to keep the check fast."""

FIT_GAP_WARNING = 0.02
"""Warn when the chosen population's mean log-likelihood per genotype is this far
below the best's. In simulation (Balding-Nichols populations, reference
frequencies from 100 individuals, 100,000 markers) the gap is about twice the
pairwise F_ST: 0.004 at F_ST 0.002 and 0.011 at F_ST 0.005, as between
populations of one continent; 0.021 at F_ST 0.01 and 0.041 at F_ST 0.02, the range
between European and Middle Eastern populations; 0.22 at F_ST 0.1, as between
continents. A continental group pooling the right population with four others
trails it by less than 0.005 up to F_ST 0.01. 0.02 (F_ST about 0.01) flags a
population from the wrong region and lets close neighbours and continental groups
through. Sampling noise is far smaller: with 100,000 unlinked markers and two
founders the gap's standard error near the threshold is about 0.0006."""

POPULATION_FIT_TABLE = "populationFit.txt"
"""File name of the population fit table."""


class PopulationFitWarning(UserWarning):
    """The chosen population fits the family clearly worse than another one."""


@dataclass(frozen=True)
class PopulationScore:
    """Fit of one population's frequencies to the fitted individuals."""

    population: str
    mean_log_likelihood: float | None
    """Mean log-likelihood per called genotype; None without any genotype."""
    correlation: float | None
    """Pearson correlation between the individuals' observed allele-B frequency
    and the population's, over markers; None when it is undefined."""


@dataclass(frozen=True)
class PopulationFit:
    """Every population's fit, best first, and how the chosen one compares."""

    chosen: str
    best: str | None
    gap: float | None
    """Best minus chosen mean log-likelihood per genotype (0 when chosen is best)."""
    individuals: tuple[str, ...]
    """`FID IID` of each fitted individual, in pedigree order."""
    stand_ins: tuple[str, ...]
    """Fitted individuals that are not founders: the first typed individual of a
    family with no typed founder."""
    markers: int
    genotypes: int
    scores: tuple[PopulationScore, ...]

    @property
    def poor_fit(self) -> bool:
        """Whether the chosen population trails the best by more than the threshold."""
        return self.gap is not None and self.gap > FIT_GAP_WARNING


def fit_individuals(
    pedigree: Pedigree, samples: SampleMap
) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """Genotype columns to fit, and the pedigree rows of non-founders among them.

    Each family contributes its typed founders, or, when none is typed, its first
    typed individual in pedigree order.
    """
    founder = (pedigree.father_idx == -1) & (pedigree.mother_idx == -1)
    chosen: dict[str, list[int]] = {}
    first_typed: dict[str, int] = {}
    for row, fid in enumerate(pedigree.frame["fid"].to_list()):
        if samples.columns[row] == 0:
            continue
        first_typed.setdefault(fid, row)
        if founder[row]:
            chosen.setdefault(fid, []).append(row)
    stand_ins = tuple(row for fid, row in first_typed.items() if fid not in chosen)
    rows = sorted([r for rs in chosen.values() for r in rs] + list(stand_ins))
    return tuple(samples.columns[r] - 1 for r in rows), stand_ins


def fit_rows(
    markers: Markers, populations: tuple[str, ...], limit: int = MAX_FIT_MARKERS
) -> np.ndarray:
    """Autosomal marker rows with every population's frequency, at most `limit`.

    When more rows qualify, `limit` of them are taken evenly spaced, so the same
    inputs always give the same rows.
    """
    usable = pl.col("chrom").is_in(AUTOSOMES) & pl.all_horizontal(
        pl.col(p).is_not_null() for p in populations
    )
    rows = np.flatnonzero(markers.frame.select(usable).to_series().to_numpy())
    if rows.size <= limit:
        return rows
    return rows[np.linspace(0, rows.size - 1, limit).round().astype(np.int64)]


def mean_log_likelihood(calls: np.ndarray, freq: np.ndarray) -> float | None:
    """Mean Hardy-Weinberg log-likelihood of the called genotypes, by marker row.

    `calls` count copies of allele B (MISSING for no call); `freq` is allele B's
    frequency per row.
    """
    called = calls != MISSING
    if not called.any():
        return None
    p = np.clip(freq, FREQUENCY_CLIP, 1 - FREQUENCY_CLIP)[:, None]
    g = np.where(called, calls, 0)
    log_lik = g * np.log(p) + (2 - g) * np.log1p(-p) + np.where(g == 1, np.log(2), 0)
    return float(log_lik[called].mean())


def observed_frequency(calls: np.ndarray) -> np.ndarray:
    """Allele-B frequency among the called genotypes of each row (NaN if none)."""
    called = calls != MISSING
    copies = np.where(called, calls, 0).sum(axis=1)
    alleles = 2 * called.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return copies / alleles


def frequency_correlation(observed: np.ndarray, freq: np.ndarray) -> float | None:
    """Pearson correlation over rows with an observed frequency, if defined."""
    keep = np.isfinite(observed)
    x, y = observed[keep], freq[keep]
    if x.size < 2 or x.std() == 0 or y.std() == 0:
        return None
    return float(np.corrcoef(x, y)[0, 1])


def score_population(
    population: str, calls: np.ndarray, freq: np.ndarray
) -> PopulationScore:
    """One population's log-likelihood and frequency correlation."""
    return PopulationScore(
        population=population,
        mean_log_likelihood=mean_log_likelihood(calls, freq),
        correlation=frequency_correlation(observed_frequency(calls), freq),
    )


def rank_scores(scores: list[PopulationScore]) -> tuple[PopulationScore, ...]:
    """Scores best first by mean log-likelihood; ties and None keep input order."""
    return tuple(
        sorted(
            scores,
            key=lambda s: (
                -s.mean_log_likelihood if s.mean_log_likelihood is not None else np.inf
            ),
        )
    )


def likelihood_gap(scores: tuple[PopulationScore, ...], chosen: str) -> float | None:
    """Best minus chosen mean log-likelihood, or None when there is no score."""
    best = scores[0].mean_log_likelihood if scores else None
    mine = next(s.mean_log_likelihood for s in scores if s.population == chosen)
    if best is None or mine is None:
        return None
    return best - mine


def population_fit(
    markers: Markers,
    genotypes: Genotypes,
    pedigree: Pedigree,
    samples: SampleMap,
    populations: tuple[str, ...],
    chosen: str,
) -> PopulationFit:
    """Score every population against the family's founders.

    `markers` and `genotypes` are row-aligned; genotypes count allele B, as the
    version-2 annotation's frequencies do.
    """
    columns, stand_in_rows = fit_individuals(pedigree, samples)
    rows = fit_rows(markers, populations)
    calls = genotypes.calls[np.ix_(rows, np.asarray(columns, dtype=np.int64))]
    freqs = markers.frame.select(populations)[rows]
    scores = rank_scores(
        [score_population(p, calls, freqs[p].to_numpy()) for p in populations]
    )
    gap = likelihood_gap(scores, chosen)
    ids = [" ".join(i) for i in genotypes.sample_ids]
    return PopulationFit(
        chosen=chosen,
        best=scores[0].population if gap is not None else None,
        gap=gap,
        individuals=tuple(ids[c] for c in columns),
        stand_ins=tuple(" ".join(pedigree.frame.row(r)[:2]) for r in stand_in_rows),
        markers=int(rows.size),
        genotypes=int((calls != MISSING).sum()),
        scores=scores,
    )


def warn_poor_fit(fit: PopulationFit) -> None:
    """Warn when the chosen population fits clearly worse than the best."""
    if not fit.poor_fit:
        return
    warnings.warn(
        f"--pop {fit.chosen} fits the founders worse than {fit.best}: its mean "
        f"log-likelihood per genotype is {fit.gap:.3f} lower (warning above "
        f"{FIT_GAP_WARNING}). The run still uses {fit.chosen}'s frequencies; "
        f"see {POPULATION_FIT_TABLE}.",
        PopulationFitWarning,
        stacklevel=2,
    )
