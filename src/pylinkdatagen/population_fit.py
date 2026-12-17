"""How well each annotation population's allele frequencies fit the family's founders.

The score is the mean log-likelihood per called genotype under Hardy-Weinberg. The gap
to the best population is about twice their pairwise F_ST. Run frequencies never change.
"""

from dataclasses import dataclass

import numpy as np
import polars as pl

from pylinkdatagen.chromosomes import AUTOSOMES, chromosome_rank
from pylinkdatagen.model import MISSING, Genotypes, Markers, Pedigree, SampleMap

# Keeps a genotype the population never showed at a finite log-likelihood.
FREQUENCY_CLIP = 1e-3

MAX_FIT_MARKERS = 100_000

# Warn at this gap below the best (F_ST about 0.01 in simulation): flags a population
# from the wrong region, lets close neighbours and continental groups through.
FIT_GAP_WARNING = 0.02

GAP_SE_MULTIPLE = 2.0

# About 30 Mb blocks, far longer than linkage disequilibrium extends.
JACKKNIFE_BLOCKS = 100

# Below this no warning: the gap's SE is about 0.006 at 1,000 markers.
MIN_FIT_MARKERS = 1_000

# Below this share of usable sites called in any fitted individual the fit is not
# reliable. A variant-only VCF calls about half the sites and almost never hom-REF,
# which biases the fit towards populations with higher ALT frequencies.
MIN_COVERAGE = 0.8

# A population is compared only with frequencies at this share of scored markers.
COMPLETE_SHARE = 0.95

POPULATION_FIT_TABLE = "populationFit.txt"

OK = "ok"

NO_MARKERS = "no autosomal markers to score"


@dataclass(frozen=True)
class PopulationScore:
    """Fit of one population's frequencies to the fitted individuals."""

    population: str
    mean_log_likelihood: float | None
    """Mean log-likelihood per called genotype; None when not scored."""
    gap: float | None
    """Best minus this population's mean log-likelihood."""
    gap_se: float | None
    correlation: float | None
    """Observed against population allele-B frequency; None when undefined."""
    note: str | None = None
    """Why the population was left out of the comparison, if it was."""


@dataclass(frozen=True)
class PopulationFit:
    """Every population's fit, best first, and how the chosen one compares."""

    chosen: str
    best: str | None
    gap: float | None
    """Best minus chosen mean log-likelihood per genotype (0 when chosen is best)."""
    gap_se: float | None
    status: str
    """`OK`, or why the fit cannot be trusted and no warning is given."""
    individuals: tuple[str, ...]
    """`FID IID` of each fitted individual, in pedigree order."""
    stand_ins: tuple[str, ...]
    """First typed individual of each family with no typed founder."""
    coverage: dict[str, float]
    markers: int
    genotypes: int
    scores: tuple[PopulationScore, ...]


def fit_individuals(
    pedigree: Pedigree, samples: SampleMap
) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """Columns of typed founders (else each family's first typed), and stand-in rows."""
    founder = (pedigree.father_idx == -1) & (pedigree.mother_idx == -1)
    chosen: dict[str, list[int]] = {}
    first_typed: dict[str, int] = {}
    typed = samples.genotyped_mask()
    for row, fid in enumerate(pedigree.frame["fid"].to_list()):
        if not typed[row]:
            continue
        first_typed.setdefault(fid, row)
        if founder[row]:
            chosen.setdefault(fid, []).append(row)
    stand_ins = tuple(row for fid, row in first_typed.items() if fid not in chosen)
    rows = sorted([r for rs in chosen.values() for r in rs] + list(stand_ins))
    return tuple(samples.column_of_row()[rows].tolist()), stand_ins


def autosomal_rows(markers: Markers) -> np.ndarray:
    return np.flatnonzero(markers.frame["chrom"].is_in(AUTOSOMES).to_numpy())


def fit_rows(markers: Markers, limit: int = MAX_FIT_MARKERS) -> np.ndarray:
    """Up to `limit` evenly spaced autosomal rows, in genome order so file order is moot."""
    frame = markers.frame
    keys = [chromosome_rank(pl.col("chrom")), pl.col("pos").fill_null(0), pl.col("id")]
    ordered = frame.select(
        pl.int_range(pl.len()).alias("row"), "chrom", "pos", "id"
    ).sort(keys, maintain_order=True)
    rows = ordered.filter(pl.col("chrom").is_in(AUTOSOMES))["row"].to_numpy()
    if rows.size <= limit:
        return rows
    return rows[np.linspace(0, rows.size - 1, limit).round().astype(np.int64)]


def frequency_counts(freqs: pl.DataFrame) -> dict[str, int]:
    """Markers with a frequency, per population column."""
    return {c: freqs.height - freqs[c].null_count() for c in freqs.columns}


def shared_rows(freqs: pl.DataFrame, populations: list[str]) -> np.ndarray:
    """Rows where every one of `populations` has a frequency (none if no population)."""
    if not populations:
        return np.zeros(freqs.height, dtype=bool)
    shared = freqs.select(pl.all_horizontal(pl.col(populations).is_not_null()))
    return shared.to_series().to_numpy()


def call_coverage(calls: np.ndarray, usable_sites: int) -> np.ndarray:
    """Share of `usable_sites` called in each column of `calls`."""
    if usable_sites == 0:
        return np.zeros(calls.shape[1])
    return (calls != MISSING).sum(axis=0) / usable_sites


def row_log_likelihood(calls: np.ndarray, freq: np.ndarray) -> np.ndarray:
    """Summed Hardy-Weinberg log-likelihood per row; calls and `freq` are of allele B."""
    called = calls != MISSING
    p = np.clip(freq, FREQUENCY_CLIP, 1 - FREQUENCY_CLIP)[:, None]
    g = np.where(called, calls, 0)
    log_lik = g * np.log(p) + (2 - g) * np.log1p(-p) + np.where(g == 1, np.log(2), 0)
    return np.where(called, log_lik, 0).sum(axis=1)


def jackknife_se(
    diffs: np.ndarray, counts: np.ndarray, blocks: int = JACKKNIFE_BLOCKS
) -> float | None:
    """Delete-one-block jackknife SE of `sum(diffs) / sum(counts)`, contiguous blocks."""
    n = min(blocks, diffs.size)
    if n < 2:
        return None
    edges = np.linspace(0, diffs.size, n + 1).round().astype(np.int64)
    block_diffs = np.add.reduceat(diffs, edges[:-1])
    block_counts = np.add.reduceat(counts, edges[:-1])
    left_out = block_counts.sum() - block_counts
    if (left_out <= 0).any():
        return None
    estimates = (block_diffs.sum() - block_diffs) / left_out
    return float(np.sqrt((n - 1) / n * ((estimates - estimates.mean()) ** 2).sum()))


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


def compared_scores(
    calls: np.ndarray, freqs: pl.DataFrame
) -> tuple[PopulationScore, ...]:
    """Scores of populations sharing every row of `calls`, best first."""
    counts = (calls != MISSING).sum(axis=1)
    total = counts.sum()
    if total == 0:
        return tuple(PopulationScore(p, None, None, None, None) for p in freqs.columns)
    log_lik = {p: row_log_likelihood(calls, freqs[p].to_numpy()) for p in freqs.columns}
    best = max(log_lik, key=lambda p: log_lik[p].sum())
    observed = observed_frequency(calls)
    scores = [
        PopulationScore(
            population=p,
            mean_log_likelihood=float(log_lik[p].sum() / total),
            gap=float((log_lik[best] - log_lik[p]).sum() / total),
            gap_se=jackknife_se(log_lik[best] - log_lik[p], counts),
            correlation=frequency_correlation(observed, freqs[p].to_numpy()),
        )
        for p in freqs.columns
    ]
    return tuple(sorted(scores, key=lambda s: s.gap or 0.0))


def left_out_score(population: str, count: int, markers: int) -> PopulationScore:
    note = f"left out: frequencies at {count} of {markers} markers"
    return PopulationScore(population, None, None, None, None, note)


def low_coverage(coverage: dict[str, float], *, every: bool = False) -> str | None:
    """`low call coverage (0.45 in F1 I1)` for the lowest individual, or `every` one."""
    below = sorted(
        ((value, name) for name, value in coverage.items() if value < MIN_COVERAGE),
        key=lambda pair: pair[0],
    )
    if not below:
        return None
    named = below if every else below[:1]
    return "low call coverage (" + "; ".join(f"{v:.2f} in {n}" for v, n in named) + ")"


def fit_status(markers: int, coverage: dict[str, float]) -> str:
    """`OK`, or why the fit cannot be trusted."""
    if markers == 0:
        return NO_MARKERS
    if (low := low_coverage(coverage)) is not None:
        return f"not reliable: {low}"
    if markers < MIN_FIT_MARKERS:
        return f"too few markers ({markers} < {MIN_FIT_MARKERS})"
    return OK


def population_fit(
    markers: Markers,
    genotypes: Genotypes,
    pedigree: Pedigree,
    samples: SampleMap,
    populations: tuple[str, ...],
    chosen: str,
    usable_sites: int,
) -> PopulationFit:
    """Score every population against the family's founders.

    Genotypes count allele B. `usable_sites` is the autosomal sites the VCFs were read at.
    """
    if markers.freq_allele != "B":
        raise ValueError("population fit needs frequencies of allele B")
    columns, stand_in_rows = fit_individuals(pedigree, samples)
    fitted = genotypes.calls[:, np.asarray(columns, dtype=np.int64)]
    rows = fit_rows(markers)
    freqs = markers.frame.select(populations)[rows]
    counts = frequency_counts(freqs)
    compared = [p for p in populations if counts[p] >= COMPLETE_SHARE * rows.size]
    keep = shared_rows(freqs, compared)
    calls = fitted[rows[keep]]
    scores = compared_scores(calls, freqs.filter(pl.Series(keep)).select(compared))
    scores += tuple(
        left_out_score(p, counts[p], rows.size)
        for p in populations
        if p not in compared
    )
    mine = next(s for s in scores if s.population == chosen)
    covered = call_coverage(fitted[autosomal_rows(markers)], usable_sites)
    ids = [" ".join(i) for i in genotypes.sample_ids]
    coverage = {ids[c]: float(v) for c, v in zip(columns, covered, strict=True)}
    return PopulationFit(
        chosen=chosen,
        best=scores[0].population if mine.gap is not None else None,
        gap=mine.gap,
        gap_se=mine.gap_se,
        status=fit_status(int(calls.shape[0]), coverage),
        individuals=tuple(ids[c] for c in columns),
        stand_ins=tuple(" ".join(pedigree.frame.row(r)[:2]) for r in stand_in_rows),
        coverage=coverage,
        markers=int(calls.shape[0]),
        genotypes=int((calls != MISSING).sum()),
        scores=scores,
    )


def fit_warning(fit: PopulationFit) -> str | None:
    """The warning to print when the chosen population fits clearly worse."""
    if fit.status != OK or fit.gap is None or fit.gap_se is None:
        return None
    if fit.gap <= FIT_GAP_WARNING or fit.gap <= GAP_SE_MULTIPLE * fit.gap_se:
        return None
    return (
        f"--pop {fit.chosen} fits the founders worse than {fit.best}: its mean "
        f"log-likelihood per genotype is {fit.gap:.3f} lower (standard error "
        f"{fit.gap_se:.3f}; warning above {FIT_GAP_WARNING}). The run still uses "
        f"{fit.chosen}'s frequencies; see {POPULATION_FIT_TABLE}."
    )
