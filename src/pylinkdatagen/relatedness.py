"""Relatedness check: observed kinship of genotyped pairs against the pedigree.

A sample swap, a duplicate, non-paternity or half-siblings recorded as full
siblings can pass the Mendel check, which needs a genotyped parent. This check
compares every pair of genotyped individuals, in the same family or not.

The expected kinship coefficient comes from the pedigree by the usual recursion
(founders unrelated and not inbred), so consanguineous pedigrees get their extra
kinship. The observed kinship is the KING-robust estimator of Manichaikul et al.
(2010, Bioinformatics 26:2867), in the form for pairs that may come from different
families, which needs no allele frequencies. IBS0, the share of markers where the
pair is homozygous for different alleles, tells a parent and child (IBS0 near 0)
from full siblings. Pairs are classified into degrees with the KING cut points.

KING-robust reads low for inbred individuals, so the observed value is compared
with the value it should show for the pedigree (`king_expectation`), not with the
pedigree kinship itself. The two are the same for pairs of outbred individuals.

The share of the genome two relatives inherit from the same ancestors varies
around the pedigree kinship, and the variation grows as the genetic length
covered shrinks. On chromosome 22 alone a true full-sibling pair falls outside
the first degree about half the time. So a pair is classified only when the
markers called in both individuals cover at least `MIN_SPAN_CM` of the
autosomes. Coverage is counted in bins of `SPAN_BIN_CM` along each chromosome's
genetic map, so markers bunched in a few windows count only the bins they fill.

Pairs in different families are expected to be unrelated, but a pedigree split
into sub-pedigrees (for MERLIN's bit limit) has true relatives across families.
So across families only a duplicate is flagged; other relatives are reported.

Distant relatives share a wider range of the genome than the KING cut points allow
for. A grandparent and grandchild, whose kinship is 0.125, can show 0.08 and fall
in the third degree, and a great-grandparent pair can fall in the unrelated range.
`scripts/kinship_spread.py` simulates the spread of realized kinship (Haldane
meioses, estimator noise SD 0.005) and the standard deviation follows
`SPREAD_SCALE * kinship ** SPREAD_EXPONENT` for relatives beyond the first degree.

The rule within a family is chosen by the expected KING value, not the pedigree
degree (the two differ for inbred pairs):

- Pairs recorded as parent and child or full siblings, pairs whose expected KING
  degree is duplicate, and pairs with pedigree kinship 0 (spouses and other
  founders' partners, who share no genome by descent, so undeclared
  consanguinity must show) get the strict rule: flag when the observed degree
  differs and the kinships differ by more than `KINSHIP_MARGIN`.
- Every other pair (pedigree kinship above 0, including a consanguineous pair
  such as half-siblings who are also first cousins) is flagged when it looks like
  a duplicate or parent and child (IBS0 near 0, which no true distant pair
  shows), or when its observed degree differs
  from the expected degree and the observed and expected KING values differ by
  more than the larger of `KINSHIP_MARGIN` and `spread_margin` of the pedigree
  kinship, which is `SPREAD_Z` standard deviations. In the simulation at whole-genome
  coverage at most about 0.1% of true pairs of any simulated relationship fall
  outside it. That figure assumes dense data (WGS or a genome-wide array, with
  estimator noise of SD 0.005 at about 100,000 shared markers). A pair is
  classified from `MIN_PAIR_MARKERS` markers, and one with few shared markers has
  more estimator noise and so more false flags.

Across families only a duplicate is flagged.
"""

import itertools
import warnings
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.chromosomes import AUTOSOMES
from pylinkdatagen.errors import InputError, LinkdatagenWarning
from pylinkdatagen.io.output import write_lines
from pylinkdatagen.model import MISSING, Genotypes, Markers, Pedigree, SampleMap
from pylinkdatagen.options import RelatednessCheckPolicy

RELATEDNESS_TABLE = "relatedness.txt"
"""File name of the table of every genotyped pair."""

DEGREE_BOUNDS = (0.354, 0.177, 0.0884, 0.0442)
"""Lowest kinship of a duplicate, first, second and third degree pair (KING)."""
DUPLICATE = "duplicate"
FIRST_DEGREE = "first degree"
DEGREE_LABELS = (DUPLICATE, FIRST_DEGREE, "second degree", "third degree")
UNRELATED = "unrelated"
SPREAD_SCALE = 0.0309
SPREAD_EXPONENT = 0.323
"""Standard deviation of observed kinship of true relatives beyond the first degree.

The fit is SD = `SPREAD_SCALE` * kinship ** `SPREAD_EXPONENT` to a simulation of
Haldane meioses over the autosomes with estimator noise of SD 0.005
(`scripts/kinship_spread.py`, 100,000 pairs per relationship).
"""
SPREAD_Z = 4.0
"""Standard deviations of that spread allowed before a distant pair is flagged.

In the simulation of whole-genome coverage, with the margin
`max(KINSHIP_MARGIN, spread_margin(k))`, at most about 0.1% of true pairs of any
simulated relationship fall outside: grandparent and grandchild 0.054%,
great-grandparent 0.096%, half first cousins 0.033%, and under 0.01% for
half-siblings, avuncular, first cousins, first cousins once removed and second
cousins. With 1,744 cM covered (`SpanCM` counts whole 5 cM bins, so it reads
slightly high) and the widening in `spread_margin`, the shares are
0.05% for grandparent and grandchild, 0.13% for great-grandparent and 0.001% for
half-siblings and first cousins.
"""
GENOME_CM = 3_545
"""Autosomal genetic length, in cM, that the spread was fitted on.

A pair whose markers cover less has a wider spread, which grows roughly as
`sqrt(GENOME_CM / span_cm)`, so `spread_margin` scales by that factor.
"""
PARENT_OFFSPRING = "parent-offspring"
FULL_SIBLINGS = "full siblings"
NOT_CLASSIFIED = "NA"
RUN = "run"
"""`RelatednessCheck.status` when at least one pair was classified."""

MAX_MARKERS = 100_000
"""Markers used at most, spread evenly over the eligible ones."""
MIN_MAF = 0.05
"""Smallest minor allele frequency of a marker used."""
MIN_PAIR_MARKERS = 1_000
"""Fewest markers called in both individuals for a pair to be classified."""
MIN_SPAN_CM = 1_750
"""Least autosomal genetic length, in cM, a pair's shared markers must cover.

About half the genome. A simulation of Haldane meioses over the GRCh38 map put
true full siblings outside the first degree in 0.5% of pairs at this length and
second-degree pairs outside their degree in 6%, against 51% and 71% on
chromosome 22 alone and 0% and 1% on the whole genome.
"""
SPAN_BIN_CM = 5
"""Width of the genetic-map bins in which coverage is counted, in cM.

A bin counts in full when it holds a marker, so a chromosome's coverage can
exceed its length by up to one bin.
"""
KINSHIP_MARGIN = 0.03
"""A degree mismatch is flagged only when the kinships differ by more than this."""
PARENT_IBS0_LIMIT = 0.005
"""Highest IBS0 of a parent and child; full siblings are usually near 0.02 or more."""


class RelatednessWarning(LinkdatagenWarning):
    """A pair's observed relatedness differs from its pedigree relationship."""


@dataclass(frozen=True)
class ObservedKinship:
    """KING-robust kinship, IBS0 rate and shared markers of every sample pair.

    `kinship` is NaN where either sample has no heterozygous call at the markers
    both have called. `heterozygous` counts each sample's heterozygous calls.
    """

    kinship: np.ndarray
    ibs0: np.ndarray
    markers: np.ndarray
    heterozygous: np.ndarray


@dataclass(frozen=True)
class Recorded:
    """What the pedigree says about a pair."""

    kinship: float
    king: float
    """The value KING-robust should show for `kinship` (see `king_expectation`)."""
    parent_offspring: bool
    full_siblings: bool
    same_family: bool

    @property
    def label(self) -> str:
        """Parent-offspring, full siblings, or the degree of the pedigree kinship."""
        if self.parent_offspring:
            return PARENT_OFFSPRING
        if self.full_siblings:
            return FULL_SIBLINGS
        return degree_label(self.kinship)


@dataclass(frozen=True)
class RelatednessCheck:
    """One row per pair of genotyped individuals, and the markers used.

    `pairs` has `fid1`, `iid1`, `fid2`, `iid2`, `expected_kinship` (from the
    pedigree), `expected_king` (what KING-robust should show for it), `expected`
    (the pedigree relationship), `observed_kinship`, `ibs0`, `markers`,
    `span_cm` (the autosomal cM the pair's shared markers cover), `observed` and
    `flagged`. `no_heterozygous` holds the individuals with no
    heterozygous call at the markers used, whose relatedness cannot be estimated.
    """

    pairs: pl.DataFrame
    markers: int
    span_cm: int
    """Autosomal genetic length, in cM, the markers used cover (see `covered_cm`)."""
    no_heterozygous: tuple[tuple[str, str], ...] = ()

    @property
    def flagged(self) -> pl.DataFrame:
        """The pairs whose observed relatedness disagrees with the pedigree."""
        return self.pairs.filter(pl.col("flagged"))

    @property
    def cross_family(self) -> pl.DataFrame:
        """Pairs in different families that look related but are not flagged."""
        return self.pairs.filter(
            (pl.col("fid1") != pl.col("fid2"))
            & ~pl.col("observed").is_in([UNRELATED, NOT_CLASSIFIED])
            & ~pl.col("flagged")
        )

    @property
    def status(self) -> str:
        """`run`, or why no pair could be classified."""
        if self.pairs.is_empty():
            return "not run: fewer than two genotyped individuals"
        if self.markers < MIN_PAIR_MARKERS:
            return (
                f"not run: {self.markers} markers (at least {MIN_PAIR_MARKERS} needed)"
            )
        if self.span_cm < MIN_SPAN_CM:
            return (
                f"not run: the markers cover {self.span_cm} cM of autosomes "
                f"(at least {MIN_SPAN_CM} cM needed)"
            )
        if (self.pairs["observed"] == NOT_CLASSIFIED).all():
            return (
                f"not run: no pair has {MIN_PAIR_MARKERS} markers called in both "
                f"covering {MIN_SPAN_CM} cM of autosomes"
            )
        return RUN


def generation_order(father: np.ndarray, mother: np.ndarray) -> np.ndarray:
    """Pedigree rows ordered so that parents come before their children."""
    depth = np.zeros(father.size, dtype=np.int64)
    for _ in range(father.size):
        parent_depth = np.maximum(
            np.where(father >= 0, depth[father], -1),
            np.where(mother >= 0, depth[mother], -1),
        )
        if np.array_equal(parent_depth + 1, depth):
            break
        depth = parent_depth + 1
    return np.argsort(depth, kind="stable")


def kinship_matrix(father: np.ndarray, mother: np.ndarray) -> np.ndarray:
    """Expected kinship coefficient of every pair of pedigree rows.

    Founders are unrelated and not inbred; an individual's kinship with itself is
    half of one plus its inbreeding coefficient. Rows in different families are
    unrelated because their founders are.
    """
    n = father.size
    phi = np.zeros((n, n))
    done = np.zeros(n, dtype=bool)
    for i in generation_order(father, mother):
        f, m = father[i], mother[i]
        row = 0.5 * ((phi[f] if f >= 0 else 0.0) + (phi[m] if m >= 0 else 0.0)) * done
        phi[i], phi[:, i] = row, row
        inbreeding = phi[f, m] if f >= 0 and m >= 0 else 0.0
        phi[i, i] = 0.5 * (1.0 + inbreeding)
        done[i] = True
    return phi


def king_expectation(phi: np.ndarray) -> np.ndarray:
    """The value KING-robust is expected to show for pedigree kinships `phi`.

    KING-robust assumes no inbreeding, so it reads low for an inbred individual,
    whose heterozygosity is reduced. Its numerator and denominator have the
    expectations 2pq (2 + F_i + F_j - 4 phi) and 4pq (1 - max(F_i, F_j)) at each
    marker, which gives 1/2 - (2 + F_i + F_j - 4 phi) / (4 (1 - max(F_i, F_j))).
    It equals `phi` when neither individual is inbred.
    """
    inbreeding = 2.0 * np.diag(phi) - 1.0
    total = inbreeding[:, None] + inbreeding[None, :]
    highest = np.maximum(inbreeding[:, None], inbreeding[None, :])
    return 0.5 - (2.0 + total - 4.0 * phi) / (4.0 * (1.0 - highest))


def parent_offspring_matrix(pedigree: Pedigree) -> np.ndarray:
    """True where one pedigree row is a recorded parent of the other."""
    n = pedigree.father_idx.size
    linked = np.zeros((n, n), dtype=bool)
    for parents in (pedigree.father_idx, pedigree.mother_idx):
        child = np.flatnonzero(parents >= 0)
        linked[child, parents[child]] = True
    return linked | linked.T


def full_sibling_matrix(pedigree: Pedigree) -> np.ndarray:
    """True where two pedigree rows have the same recorded father and mother."""
    father, mother = pedigree.father_idx, pedigree.mother_idx
    known = (father >= 0) & (mother >= 0)
    same = (father[:, None] == father[None, :]) & (mother[:, None] == mother[None, :])
    siblings = same & known[:, None] & known[None, :]
    np.fill_diagonal(siblings, False)
    return siblings


def relatedness_markers(markers: Markers, pop: str) -> np.ndarray:
    """Row indices of the markers used: autosomal, common, evenly thinned."""
    freq = markers.frame[pop].cast(pl.Float64).to_numpy()
    maf = np.minimum(freq, 1.0 - freq)
    autosomal = markers.frame["chrom"].is_in(AUTOSOMES).to_numpy()
    rows = np.flatnonzero(autosomal & (maf >= MIN_MAF))
    if rows.size <= MAX_MARKERS:
        return rows
    return rows[np.linspace(0, rows.size - 1, MAX_MARKERS).round().astype(np.int64)]


def span_bins(markers: Markers, rows: np.ndarray) -> np.ndarray:
    """The autosomal genetic-map bin of each marker at `rows`, or -1 for none.

    Bins are `SPAN_BIN_CM` wide along each chromosome and numbered across
    chromosomes. Markers off the autosomes or without a genetic position get -1.
    """
    frame = markers.frame[rows].select("chrom", pl.col("cm").cast(pl.Float64))
    usable = pl.col("chrom").is_in(AUTOSOMES) & pl.col("cm").is_finite()
    key = pl.concat_str(
        "chrom", (pl.col("cm") // SPAN_BIN_CM).cast(pl.Int64), separator=":"
    )
    bins = frame.select(
        pl.when(usable).then(key.rank("dense").cast(pl.Int64)).otherwise(0) - 1
    )
    return bins.to_series().to_numpy()


def covered_cm(bins: np.ndarray) -> int:
    """Genetic length, in cM, of the bins in `bins` (from `span_bins`)."""
    return SPAN_BIN_CM * int(np.unique(bins[bins >= 0]).size)


def pair_spans(calls: np.ndarray, bins: np.ndarray) -> np.ndarray:
    """Genetic length, in cM, each pair of columns of `calls` has called in common.

    A bin of `span_bins` counts for a pair when it holds a marker that both
    samples have called.
    """
    called = calls != MISSING
    shared = np.zeros((calls.shape[1], calls.shape[1]), dtype=np.int64)
    usable = np.flatnonzero(bins >= 0)
    ordered = usable[np.argsort(bins[usable], kind="stable")]
    for group in np.split(ordered, np.flatnonzero(np.diff(bins[ordered])) + 1):
        if group.size:
            in_bin = called[group].astype(np.float32)
            shared += (in_bin.T @ in_bin) > 0
    return SPAN_BIN_CM * shared


def king_robust(calls: np.ndarray) -> ObservedKinship:
    """KING-robust kinship and IBS0 of every pair of columns of `calls`.

    Uses markers called in both samples. With het_i the heterozygous calls of
    sample i at those markers, the kinship is
    (hethet - 2 ibs0) / (2 min(het_i, het_j)) + 1/2
    - (het_i + het_j) / (4 min(het_i, het_j)), and NaN when the minimum is 0.
    Counts are summed in float32, which is exact below 2**24 markers.
    """
    called = (calls != MISSING).astype(np.float32)
    het = (calls == 1).astype(np.float32)
    hom_a = (calls == 0).astype(np.float32)
    hom_b = (calls == 2).astype(np.float32)
    both = (called.T @ called).astype(np.float64)
    hethet = (het.T @ het).astype(np.float64)
    opposite = (hom_a.T @ hom_b).astype(np.float64)
    opposite += opposite.T
    het_i = (het.T @ called).astype(np.float64)
    het_j = het_i.T
    low = np.minimum(het_i, het_j)
    with np.errstate(divide="ignore", invalid="ignore"):
        kinship = (
            (hethet - 2 * opposite) / (2 * low) + 0.5 - (het_i + het_j) / (4 * low)
        )
        ibs0 = opposite / both
    kinship[low == 0] = np.nan
    return ObservedKinship(
        kinship=kinship,
        ibs0=ibs0,
        markers=both.astype(np.int64),
        heterozygous=het.sum(axis=0).astype(np.int64),
    )


def degree_label(kinship: float) -> str:
    """The KING degree of a kinship coefficient."""
    for bound, label in zip(DEGREE_BOUNDS, DEGREE_LABELS, strict=True):
        if kinship > bound:
            return label
    return UNRELATED


def spread_margin(kinship: float, span_cm: float = GENOME_CM) -> float:
    """How far a true relative's kinship may fall from its expected value.

    `SPREAD_Z` standard deviations of the fitted spread of realized kinship, which
    is a function of the pedigree kinship of outbred relatives (inbred pairs use
    their pedigree kinship too). The spread widens when the markers cover only
    `span_cm` of the genome, so it is multiplied by `sqrt(GENOME_CM / span_cm)`,
    never by less than 1. For a kinship of 0 or less (the fit does not cover it)
    the result is `KINSHIP_MARGIN`.
    """
    if kinship <= 0:
        return KINSHIP_MARGIN
    widening = max(1.0, (GENOME_CM / max(span_cm, 1.0)) ** 0.5)
    return SPREAD_Z * SPREAD_SCALE * kinship**SPREAD_EXPONENT * widening


def observed_label(kinship: float, ibs0: float, markers: int, span_cm: int) -> str:
    """The observed relationship: a degree, with first degree split by IBS0.

    `NA` when the pair shares too few markers, or its shared markers cover too
    little of the genome for the degree to be reliable.
    """
    if markers < MIN_PAIR_MARKERS or span_cm < MIN_SPAN_CM or not np.isfinite(kinship):
        return NOT_CLASSIFIED
    label = degree_label(kinship)
    if label == FIRST_DEGREE:
        return PARENT_OFFSPRING if ibs0 <= PARENT_IBS0_LIMIT else FULL_SIBLINGS
    return label


def is_flagged(
    recorded: Recorded,
    kinship: float,
    ibs0: float,
    label: str,
    span_cm: float = GENOME_CM,
) -> bool:
    """Whether an observed pair disagrees with the pedigree.

    `span_cm` is the autosomal length the pair's shared markers cover; it widens
    the margin for distant relatives when it is below `GENOME_CM`.

    Across families only a duplicate is flagged. Within a family the rule is
    chosen by the pedigree relationship and the expected KING value. A pair
    recorded as parent and child or full siblings, a pair whose expected KING
    degree is duplicate, and a pair with pedigree kinship 0 get the strict rule:
    flagged when a recorded parent and child have IBS0 above the limit, when a
    first-degree pair that is not parent and child looks like one, or when the
    degrees differ and the kinships are further apart than `KINSHIP_MARGIN`.
    Unrelated people share no genome by descent, so undeclared consanguinity
    between them is flagged.

    Every other pair, including a consanguineous pair whose kinship is in the
    first-degree range, has a realized kinship that spreads widely around the
    pedigree value (a grandparent pair can look like a third-degree pair). It
    is flagged when it looks like a duplicate or parent and child (such pairs
    never have IBS0 near 0), or when its observed degree
    differs from the expected degree and the observed and expected KING values
    differ by more than the larger of `KINSHIP_MARGIN` and `spread_margin` of the
    pedigree kinship (the value the spread was fitted on).
    """
    if label == NOT_CLASSIFIED:
        return False
    if not recorded.same_family:
        return label == DUPLICATE
    if (
        recorded.parent_offspring
        or recorded.full_siblings
        or recorded.kinship <= 0
        or degree_label(recorded.king) == DUPLICATE
    ):
        return _is_flagged_close(recorded, kinship, ibs0, label)
    if label in (PARENT_OFFSPRING, DUPLICATE):
        return True
    margin = max(KINSHIP_MARGIN, spread_margin(recorded.kinship, span_cm))
    differs = degree_label(kinship) != degree_label(recorded.king)
    return differs and abs(kinship - recorded.king) > margin


def _is_flagged_close(
    recorded: Recorded, kinship: float, ibs0: float, label: str
) -> bool:
    """The strict rule, for close relatives and for pairs with pedigree kinship 0."""
    if recorded.parent_offspring:
        if ibs0 > PARENT_IBS0_LIMIT:
            return True
    elif degree_label(recorded.king) == FIRST_DEGREE and label == PARENT_OFFSPRING:
        return True
    differs = degree_label(kinship) != degree_label(recorded.king)
    return differs and abs(kinship - recorded.king) > KINSHIP_MARGIN


def recorded_pairs(
    pedigree: Pedigree, rows: Sequence[int]
) -> dict[tuple[int, int], Recorded]:
    """The pedigree relationship of every pair of `rows`, keyed by position."""
    phi = kinship_matrix(pedigree.father_idx, pedigree.mother_idx)
    king = king_expectation(phi)
    parent_offspring = parent_offspring_matrix(pedigree)
    full_siblings = full_sibling_matrix(pedigree)
    fids = pedigree.frame["fid"].to_list()
    return {
        (a, b): Recorded(
            kinship=float(phi[ra, rb]),
            king=float(king[ra, rb]),
            parent_offspring=bool(parent_offspring[ra, rb]),
            full_siblings=bool(full_siblings[ra, rb]),
            same_family=fids[ra] == fids[rb],
        )
        for (a, ra), (b, rb) in itertools.combinations(enumerate(rows), 2)
    }


def relatedness_check(
    markers: Markers,
    genotypes: Genotypes,
    pedigree: Pedigree,
    samples: SampleMap,
    pop: str,
) -> RelatednessCheck:
    """Compare observed and expected relatedness of every genotyped pair."""
    rows = relatedness_markers(markers, pop)
    bins = span_bins(markers, rows)
    calls = genotypes.calls[rows]
    observed = king_robust(calls)
    spans = pair_spans(calls, bins)
    ids = genotypes.sample_ids
    records = []
    for (a, b), recorded in recorded_pairs(pedigree, samples.genotyped()).items():
        kin, ibs0 = float(observed.kinship[a, b]), float(observed.ibs0[a, b])
        n, span = int(observed.markers[a, b]), int(spans[a, b])
        label = observed_label(kin, ibs0, n, span)
        records.append(
            (
                *ids[a],
                *ids[b],
                recorded.kinship,
                recorded.king,
                recorded.label,
                kin,
                ibs0,
                n,
                span,
                label,
                is_flagged(recorded, kin, ibs0, label, span),
            )
        )
    no_het = tuple(ids[i] for i in np.flatnonzero(observed.heterozygous == 0))
    return RelatednessCheck(
        pairs=pl.DataFrame(records, schema=PAIR_SCHEMA, orient="row"),
        markers=int(rows.size),
        span_cm=covered_cm(bins),
        no_heterozygous=no_het,
    )


PAIR_SCHEMA = {
    "fid1": pl.String,
    "iid1": pl.String,
    "fid2": pl.String,
    "iid2": pl.String,
    "expected_kinship": pl.Float64,
    "expected_king": pl.Float64,
    "expected": pl.String,
    "observed_kinship": pl.Float64,
    "ibs0": pl.Float64,
    "markers": pl.Int64,
    "span_cm": pl.Int64,
    "observed": pl.String,
    "flagged": pl.Boolean,
}
TABLE_HEADER = (
    "FID1",
    "IID1",
    "FID2",
    "IID2",
    "ExpectedKinship",
    "ExpectedKING",
    "Expected",
    "ObservedKinship",
    "IBS0",
    "Markers",
    "SpanCM",
    "Observed",
    "Flagged",
)


def pair_message(row: dict) -> str:
    """A warning naming both individuals and both relationships."""
    return (
        f"Individuals {row['fid1']} {row['iid1']} and {row['fid2']} {row['iid2']} "
        f"are {row['expected']} in the pedigree (pedigree kinship "
        f"{row['expected_kinship']:.3f}, expected KING-robust "
        f"{row['expected_king']:.3f}) but look {row['observed']} (KING-robust "
        f"{row['observed_kinship']:.3f}, IBS0 {row['ibs0']:.4f} over "
        f"{row['markers']} markers). Check for a sample swap or a pedigree error."
    )


def no_heterozygous_message(fid: str, iid: str, markers: int) -> str:
    """A message about an individual whose relatedness cannot be estimated."""
    return (
        f"Individual {fid} {iid} has no heterozygous calls at the {markers} "
        "relatedness markers, so its relatedness cannot be estimated. Check its "
        "calls."
    )


def cross_family_message(pairs: pl.DataFrame) -> str:
    """One warning for every related pair across families."""
    first = pairs.row(0, named=True)
    return (
        f"{pairs.height} pairs of individuals in different families look related, "
        f"for example {first['fid1']} {first['iid1']} and {first['fid2']} "
        f"{first['iid2']} ({first['observed']}); see {RELATEDNESS_TABLE}. This is "
        "expected when a pedigree is split into sub-pedigrees; otherwise check "
        "for a sample swap."
    )


def enforce_relatedness_check(
    check: RelatednessCheck, policy: RelatednessCheckPolicy, hint: str = ""
) -> None:
    """Warn about, or stop on, pairs whose relatedness disagrees with the pedigree.

    Flagged pairs and individuals without heterozygous calls give one warning
    each with `warn`; `fail` stops with all of them in the message. A check that
    could not run, and relatives across families, only ever warn; `hint`, if given,
    is added to the warning that says the check could not run.
    """
    if policy is RelatednessCheckPolicy.OFF:
        return
    if check.status != RUN:
        message = " ".join(
            part for part in (f"Relatedness check {check.status}.", hint) if part
        )
        warnings.warn(message, RelatednessWarning, stacklevel=2)
    problems = [
        no_heterozygous_message(fid, iid, check.markers)
        for fid, iid in check.no_heterozygous
    ] + [pair_message(row) for row in check.flagged.iter_rows(named=True)]
    if problems and policy is RelatednessCheckPolicy.FAIL:
        raise InputError("\n".join(problems))
    for message in problems:
        warnings.warn(message, RelatednessWarning, stacklevel=2)
    if not (cross := check.cross_family).is_empty():
        warnings.warn(cross_family_message(cross), RelatednessWarning, stacklevel=2)


def format_value(value: object) -> str:
    """A table field: floats to four decimals, NaN as NA, booleans as Yes or No."""
    if isinstance(value, bool):
        return "Yes" if value else "No"
    if isinstance(value, float):
        return f"{value:.4f}" if np.isfinite(value) else NOT_CLASSIFIED
    return str(value)


def write_relatedness(path: Path, check: RelatednessCheck) -> None:
    """Every genotyped pair, tab-separated, with a header line."""
    lines = ("\t".join(format_value(v) for v in row) for row in check.pairs.iter_rows())
    write_lines(path, lines, header="\t".join(TABLE_HEADER))


@dataclass(frozen=True)
class RelatednessSummary:
    """The check's setting and outcome, for run.json.

    `status` is `run`, `off`, or why the check could not run. `flagged` and
    `cross_family` hold table rows; `no_heterozygous` holds "FID IID" names.
    """

    policy: str
    status: str
    markers: int
    span_cm: int
    pairs: int
    flagged: list[dict]
    cross_family: list[dict]
    no_heterozygous: list[str]


def json_rows(frame: pl.DataFrame) -> list[dict]:
    """Table rows without the flag column, for run.json."""
    return frame.drop("flagged").to_dicts()


def summarise_relatedness(
    check: RelatednessCheck | None, policy: RelatednessCheckPolicy
) -> RelatednessSummary:
    """What run.json records about the check; nothing but the policy when off."""
    if check is None:
        return RelatednessSummary(str(policy), "off", 0, 0, 0, [], [], [])
    return RelatednessSummary(
        policy=str(policy),
        status=check.status,
        markers=check.markers,
        span_cm=check.span_cm,
        pairs=check.pairs.height,
        flagged=json_rows(check.flagged),
        cross_family=json_rows(check.cross_family),
        no_heterozygous=[f"{fid} {iid}" for fid, iid in check.no_heterozygous],
    )
