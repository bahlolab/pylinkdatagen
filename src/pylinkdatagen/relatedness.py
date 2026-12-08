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
"""

import itertools
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.chromosomes import AUTOSOMES
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.output import write_lines
from pylinkdatagen.model import MISSING, Genotypes, Markers, Pedigree, SampleMap
from pylinkdatagen.options import RelatednessCheckPolicy

RELATEDNESS_TABLE = "relatedness.txt"
"""File name of the table of every genotyped pair."""

DEGREE_BOUNDS = (0.354, 0.177, 0.0884, 0.0442)
"""Lowest kinship of a duplicate, first, second and third degree pair (KING)."""
DEGREE_LABELS = ("duplicate", "first degree", "second degree", "third degree")
UNRELATED = "unrelated"
PARENT_OFFSPRING = "parent-offspring"
FULL_SIBLINGS = "full siblings"
NOT_CLASSIFIED = "NA"

MAX_MARKERS = 100_000
"""Markers used at most, spread evenly over the eligible ones."""
MIN_MAF = 0.05
"""Smallest minor allele frequency of a marker used."""
MIN_PAIR_MARKERS = 1_000
"""Fewest markers called in both individuals for a pair to be classified."""
KINSHIP_MARGIN = 0.03
"""A degree mismatch is flagged only when the kinships differ by more than this."""
PARENT_IBS0_LIMIT = 0.005
"""Highest IBS0 of a parent and child; full siblings are usually near 0.02 or more."""


class RelatednessWarning(UserWarning):
    """A pair's observed relatedness differs from its pedigree relationship."""


@dataclass(frozen=True)
class ObservedKinship:
    """KING-robust kinship, IBS0 rate and shared markers of every sample pair."""

    kinship: np.ndarray
    ibs0: np.ndarray
    markers: np.ndarray


@dataclass(frozen=True)
class RelatednessCheck:
    """One row per pair of genotyped individuals, and the markers used.

    `pairs` has `fid1`, `iid1`, `fid2`, `iid2`, `expected_kinship` (from the
    pedigree), `expected_king` (what KING-robust should show for it), `expected`,
    `observed_kinship`, `ibs0`, `markers`, `observed` and `flagged`. The degrees
    in `expected` and `observed` are on the KING-robust scale.
    """

    pairs: pl.DataFrame
    markers: int

    @property
    def flagged(self) -> pl.DataFrame:
        """The pairs whose observed relatedness disagrees with the pedigree."""
        return self.pairs.filter(pl.col("flagged"))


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


def relatedness_markers(markers: Markers, pop: str) -> np.ndarray:
    """Row indices of the markers used: autosomal, common, evenly thinned."""
    freq = markers.frame[pop].cast(pl.Float64).to_numpy()
    maf = np.minimum(freq, 1.0 - freq)
    autosomal = markers.frame["chrom"].is_in(AUTOSOMES).to_numpy()
    rows = np.flatnonzero(autosomal & (maf >= MIN_MAF))
    if rows.size <= MAX_MARKERS:
        return rows
    return rows[np.linspace(0, rows.size - 1, MAX_MARKERS).round().astype(np.int64)]


def king_robust(calls: np.ndarray) -> ObservedKinship:
    """KING-robust kinship and IBS0 of every pair of columns of `calls`.

    Uses markers called in both samples. With het_i the heterozygous calls of
    sample i at those markers, the kinship is
    (hethet - 2 ibs0) / (2 min(het_i, het_j)) + 1/2
    - (het_i + het_j) / (4 min(het_i, het_j)).
    """
    called = (calls != MISSING).astype(np.float64)
    het = (calls == 1).astype(np.float64)
    hom_a = (calls == 0).astype(np.float64)
    hom_b = (calls == 2).astype(np.float64)
    both = called.T @ called
    hethet = het.T @ het
    opposite = hom_a.T @ hom_b
    opposite += opposite.T
    het_i = het.T @ called
    het_j = het_i.T
    low = np.minimum(het_i, het_j)
    with np.errstate(divide="ignore", invalid="ignore"):
        kinship = (
            (hethet - 2 * opposite) / (2 * low) + 0.5 - (het_i + het_j) / (4 * low)
        )
        ibs0 = opposite / both
    return ObservedKinship(kinship=kinship, ibs0=ibs0, markers=both.astype(np.int64))


def degree_label(kinship: float) -> str:
    """The KING degree of a kinship coefficient."""
    for bound, label in zip(DEGREE_BOUNDS, DEGREE_LABELS, strict=True):
        if kinship > bound:
            return label
    return UNRELATED


def observed_label(kinship: float, ibs0: float, markers: int) -> str:
    """The observed relationship: a degree, with first degree split by IBS0."""
    if markers < MIN_PAIR_MARKERS or np.isnan(kinship):
        return NOT_CLASSIFIED
    label = degree_label(kinship)
    if label == DEGREE_LABELS[1]:
        return PARENT_OFFSPRING if ibs0 <= PARENT_IBS0_LIMIT else FULL_SIBLINGS
    return label


def expected_label(kinship: float, parent_offspring: bool) -> str:
    """The pedigree relationship: parent-offspring, or the degree of its kinship."""
    return PARENT_OFFSPRING if parent_offspring else degree_label(kinship)


def is_flagged(
    expected: float, observed: float, parent_offspring: bool, ibs0: float, label: str
) -> bool:
    """Whether an observed pair disagrees with the pedigree.

    The degrees must differ and the kinships be further apart than
    `KINSHIP_MARGIN`, so an expected kinship near a cut point is not flagged by
    noise; or the pedigree says parent and child and IBS0 is above the limit.
    """
    if label == NOT_CLASSIFIED:
        return False
    if parent_offspring and ibs0 > PARENT_IBS0_LIMIT:
        return True
    differs = degree_label(observed) != degree_label(expected)
    return differs and abs(observed - expected) > KINSHIP_MARGIN


def parent_offspring_matrix(pedigree: Pedigree) -> np.ndarray:
    """True where one pedigree row is a recorded parent of the other."""
    n = pedigree.father_idx.size
    linked = np.zeros((n, n), dtype=bool)
    for parents in (pedigree.father_idx, pedigree.mother_idx):
        child = np.flatnonzero(parents >= 0)
        linked[child, parents[child]] = True
    return linked | linked.T


def relatedness_check(
    markers: Markers,
    genotypes: Genotypes,
    pedigree: Pedigree,
    samples: SampleMap,
    pop: str,
) -> RelatednessCheck:
    """Compare observed and expected relatedness of every genotyped pair."""
    rows = relatedness_markers(markers, pop)
    observed = king_robust(genotypes.calls[rows])
    phi = kinship_matrix(pedigree.father_idx, pedigree.mother_idx)
    king = king_expectation(phi)
    parent_offspring = parent_offspring_matrix(pedigree)
    ped_rows = samples.genotyped()
    records = []
    for a, b in itertools.combinations(range(len(ped_rows)), 2):
        ra, rb = ped_rows[a], ped_rows[b]
        exp, po = float(king[ra, rb]), bool(parent_offspring[ra, rb])
        kin, ibs0 = float(observed.kinship[a, b]), float(observed.ibs0[a, b])
        n = int(observed.markers[a, b])
        label = observed_label(kin, ibs0, n)
        records.append(
            (
                *genotypes.sample_ids[a],
                *genotypes.sample_ids[b],
                float(phi[ra, rb]),
                exp,
                expected_label(exp, po),
                kin,
                ibs0,
                n,
                label,
                is_flagged(exp, kin, po, ibs0, label),
            )
        )
    pairs = pl.DataFrame(records, schema=PAIR_SCHEMA, orient="row")
    return RelatednessCheck(pairs=pairs, markers=int(rows.size))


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
    "Observed",
    "Flagged",
)


def pair_message(row: dict) -> str:
    """A warning naming both individuals and both relationships."""
    return (
        f"Individuals {row['fid1']} {row['iid1']} and {row['fid2']} {row['iid2']} "
        f"are {row['expected']} in the pedigree (kinship "
        f"{row['expected_kinship']:.3f}) but look {row['observed']} (kinship "
        f"{row['observed_kinship']:.3f}, IBS0 {row['ibs0']:.4f} over "
        f"{row['markers']} markers). Check for a sample swap or a pedigree error."
    )


def enforce_relatedness_check(
    check: RelatednessCheck, policy: RelatednessCheckPolicy
) -> None:
    """Warn about, or stop on, pairs whose relatedness disagrees with the pedigree.

    `warn` gives one warning per pair; `fail` stops with every pair in the message.
    """
    if policy is RelatednessCheckPolicy.OFF:
        return
    messages = [pair_message(row) for row in check.flagged.iter_rows(named=True)]
    if messages and policy is RelatednessCheckPolicy.FAIL:
        raise InputError("\n".join(messages))
    for message in messages:
        warnings.warn(message, RelatednessWarning, stacklevel=2)


def format_value(value: object) -> str:
    """A table field: floats to four decimals, NaN as NA, booleans as Yes or No."""
    if isinstance(value, bool):
        return "Yes" if value else "No"
    if isinstance(value, float):
        return NOT_CLASSIFIED if np.isnan(value) else f"{value:.4f}"
    return str(value)


def write_relatedness(path: Path, check: RelatednessCheck) -> None:
    """Every genotyped pair, tab-separated, with a header line."""
    lines = ("\t".join(format_value(v) for v in row) for row in check.pairs.iter_rows())
    write_lines(path, lines, header="\t".join(TABLE_HEADER))


@dataclass(frozen=True)
class RelatednessSummary:
    """The check's setting, markers and pairs, and the flagged pairs, for run.json."""

    policy: str
    markers: int
    pairs: int
    flagged: list[dict]


def summarise_relatedness(
    check: RelatednessCheck | None, policy: RelatednessCheckPolicy
) -> RelatednessSummary:
    """What run.json records about the check; nothing but the policy when off."""
    if check is None:
        return RelatednessSummary(str(policy), 0, 0, [])
    return RelatednessSummary(
        policy=str(policy),
        markers=check.markers,
        pairs=check.pairs.height,
        flagged=check.flagged.drop("flagged").to_dicts(),
    )
