"""Relatedness check: observed kinship of genotyped pairs against the pedigree.

Observed kinship is KING-robust (Manichaikul et al. 2010), compared with its pedigree
expectation (`king_expectation`). Across families only a duplicate is flagged.
The flag rules are in docs/outputs.md and their simulation basis in docs/testing.md.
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

# Lowest kinship of a duplicate, first, second and third degree pair (KING).
DEGREE_BOUNDS = (0.354, 0.177, 0.0884, 0.0442)
DUPLICATE = "duplicate"
FIRST_DEGREE = "first degree"
DEGREE_LABELS = (DUPLICATE, FIRST_DEGREE, "second degree", "third degree")
UNRELATED = "unrelated"
# SD of observed kinship beyond the first degree = SCALE * kinship ** EXPONENT,
# fitted by `scripts/kinship_spread.py`.
SPREAD_SCALE = 0.0309
SPREAD_EXPONENT = 0.323
# At whole-genome coverage about 0.1% of true pairs fall outside SPREAD_Z SDs.
SPREAD_Z = 4.0
# Autosomal cM the spread was fitted on. It grows as sqrt(GENOME_CM / span).
GENOME_CM = 3_545
PARENT_OFFSPRING = "parent-offspring"
FULL_SIBLINGS = "full siblings"
NOT_CLASSIFIED = "NA"
RUN = "run"

MAX_MARKERS = 100_000
MIN_MAF = 0.05
MIN_PAIR_MARKERS = 1_000
# Least autosomal cM a pair's shared markers must cover, because on chr22 alone
# about half of true full siblings fall outside the first degree.
MIN_SPAN_CM = 1_750
# A bin counts in full when it holds a marker.
SPAN_BIN_CM = 5
KINSHIP_MARGIN = 0.03
# Highest IBS0 of a parent and child. Full siblings are usually near 0.02.
PARENT_IBS0_LIMIT = 0.005


class RelatednessWarning(LinkdatagenWarning):
    """A pair's observed relatedness differs from its pedigree relationship."""


@dataclass(frozen=True)
class ObservedKinship:
    """KING-robust kinship (NaN without heterozygous calls), IBS0, markers."""

    kinship: np.ndarray
    ibs0: np.ndarray
    markers: np.ndarray
    heterozygous: np.ndarray


@dataclass(frozen=True)
class Recorded:
    """What the pedigree says about a pair."""

    kinship: float
    king: float
    parent_offspring: bool
    full_siblings: bool
    same_family: bool

    @property
    def label(self) -> str:
        if self.parent_offspring:
            return PARENT_OFFSPRING
        if self.full_siblings:
            return FULL_SIBLINGS
        return degree_label(self.kinship)


@dataclass(frozen=True)
class RelatednessCheck:
    """One row per genotyped pair (columns in `PAIR_SCHEMA`), and markers used."""

    pairs: pl.DataFrame
    markers: int
    span_cm: int
    no_heterozygous: tuple[tuple[str, str], ...] = ()

    @property
    def flagged(self) -> pl.DataFrame:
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
    """Expected kinship of every pair of pedigree rows (founders outbred, unrelated)."""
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
    """What KING-robust should show for pedigree kinships `phi` (low if inbred)."""
    inbreeding = 2.0 * np.diag(phi) - 1.0
    total = inbreeding[:, None] + inbreeding[None, :]
    highest = np.maximum(inbreeding[:, None], inbreeding[None, :])
    return 0.5 - (2.0 + total - 4.0 * phi) / (4.0 * (1.0 - highest))


def parent_offspring_matrix(pedigree: Pedigree) -> np.ndarray:
    n = pedigree.father_idx.size
    linked = np.zeros((n, n), dtype=bool)
    for parents in (pedigree.father_idx, pedigree.mother_idx):
        child = np.flatnonzero(parents >= 0)
        linked[child, parents[child]] = True
    return linked | linked.T


def full_sibling_matrix(pedigree: Pedigree) -> np.ndarray:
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
    """Autosomal `SPAN_BIN_CM` bin of each marker at `rows`, or -1 for none."""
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
    return SPAN_BIN_CM * int(np.unique(bins[bins >= 0]).size)


def pair_spans(calls: np.ndarray, bins: np.ndarray) -> np.ndarray:
    """cM covered by bins where both columns of `calls` have a call, per pair."""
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
    for bound, label in zip(DEGREE_BOUNDS, DEGREE_LABELS, strict=True):
        if kinship > bound:
            return label
    return UNRELATED


def spread_margin(kinship: float, span_cm: float = GENOME_CM) -> float:
    """`SPREAD_Z` SDs of realized kinship, widened by sqrt(GENOME_CM / span_cm)."""
    if kinship <= 0:
        return KINSHIP_MARGIN
    widening = max(1.0, (GENOME_CM / max(span_cm, 1.0)) ** 0.5)
    return SPREAD_Z * SPREAD_SCALE * kinship**SPREAD_EXPONENT * widening


def observed_label(kinship: float, ibs0: float, markers: int, span_cm: int) -> str:
    """Observed degree, first degree split by IBS0, or `NA` if too few markers."""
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

    Close relatives and kinship-0 pairs get the strict rule. Others get `spread_margin`
    because the realized kinship of distant relatives spreads widely.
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
    return (
        f"Individuals {row['fid1']} {row['iid1']} and {row['fid2']} {row['iid2']} "
        f"are {row['expected']} in the pedigree (pedigree kinship "
        f"{row['expected_kinship']:.3f}, expected KING-robust "
        f"{row['expected_king']:.3f}) but look {row['observed']} (KING-robust "
        f"{row['observed_kinship']:.3f}, IBS0 {row['ibs0']:.4f} over "
        f"{row['markers']} markers). Check for a sample swap or a pedigree error."
    )


def no_heterozygous_message(fid: str, iid: str, markers: int) -> str:
    return (
        f"Individual {fid} {iid} has no heterozygous calls at the {markers} "
        "relatedness markers, so its relatedness cannot be estimated. Check its "
        "calls."
    )


def cross_family_message(pairs: pl.DataFrame) -> str:
    first = pairs.row(0, named=True)
    return (
        f"{pairs.height} pairs of individuals in different families look related, "
        f"for example {first['fid1']} {first['iid1']} and {first['fid2']} "
        f"{first['iid2']} ({first['observed']}); see {RELATEDNESS_TABLE}. This is "
        "expected when a pedigree is split into sub-pedigrees; otherwise check "
        "for a sample swap."
    )


def enforce_relatedness_check(
    check: RelatednessCheck, policy: RelatednessCheckPolicy
) -> None:
    """Warn about, or stop on, pairs whose relatedness disagrees with the pedigree.

    A check that could not run, and relatives across families, only ever warn.
    """
    if policy is RelatednessCheckPolicy.OFF:
        return
    if check.status != RUN:
        message = f"Relatedness check {check.status}."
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
    lines = ("\t".join(format_value(v) for v in row) for row in check.pairs.iter_rows())
    write_lines(path, lines, header="\t".join(TABLE_HEADER))


@dataclass(frozen=True)
class RelatednessSummary:
    """The check's setting and outcome, for run.json."""

    policy: str
    status: str
    markers: int
    span_cm: int
    pairs: int
    flagged: list[dict]
    cross_family: list[dict]
    no_heterozygous: list[str]


def json_rows(frame: pl.DataFrame) -> list[dict]:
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
