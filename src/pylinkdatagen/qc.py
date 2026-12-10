"""The sex check and Mendelian error checks r997 runs before marker selection.

Follows r997 `mendelian_errors` (linkdatagen.pl L2963-3762), which does both in one
pass. The sex check (L3027-3142) measures each genotyped individual's heterozygosity
on X and call rate on Y, with a z-score against the mean of the same sex; it also
sets heterozygous male X calls to missing and counts each as an error. The Mendel
check (L3282-3401) then compares each genotyped child that has a genotyped parent
with its parents, on the calls left after that wipe. The action chosen for SNPs with
errors (L3687-3755) keeps them, removes them, or wipes them in the families that
show the error.

r997 tests chromosome names with two patterns: the sex check takes names ending in
X, the male-child Mendel rule and the per-chromosome counts take names equal to X.
With `chr` prefixes stripped these agree; both are kept so the port follows r997.
"""

import dataclasses
import math
import warnings
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np
import polars as pl

from pylinkdatagen.chromosomes import AUTOSOMES
from pylinkdatagen.errors import InputError, LinkdatagenWarning
from pylinkdatagen.model import (
    MISSING,
    Genotypes,
    Markers,
    Pedigree,
    SampleMap,
    subset_rows,
)
from pylinkdatagen.options import MendelAction, SexCheckPolicy, WfhbsMode
from pylinkdatagen.stats import sequential_mean

SEX_Z_LIMIT = 5.0
"""r997 stops when a sex-specific z-score is above this in absolute value."""

MALE = 1
FEMALE = 2
SEX_LABELS = {0: "unknown", MALE: "male", FEMALE: "female"}
"""Pedigree sex codes as the words used in messages and tables."""
MALE_MAX_X_HET_RATIO = 0.2
"""Below this X-to-autosome heterozygosity ratio, an individual is inferred male.

The ratio is heterozygosity on X (outside the pseudoautosomal regions) over
heterozygosity on chromosomes 1 to 22, on called genotypes. A male has one X, so
his X heterozygotes are calling errors: on public WGS families males had X
heterozygosity of 0.0000 to 0.0007, a ratio well under 0.01 on any calling route.
The limit leaves room for a noisy male without reaching any female.
"""
FEMALE_MIN_X_HET_RATIO = 0.4
"""Above this X-to-autosome heterozygosity ratio, an individual is inferred female.

On public WGS families females had X heterozygosity of 0.14 to 0.18 when every
site is called and 0.35 to 0.41 when only variant sites are, which is about 0.6
to 1 times their autosomal heterozygosity on the same route (X carries less
diversity than the autosomes). The limit sits well below that range. A ratio
between the two limits is ambiguous: a contaminated sample, a mixture, a sex
chromosome aneuploidy or mosaic, or too few X markers.
"""
MIN_X_CALLS = 500
"""Fewest called X genotypes (outside the PARs) for the ratio to infer a sex.

With fewer, the heterozygosity estimate is too noisy: at the lowest female X
heterozygosity seen (0.14, all-sites route) 500 calls give a standard error of
about 0.016, or about 0.07 on the ratio, so a female at a ratio of 0.6 is three
standard errors above `FEMALE_MIN_X_HET_RATIO`. A run restricted to a short X
region, or a sample with few X calls, is left unchecked instead of flagged.
"""
MIN_AUTOSOME_CALLS = 1_000
"""Fewest called genotypes on chromosomes 1 to 22 for the ratio to infer a sex.

The autosomal rate is the ratio's denominator; 1,000 calls keep its relative
standard error near 6% at the lowest autosomal heterozygosity expected (about
0.2 on an all-sites route).
"""
AMBIGUOUS = 0
"""Inferred sex code when the ratio lies between the male and female limits."""
NOT_INFERRED = -1
"""Inferred sex code when the ratio cannot be computed or rests on too few calls."""
CHUNK_ROWS = 1 << 20
"""Markers counted at a time, so whole-genome call matrices are never copied."""
INFERRED_LABELS = {
    NOT_INFERRED: "na",
    AMBIGUOUS: "ambiguous",
    MALE: "male",
    FEMALE: "female",
}
"""Inferred sex codes as the words used in messages and tables."""
X_SLOT = 22
"""Chromosome slot of X; 0 to 21 are chromosomes 1 to 22."""
NO_SLOT = -1
"""Slot of chromosomes r997 does not count (Y, MT and others)."""


class SexCheckWarning(LinkdatagenWarning):
    """An individual's X heterozygosity is unlikely for the recorded sex."""


@dataclass(frozen=True)
class ChromosomeClasses:
    """Per-marker chromosome tests, matching r997's patterns on the name."""

    numbered: np.ndarray
    """The name contains a digit."""
    x_suffix: np.ndarray
    """The name ends in X (r997's sex-check pattern)."""
    x: np.ndarray
    """The name is exactly `X`."""
    y: np.ndarray
    """The name is exactly `Y`."""
    slot: np.ndarray
    """0 to 21 for chromosomes 1 to 22, 22 for `X`, -1 otherwise."""
    group: np.ndarray
    """As `slot`, but every name ending in X goes to 22 (the `MendelErrors.txt` order)."""


@dataclass(frozen=True)
class QcInputs:
    """What the sex and Mendel checks read: called genotypes, pedigree and classes."""

    genotypes: Genotypes
    pedigree: Pedigree
    samples: SampleMap
    classes: ChromosomeClasses


@dataclass(frozen=True)
class SexCheck:
    """Sex-check statistics per pedigree row (NaN where r997 prints `na`)."""

    sex: np.ndarray
    genotyped: np.ndarray
    x_het_rate: np.ndarray
    """Heterozygous calls over called genotypes on chromosomes ending in X."""
    z: np.ndarray
    """X heterozygosity standardised against the mean of the same sex."""
    y_call_rate: np.ndarray
    """Called genotypes over the number of Y SNPs."""
    y_snps: int
    autosome_het_rate: np.ndarray
    """Heterozygous calls over called genotypes on chromosomes 1 to 22."""
    x_het_ratio: np.ndarray
    """`x_het_rate` over `autosome_het_rate`: the absolute sex check's statistic."""
    inferred_sex: np.ndarray
    """Sex inferred from `x_het_ratio`: MALE, FEMALE, AMBIGUOUS or NOT_INFERRED."""
    x_snps: int
    """Markers on chromosomes ending in X."""
    x_calls: np.ndarray
    """Called genotypes on chromosomes ending in X (0 where not genotyped)."""
    autosome_calls: np.ndarray
    """Called genotypes on chromosomes 1 to 22 (0 where not genotyped)."""

    def unchecked(self, row: int) -> str | None:
        """Why a genotyped row's ratio is not used to infer a sex, or None."""
        if self.x_calls[row] < MIN_X_CALLS:
            return f"fewer than {MIN_X_CALLS} X calls"
        if self.autosome_calls[row] < MIN_AUTOSOME_CALLS:
            return f"fewer than {MIN_AUTOSOME_CALLS} autosomal calls"
        return None


@dataclass(frozen=True)
class SexCall:
    """One genotyped individual's absolute sex check, as run.json records it."""

    fid: str
    iid: str
    recorded: str
    x_calls: int
    autosome_calls: int
    x_het_rate: float | None
    autosome_het_rate: float | None
    x_het_ratio: float | None
    inferred: str
    flag: str | None
    """Why the individual is flagged, or None."""


@dataclass(frozen=True)
class MaskedX:
    """An individual of unknown sex whose X calls the run set missing."""

    fid: str
    iid: str


@dataclass(frozen=True)
class MendelCheck:
    """Mendelian errors, including heterozygous male X calls, and the wiped calls.

    `errors` is markers by genotyped samples: True where that sample's call is an
    error (a male X heterozygote, or a child inconsistent with its parents). The
    per-row arrays follow pedigree order and are 0 or False where not genotyped.
    """

    errors: np.ndarray
    genotypes: Genotypes
    sex: np.ndarray
    genotyped: np.ndarray
    checked: np.ndarray
    """A genotyped child with at least one genotyped parent."""
    sample_errors: np.ndarray
    """r997's per-individual error count (`ME_Freq`)."""
    called: np.ndarray
    """Called genotypes on chromosomes 1 to 22 and X, before the male X wipe."""
    called_x: np.ndarray
    """Called genotypes on chromosome X, before the male X wipe."""
    classes: ChromosomeClasses
    """Chromosome tests of each marker."""
    families: tuple[str, ...]
    """Families with a genotyped member, in pedigree order."""
    member_of: np.ndarray
    """Index into `families` of each genotyped sample."""
    family_flags: np.ndarray
    """Markers by families: an error in any member of the family."""

    @property
    def snp_errors(self) -> np.ndarray:
        """Number of errors at each marker, over all samples."""
        return self.errors.sum(axis=1)


def chromosome_classes(markers: Markers) -> ChromosomeClasses:
    """Classify each marker's chromosome name as r997's checks do.

    Each distinct name is classified once, then joined back to the markers.
    """
    chrom = pl.col("chrom")
    names = markers.frame.select(chrom.unique()).with_columns(
        chrom.str.contains(r"\d").fill_null(False).alias("numbered"),
        chrom.str.ends_with("X").fill_null(False).alias("x_suffix"),
        (chrom == "X").fill_null(False).alias("x"),
        (chrom == "Y").fill_null(False).alias("y"),
        chrom.replace_strict(
            {name: i for i, name in enumerate(AUTOSOMES)},
            default=NO_SLOT,
            return_dtype=pl.Int8,
        )
        .fill_null(NO_SLOT)
        .alias("autosome"),
    )
    classes = markers.frame.select("chrom").join(
        names, on="chrom", how="left", nulls_equal=True, maintain_order="left"
    )
    numbered, x_suffix, x, y, autosome = (
        classes[c].to_numpy() for c in ("numbered", "x_suffix", "x", "y", "autosome")
    )
    slot = np.where(x, X_SLOT, autosome)
    group = np.where(x_suffix & ~numbered, X_SLOT, autosome)
    return ChromosomeClasses(numbered, x_suffix, x, y, slot, group)


def qc_inputs(
    markers: Markers, genotypes: Genotypes, pedigree: Pedigree, samples: SampleMap
) -> QcInputs:
    """Bundle the checks' inputs, classifying the chromosomes once."""
    return QcInputs(genotypes, pedigree, samples, chromosome_classes(markers))


def pedigree_sexes(pedigree: Pedigree) -> np.ndarray:
    """The sex column as integers: 0 unknown, 1 male, 2 female."""
    return pedigree.frame["sex"].cast(pl.Int8).to_numpy()


def genotyped_mask(samples: SampleMap) -> np.ndarray:
    """True for pedigree rows with genotypes."""
    return np.array(samples.columns) != 0


def sex_z_scores(het_rate: np.ndarray, sex: np.ndarray) -> np.ndarray:
    """Standardise X heterozygosity within each sex; NaN for unknown sex or no X.

    The variance is that of a proportion, mean * (1 - mean) / n. A zero mean gives
    z = 0, as in r997; a mean of 1 is an error, where r997 dies dividing by zero.
    """
    z = np.full(het_rate.shape, np.nan)
    for code in (MALE, FEMALE):
        group = (sex == code) & ~np.isnan(het_rate)
        n = int(group.sum())
        if n == 0:
            continue
        mean = sequential_mean(het_rate[group])
        if mean == 0:
            z[group] = 0.0
            continue
        if mean == 1:
            raise InputError(
                f"Every genotyped {SEX_LABELS[code]} is heterozygous at every X SNP; "
                "the sex check cannot be computed. Please check your data."
            )
        z[group] = (het_rate[group] - mean) / math.sqrt(mean * (1 - mean) / n)
    return z


def per_row(values: np.ndarray, genotyped: np.ndarray, fill: float) -> np.ndarray:
    """Spread per-sample values (genotyped order) over pedigree rows."""
    out = np.full(genotyped.shape, fill, dtype=np.result_type(values, type(fill)))
    out[genotyped] = values
    return out


def masked_counts(calls: np.ndarray, rows: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Called and heterozygous genotypes per sample over the markers in `rows`.

    The matrix is read `CHUNK_ROWS` markers at a time, so at most one chunk is
    copied however many markers `rows` selects.
    """
    called = np.zeros(calls.shape[1], dtype=np.int64)
    hets = np.zeros(calls.shape[1], dtype=np.int64)
    for start in range(0, calls.shape[0], CHUNK_ROWS):
        block = calls[start : start + CHUNK_ROWS][rows[start : start + CHUNK_ROWS]]
        called += (block != MISSING).sum(axis=0)
        hets += (block == 1).sum(axis=0)
    return called, hets


def rate(numerator: np.ndarray, denominator: np.ndarray) -> np.ndarray:
    """`numerator / denominator`, NaN where the denominator is 0."""
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(denominator > 0, numerator / denominator, np.nan)


def het_ratio(x_rate: np.ndarray, autosome_rate: np.ndarray) -> np.ndarray:
    """X heterozygosity over autosomal heterozygosity.

    NaN where either rate is NaN or the autosomal rate is 0; 0 where the X rate
    is 0 and the autosomal rate is not.
    """
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(autosome_rate > 0, x_rate / autosome_rate, np.nan)


def infer_sex(ratio: np.ndarray) -> np.ndarray:
    """Sex codes from X-to-autosome heterozygosity ratios, using the two limits."""
    inferred = np.full(ratio.shape, NOT_INFERRED, dtype=np.int8)
    with np.errstate(invalid="ignore"):
        inferred[ratio < MALE_MAX_X_HET_RATIO] = MALE
        inferred[ratio > FEMALE_MIN_X_HET_RATIO] = FEMALE
        between = (ratio >= MALE_MAX_X_HET_RATIO) & (ratio <= FEMALE_MIN_X_HET_RATIO)
    inferred[between] = AMBIGUOUS
    return inferred


def enough_calls(x_calls: np.ndarray, autosome_calls: np.ndarray) -> np.ndarray:
    """Whether each individual has enough X and autosomal calls to infer a sex."""
    return (x_calls >= MIN_X_CALLS) & (autosome_calls >= MIN_AUTOSOME_CALLS)


def checked_z_scores(
    het_rate: np.ndarray, sex: np.ndarray, policy: SexCheckPolicy
) -> np.ndarray:
    """The z-scores under `policy`, each sex on its own; NaN where undefined.

    `fail` lets the error stop the run. `warn` and `off` set NaN for a sex whose
    z-scores cannot be computed and still score the other sex. `warn` also warns,
    and the message names that sex; `off` is silent.
    """
    if policy is SexCheckPolicy.FAIL:
        return sex_z_scores(het_rate, sex)
    z = np.full(het_rate.shape, np.nan)
    for code in (MALE, FEMALE):
        only = sex == code
        try:
            z[only] = sex_z_scores(het_rate, np.where(only, code, 0))[only]
        except InputError as error:
            if policy is SexCheckPolicy.WARN:
                warnings.warn(
                    f"The X heterozygosity z-score check cannot be computed: {error}",
                    SexCheckWarning,
                    stacklevel=3,
                )
    return z


def sex_check(
    inputs: QcInputs, policy: SexCheckPolicy = SexCheckPolicy.FAIL
) -> SexCheck:
    """The sex-check statistics of each individual.

    These are r997's X heterozygosity, sex-specific z-score and Y call rate, and
    the absolute check's X-to-autosome heterozygosity ratio and inferred sex.
    `policy` decides what happens when the z-scores cannot be computed (see
    `checked_z_scores`); the default stops, as r997 does.
    """
    genotypes, classes = inputs.genotypes, inputs.classes
    sex = pedigree_sexes(inputs.pedigree)
    genotyped = genotyped_mask(inputs.samples)
    x_called, x_hets = masked_counts(genotypes.calls, classes.x_suffix)
    autosomal = (classes.slot >= 0) & (classes.slot < X_SLOT)
    auto_called, auto_hets = masked_counts(genotypes.calls, autosomal)
    het_rate = per_row(rate(x_hets, x_called), genotyped, np.nan)
    auto_rate = per_row(rate(auto_hets, auto_called), genotyped, np.nan)
    x_calls = per_row(x_called, genotyped, 0)
    auto_calls = per_row(auto_called, genotyped, 0)
    ratio = het_ratio(het_rate, auto_rate)
    inferred = np.where(
        enough_calls(x_calls, auto_calls), infer_sex(ratio), NOT_INFERRED
    ).astype(np.int8)
    y_snps = int(classes.y.sum())
    y_called = (genotypes.calls[classes.y] != MISSING).sum(axis=0)
    y_rate = y_called / y_snps if y_snps else np.full(y_called.shape, np.nan)
    return SexCheck(
        sex=sex,
        genotyped=genotyped,
        x_het_rate=het_rate,
        z=checked_z_scores(het_rate, sex, policy),
        y_call_rate=per_row(y_rate, genotyped, np.nan),
        y_snps=y_snps,
        autosome_het_rate=auto_rate,
        x_het_ratio=ratio,
        inferred_sex=inferred,
        x_snps=int(classes.x_suffix.sum()),
        x_calls=x_calls,
        autosome_calls=auto_calls,
    )


def sex_check_failures(check: SexCheck) -> np.ndarray:
    """Pedigree rows whose sex-specific z-score is beyond r997's limit of 5."""
    with np.errstate(invalid="ignore"):
        return np.flatnonzero(np.abs(check.z) > SEX_Z_LIMIT)


def inference_phrase(inferred: int) -> str:
    """What the ratio says about an individual's sex, for messages."""
    if inferred in (MALE, FEMALE):
        return f"X heterozygosity suggests {INFERRED_LABELS[inferred]}"
    if inferred == AMBIGUOUS:
        return "X heterozygosity is ambiguous between male and female"
    return "sex cannot be inferred"


def ratio_flag(recorded: int, inferred: int, has_x: bool) -> str | None:
    """Why one genotyped individual fails the absolute sex check, or None.

    Unknown recorded sex is flagged whenever the run has X markers, since MINX
    needs a sex; the reason gives the inferred sex, if any. Otherwise an
    ambiguous ratio, or an inferred sex other than the recorded one, is flagged;
    a sex that is not inferred (NOT_INFERRED) is not.
    """
    if not has_x:
        return None
    if recorded not in (MALE, FEMALE):
        return f"recorded sex is unknown; {inference_phrase(inferred)}"
    if inferred == AMBIGUOUS:
        return inference_phrase(inferred)
    if inferred in (MALE, FEMALE) and inferred != recorded:
        return f"recorded as {SEX_LABELS[recorded]} but {inference_phrase(inferred)}"
    return None


def sex_ratio_flags(check: SexCheck) -> dict[int, str]:
    """Pedigree rows flagged by the absolute sex check, with the reason for each."""
    flags = {}
    for row in np.flatnonzero(check.genotyped):
        reason = ratio_flag(
            int(check.sex[row]), int(check.inferred_sex[row]), check.x_snps > 0
        )
        if reason is not None:
            flags[int(row)] = reason
    return flags


def ungenotyped_unknown_sex(check: SexCheck) -> np.ndarray:
    """Pedigree rows without genotypes and of unknown sex, when there are X markers.

    MINX needs a sex for every individual in the pedigree, genotyped or not.
    """
    if check.x_snps == 0:
        return np.zeros(0, dtype=np.int64)
    return np.flatnonzero(~check.genotyped & ~np.isin(check.sex, (MALE, FEMALE)))


def finite_or_none(value: float) -> float | None:
    """A float for JSON, with NaN as None."""
    return None if np.isnan(value) else float(value)


def sex_calls(check: SexCheck, frame: pl.DataFrame) -> list[SexCall]:
    """The absolute sex check of each genotyped individual, in pedigree order."""
    flags = sex_ratio_flags(check)
    calls = []
    for row in np.flatnonzero(check.genotyped):
        fid, iid = frame.row(int(row))[:2]
        calls.append(
            SexCall(
                fid=fid,
                iid=iid,
                recorded=SEX_LABELS[int(check.sex[row])],
                x_calls=int(check.x_calls[row]),
                autosome_calls=int(check.autosome_calls[row]),
                x_het_rate=finite_or_none(check.x_het_rate[row]),
                autosome_het_rate=finite_or_none(check.autosome_het_rate[row]),
                x_het_ratio=finite_or_none(check.x_het_ratio[row]),
                inferred=INFERRED_LABELS[int(check.inferred_sex[row])],
                flag=flags.get(int(row)),
            )
        )
    return calls


def enforce_sex_check(
    check: SexCheck, pedigree: Pedigree, policy: SexCheckPolicy = SexCheckPolicy.WARN
) -> None:
    """Warn about, or stop on, individuals failing r997's z-score sex check.

    r997 always stops; `warn` (the default) reports each one and carries on.
    """
    if policy is SexCheckPolicy.OFF:
        return
    for row in sex_check_failures(check):
        fid, iid = pedigree.frame.row(int(row))[:2]
        message = (
            f"Individual {fid} {iid} seems unlikely to have the recorded sex "
            f"(X heterozygosity z-score {check.z[row]:.2f}). Please check your data."
        )
        if policy is SexCheckPolicy.FAIL:
            raise InputError(message)
        warnings.warn(message, SexCheckWarning, stacklevel=2)


def unknown_sex_rows(check: SexCheck) -> np.ndarray:
    """Genotyped pedigree rows of unknown sex, when the run has X markers.

    MINX reads their sex as female, and so does the Mendel check.
    """
    if check.x_snps == 0:
        return np.zeros(0, dtype=np.int64)
    return np.flatnonzero(check.genotyped & ~np.isin(check.sex, (MALE, FEMALE)))


def mask_unknown_sex_x(
    genotypes: Genotypes,
    classes: ChromosomeClasses,
    check: SexCheck,
    samples: SampleMap,
) -> Genotypes:
    """`genotypes` with the X calls of genotyped individuals of unknown sex missing.

    A male of unknown sex would otherwise be checked as a female on X, and his
    hemizygous calls would conflict with his father's.
    """
    columns = np.flatnonzero(np.isin(samples.genotyped(), unknown_sex_rows(check)))
    if columns.size == 0:
        return genotypes
    calls = genotypes.calls.copy()
    calls[np.ix_(np.flatnonzero(classes.x_suffix), columns)] = MISSING
    return dataclasses.replace(genotypes, calls=calls)


def check_masked_calls(
    genotypes: Genotypes, masked: list[MaskedX], check: SexCheck, samples: SampleMap
) -> None:
    """Stop if masking X left no call at all; warn of masked individuals left bare.

    `genotypes` are the calls after `mask_unknown_sex_x`. Both cases come from
    individuals of unknown sex whose only calls were on X.
    """
    if not (genotypes.calls != MISSING).any():
        names = ", ".join(f"{m.fid} {m.iid}" for m in masked)
        raise InputError(
            "Every genotype call is on chromosome X and belongs to an individual "
            f"of unknown sex, whose X calls are set missing: {names}. Set their "
            "sex in the PED file or use --sex-check off."
        )
    columns = np.flatnonzero(np.isin(samples.genotyped(), unknown_sex_rows(check)))
    bare = (genotypes.calls[:, columns] == MISSING).all(axis=0)
    if bare.any():
        names = ", ".join(
            f"{m.fid} {m.iid}" for m, left in zip(masked, bare, strict=True) if left
        )
        warnings.warn(
            f"No calls are left for {names} after setting their X calls missing "
            "because their sex is unknown. Set their sex in the PED file or use "
            "--sex-check off.",
            SexCheckWarning,
            stacklevel=2,
        )


def masked_individuals(check: SexCheck, pedigree: Pedigree) -> list[MaskedX]:
    """The individuals whose X calls `mask_unknown_sex_x` sets missing."""
    return [
        MaskedX(*pedigree.frame.row(int(row))[:2]) for row in unknown_sex_rows(check)
    ]


def ratio_clause(ratio: float) -> str:
    """The ratio in parentheses for a message, or nothing when it is NaN."""
    if np.isnan(ratio):
        return ""
    return f" (X heterozygosity {ratio:.3f} times autosomal)"


def absolute_sex_check_messages(check: SexCheck, pedigree: Pedigree) -> list[str]:
    """One message per genotyped individual flagged by the absolute sex check."""
    messages = []
    for row, reason in sex_ratio_flags(check).items():
        fid, iid = pedigree.frame.row(row)[:2]
        messages.append(
            f"Individual {fid} {iid} fails the sex check: {reason}"
            f"{ratio_clause(check.x_het_ratio[row])}. Please check your data."
        )
    return messages


def enforce_absolute_sex_check(
    check: SexCheck, pedigree: Pedigree, policy: SexCheckPolicy = SexCheckPolicy.WARN
) -> None:
    """Apply `policy` to the absolute sex check's flags; `linkdatagen run` only.

    Flagged genotyped individuals stop the run under `fail` and are reported
    under `warn`, where `mask_unknown_sex_x` then sets the X calls of those of
    unknown sex missing. Individuals without genotypes and of unknown sex are only
    warned about, under either policy. `off` skips both.
    """
    if policy is SexCheckPolicy.OFF:
        return
    for message in absolute_sex_check_messages(check, pedigree):
        if policy is SexCheckPolicy.FAIL:
            raise InputError(message)
        warnings.warn(message, SexCheckWarning, stacklevel=2)
    for row in ungenotyped_unknown_sex(check):
        fid, iid = pedigree.frame.row(int(row))[:2]
        warnings.warn(
            f"Individual {fid} {iid} has unknown sex and no genotypes; MINX needs "
            "a sex for every individual on X. Please set it in the pedigree.",
            SexCheckWarning,
            stacklevel=2,
        )


def parent_columns(pedigree: Pedigree, samples: SampleMap) -> tuple[np.ndarray, ...]:
    """Genotype column of each genotyped individual's father and mother, or -1."""
    rows = samples.genotyped()
    column_of_row = np.full(len(samples.columns) + 1, -1, dtype=np.int64)
    column_of_row[rows] = np.arange(len(rows))
    # Index -1 (a founder's parent) reads the trailing -1.
    father = column_of_row[pedigree.father_idx[rows]]
    mother = column_of_row[pedigree.mother_idx[rows]]
    return father, mother


def male_x_heterozygotes(
    calls: np.ndarray, x_suffix: np.ndarray, male: np.ndarray
) -> np.ndarray:
    """Heterozygous calls of males on chromosomes ending in X."""
    return (calls == 1) & x_suffix[:, None] & male[None, :]


def trio_errors(
    calls: np.ndarray,
    x: np.ndarray,
    male: np.ndarray,
    father: np.ndarray,
    mother: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Calls of each child inconsistent with its genotyped parents.

    The rules of r997 L3339-3394, on codes shifted so 0 is missing: a parent and
    child homozygous for opposite alleles, or both parents homozygous for the same
    allele and the child heterozygous. A son on X is checked against his mother
    only, for opposite homozygotes. Returns the error mask and, per sample, whether
    any check was possible.
    """
    shifted = (calls + 1).astype(np.int8)
    absent = np.zeros(calls.shape[0], dtype=np.int8)
    errors = np.zeros(calls.shape, dtype=bool)
    checked = (father >= 0) | (mother >= 0)
    for child in np.flatnonzero(checked):
        c = shifted[:, child]
        f = shifted[:, father[child]] if father[child] >= 0 else absent
        m = shifted[:, mother[child]] if mother[child] >= 0 else absent
        father_opposite = (f * c > 0) & (np.abs(f - c) == 2)
        mother_opposite = (m * c > 0) & (np.abs(m - c) == 2)
        het_from_same_homozygotes = (f * m * c > 0) & (f == m) & (f != 2) & (c == 2)
        both = father_opposite | mother_opposite | het_from_same_homozygotes
        errors[:, child] = np.where(x & male[child], mother_opposite, both)
    return errors, checked


def wipe_male_x_heterozygotes(
    calls: np.ndarray, classes: ChromosomeClasses, male: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Male heterozygous X calls, and the calls with them set to missing."""
    hets = male_x_heterozygotes(calls, classes.x_suffix, male)
    return hets, set_missing(calls, hets)


def set_missing(calls: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """A copy of `calls` with the masked calls missing."""
    out = calls.copy()
    out[mask] = MISSING
    return out


def sample_error_counts(
    trio: np.ndarray, calls: np.ndarray, classes: ChromosomeClasses, sex: np.ndarray
) -> np.ndarray:
    """r997's per-individual error count: trio errors plus X heterozygotes.

    The X heterozygotes of every individual not recorded as female are added, so
    individuals of unknown sex count theirs although their calls are kept.
    """
    x_hets = (calls[classes.x_suffix] == 1).sum(axis=0)
    return trio.sum(axis=0) + np.where(sex != FEMALE, x_hets, 0)


def call_counts(
    calls: np.ndarray, classes: ChromosomeClasses
) -> tuple[np.ndarray, np.ndarray]:
    """Called genotypes per sample on chromosomes 1 to 22 and X, and on X alone."""
    called = calls != MISSING
    counted = (classes.slot != NO_SLOT)[:, None]
    return called.sum(axis=0, where=counted), called[classes.x].sum(axis=0)


def sample_families(
    pedigree: Pedigree, samples: SampleMap
) -> tuple[tuple[str, ...], np.ndarray]:
    """Families with a genotyped member, in pedigree order, and each sample's family."""
    fids = pedigree.frame["fid"].gather(samples.genotyped()).to_list()
    families = tuple(dict.fromkeys(fids))
    index = {family: i for i, family in enumerate(families)}
    return families, np.array([index[f] for f in fids], dtype=np.int64)


def reduce_families(
    values: np.ndarray,
    member_of: np.ndarray,
    count: int,
    reduce: Callable[..., Any],
) -> np.ndarray:
    """Markers by families: `reduce` (`np.any` or `np.all`) over each family's samples."""
    out = np.zeros((values.shape[0], count), dtype=bool)
    for f in range(count):
        out[:, f] = reduce(values[:, member_of == f], axis=1)
    return out


def flag_families(errors: np.ndarray, member_of: np.ndarray, count: int) -> np.ndarray:
    """Markers by families: whether any member of the family has an error there."""
    return reduce_families(errors, member_of, count, np.any)


def mendel_errors(inputs: QcInputs) -> MendelCheck:
    """Find Mendelian errors and set heterozygous male X calls to missing."""
    genotypes, classes = inputs.genotypes, inputs.classes
    pedigree, samples = inputs.pedigree, inputs.samples
    sex = pedigree_sexes(pedigree)
    genotyped = genotyped_mask(samples)
    male = sex[genotyped] == MALE
    calls = genotypes.calls
    male_hets, wiped = wipe_male_x_heterozygotes(calls, classes, male)
    father, mother = parent_columns(pedigree, samples)
    trio, checked = trio_errors(wiped, classes.x, male, father, mother)
    errors = male_hets | trio
    called, called_x = call_counts(calls, classes)
    families, member_of = sample_families(pedigree, samples)
    sample_errors = sample_error_counts(trio, calls, classes, sex[genotyped])
    return MendelCheck(
        errors=errors,
        genotypes=dataclasses.replace(genotypes, calls=wiped),
        sex=sex,
        genotyped=genotyped,
        checked=per_row(checked, genotyped, False),
        sample_errors=per_row(sample_errors, genotyped, 0),
        called=per_row(called, genotyped, 0),
        called_x=per_row(called_x, genotyped, 0),
        classes=classes,
        families=families,
        member_of=member_of,
        family_flags=flag_families(errors, member_of, len(families)),
    )


def mendel_action_calls(check: MendelCheck, action: MendelAction) -> Genotypes:
    """Every marker's calls after r997's `-MendelErrors` action, before any removal.

    Every action starts from the calls with heterozygous male X calls wiped.
    `removeGPF` also sets to missing every genotyped member of a family with an
    error at that SNP.
    """
    genotypes = check.genotypes
    if action != MendelAction.REMOVE_GPF:
        return genotypes
    wipe = check.family_flags[:, check.member_of]
    return dataclasses.replace(genotypes, calls=set_missing(genotypes.calls, wipe))


def mendel_keep(check: MendelCheck, action: MendelAction) -> np.ndarray:
    """Markers that r997's `-MendelErrors` action keeps: `removeSNPs` drops errors."""
    if action == MendelAction.REMOVE_SNPS:
        return check.snp_errors == 0
    return np.ones(check.errors.shape[0], dtype=bool)


def apply_mendel_action(
    markers: Markers, check: MendelCheck, action: MendelAction
) -> tuple[Markers, Genotypes]:
    """Markers and genotypes after r997's `-MendelErrors` action."""
    calls = mendel_action_calls(check, action)
    return subset_rows(markers, calls, mendel_keep(check, action))


def wfhbs_flags(calls: np.ndarray, member_of: np.ndarray, count: int) -> np.ndarray:
    """Markers by families: whether the family is homozygous by state there.

    As r997 `removeWFHBS` (L2718-2853), a family is homozygous by state at a marker
    when its genotyped members' calls are all missing or AA, or all missing or BB.
    A family whose calls are all missing counts. Only families with a genotyped
    member are tested (`MendelCheck.families`); r997 also counts families without
    one as homozygous by state everywhere (divergence 36).
    """
    missing = calls == MISSING
    no_b = reduce_families(missing | (calls == 0), member_of, count, np.all)
    no_a = reduce_families(missing | (calls == 2), member_of, count, np.all)
    return no_b | no_a


def wfhbs_markers(flags: np.ndarray, mode: WfhbsMode) -> np.ndarray:
    """Markers to remove under `mode`, from the markers-by-families flags.

    With no families tested, nothing is removed, as in r997.
    """
    if mode == WfhbsMode.OFF or flags.shape[1] == 0:
        return np.zeros(flags.shape[0], dtype=bool)
    if mode == WfhbsMode.UNION:
        return flags.any(axis=1)
    return flags.all(axis=1)


def wfhbs_mask(genotypes: Genotypes, check: MendelCheck, mode: WfhbsMode) -> np.ndarray:
    """Within-family homozygous-by-state markers to remove under `mode`.

    r997 runs this after the Mendel action, on the calls that action left, so
    `genotypes` must be the action's calls. The test is per marker, so the calls
    may still hold markers that `removeSNPs` drops.
    """
    if mode == WfhbsMode.OFF:
        return np.zeros(genotypes.calls.shape[0], dtype=bool)
    flags = wfhbs_flags(genotypes.calls, check.member_of, len(check.families))
    return wfhbs_markers(flags, mode)


def remove_wfhbs(
    markers: Markers, genotypes: Genotypes, check: MendelCheck, mode: WfhbsMode
) -> tuple[Markers, Genotypes]:
    """Markers and genotypes without the within-family homozygous-by-state markers."""
    return subset_rows(markers, genotypes, ~wfhbs_mask(genotypes, check, mode))
