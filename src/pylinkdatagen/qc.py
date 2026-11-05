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
import itertools
import math
import operator
import warnings
from dataclasses import dataclass
from enum import StrEnum

import numpy as np
import polars as pl

from pylinkdatagen.errors import InputError
from pylinkdatagen.model import MISSING, Genotypes, Markers, Pedigree, SampleMap

AUTOSOMES = tuple(str(n) for n in range(1, 23))
SEX_Z_LIMIT = 5.0
"""r997 stops when a sex-specific z-score is above this in absolute value."""

MALE = 1
FEMALE = 2


class SexCheckPolicy(StrEnum):
    """What to do when an individual fails the sex check."""

    FAIL = "fail"
    WARN = "warn"
    OFF = "off"


class SexCheckWarning(UserWarning):
    """An individual's X heterozygosity is unlikely for the recorded sex."""


class MendelAction(StrEnum):
    """What to do with SNPs that show a Mendelian error (r997 `-MendelErrors`)."""

    KEEP = "keep"
    REMOVE_SNPS = "removeSNPs"
    REMOVE_GPF = "removeGPF"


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

    @property
    def snp_errors(self) -> np.ndarray:
        """Number of errors at each marker, over all samples."""
        return self.errors.sum(axis=1)


def chromosome_classes(markers: Markers) -> ChromosomeClasses:
    """Classify each marker's chromosome name as r997's checks do."""
    chrom = markers.frame["chrom"]
    numbered = chrom.str.contains(r"\d").fill_null(False).to_numpy()
    x_suffix = chrom.str.ends_with("X").fill_null(False).to_numpy()
    x = (chrom == "X").fill_null(False).to_numpy()
    y = (chrom == "Y").fill_null(False).to_numpy()
    autosome = (
        chrom.replace_strict(
            {name: i for i, name in enumerate(AUTOSOMES)},
            default=-1,
            return_dtype=pl.Int8,
        )
        .fill_null(-1)
        .to_numpy()
    )
    slot = np.where(x, 22, autosome)
    group = np.where(x_suffix & ~numbered, 22, autosome)
    return ChromosomeClasses(numbered, x_suffix, x, y, slot, group)


def pedigree_sexes(pedigree: Pedigree) -> np.ndarray:
    """The sex column as integers: 0 unknown, 1 male, 2 female."""
    return pedigree.frame["sex"].cast(pl.Int8).to_numpy()


def genotyped_mask(samples: SampleMap) -> np.ndarray:
    """True for pedigree rows with genotypes."""
    return np.array(samples.columns) != 0


def sequential_mean(values: np.ndarray) -> float:
    """Mean summed left to right, as r997 accumulates it."""
    total = list(itertools.accumulate(values.tolist(), operator.add, initial=0.0))[-1]
    return total / len(values)


def sex_z_scores(het_rate: np.ndarray, sex: np.ndarray) -> np.ndarray:
    """Standardise X heterozygosity within each sex; NaN for unknown sex or no X.

    The variance is that of a proportion, mean * (1 - mean) / n. A zero mean gives
    z = 0, as in r997; a mean of 1 is an error, where r997 dies dividing by zero.
    """
    z = np.full(het_rate.shape, np.nan)
    for code, label in ((MALE, "male"), (FEMALE, "female")):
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
                f"Every genotyped {label} is heterozygous at every X SNP; "
                "the sex check cannot be computed. Please check your data."
            )
        z[group] = (het_rate[group] - mean) / math.sqrt(mean * (1 - mean) / n)
    return z


def per_row(values: np.ndarray, genotyped: np.ndarray, fill: float) -> np.ndarray:
    """Spread per-sample values (genotyped order) over pedigree rows."""
    out = np.full(genotyped.shape, fill, dtype=np.result_type(values, type(fill)))
    out[genotyped] = values
    return out


def sex_check(
    markers: Markers, genotypes: Genotypes, pedigree: Pedigree, samples: SampleMap
) -> SexCheck:
    """X heterozygosity, sex-specific z-scores and Y call rate for each individual."""
    classes = chromosome_classes(markers)
    sex = pedigree_sexes(pedigree)
    genotyped = genotyped_mask(samples)
    x_calls = genotypes.calls[classes.x_suffix]
    x_called = (x_calls != MISSING).sum(axis=0)
    x_hets = (x_calls == 1).sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        rate = np.where(x_called > 0, x_hets / x_called, np.nan)
    het_rate = per_row(rate, genotyped, np.nan)
    y_snps = int(classes.y.sum())
    y_called = (genotypes.calls[classes.y] != MISSING).sum(axis=0)
    y_rate = y_called / y_snps if y_snps else np.full(y_called.shape, np.nan)
    return SexCheck(
        sex=sex,
        genotyped=genotyped,
        x_het_rate=het_rate,
        z=sex_z_scores(het_rate, sex),
        y_call_rate=per_row(y_rate, genotyped, np.nan),
        y_snps=y_snps,
    )


def sex_check_failures(check: SexCheck) -> np.ndarray:
    """Pedigree rows whose sex-specific z-score is beyond r997's limit of 5."""
    with np.errstate(invalid="ignore"):
        return np.flatnonzero(np.abs(check.z) > SEX_Z_LIMIT)


def enforce_sex_check(
    check: SexCheck, pedigree: Pedigree, policy: SexCheckPolicy = SexCheckPolicy.WARN
) -> None:
    """Warn about, or stop on, individuals failing the sex check.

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


def mendel_errors(
    markers: Markers, genotypes: Genotypes, pedigree: Pedigree, samples: SampleMap
) -> MendelCheck:
    """Find Mendelian errors and set heterozygous male X calls to missing.

    r997 adds the X heterozygote count of every individual not recorded as female
    to that individual's error count, so individuals of unknown sex count theirs
    too, although their calls are kept.
    """
    classes = chromosome_classes(markers)
    sex = pedigree_sexes(pedigree)
    genotyped = genotyped_mask(samples)
    sample_sex = sex[genotyped]
    calls = genotypes.calls
    called = calls != MISSING
    counted = np.isin(classes.slot, np.arange(23))
    male_hets = male_x_heterozygotes(calls, classes.x_suffix, sample_sex == MALE)
    wiped = np.where(male_hets, MISSING, calls).astype(calls.dtype)
    father, mother = parent_columns(pedigree, samples)
    trio, checked = trio_errors(wiped, classes.x, sample_sex == MALE, father, mother)
    x_hets = ((calls == 1) & classes.x_suffix[:, None]).sum(axis=0)
    sample_errors = trio.sum(axis=0) + np.where(sample_sex != FEMALE, x_hets, 0)
    return MendelCheck(
        errors=male_hets | trio,
        genotypes=dataclasses.replace(genotypes, calls=wiped),
        sex=sex,
        genotyped=genotyped,
        checked=per_row(checked, genotyped, False),
        sample_errors=per_row(sample_errors, genotyped, 0),
        called=per_row(called[counted].sum(axis=0), genotyped, 0),
        called_x=per_row(called[classes.x].sum(axis=0), genotyped, 0),
    )


def sample_families(
    pedigree: Pedigree, samples: SampleMap
) -> tuple[list[str], np.ndarray]:
    """Families with a genotyped member, in pedigree order, and each sample's family."""
    fids = [pedigree.frame["fid"][i] for i in samples.genotyped()]
    families = list(dict.fromkeys(fids))
    index = {family: i for i, family in enumerate(families)}
    return families, np.array([index[f] for f in fids], dtype=np.int64)


def family_errors(
    check: MendelCheck, pedigree: Pedigree, samples: SampleMap
) -> tuple[list[str], np.ndarray]:
    """Families and a markers by families mask of errors in any member."""
    families, member_of = sample_families(pedigree, samples)
    flagged = np.zeros((check.errors.shape[0], len(families)), dtype=bool)
    for f in range(len(families)):
        flagged[:, f] = check.errors[:, member_of == f].any(axis=1)
    return families, flagged


def apply_mendel_action(
    markers: Markers,
    check: MendelCheck,
    pedigree: Pedigree,
    samples: SampleMap,
    action: MendelAction,
) -> tuple[Markers, Genotypes]:
    """Markers and genotypes after r997's `-MendelErrors` action.

    Every action starts from the calls with heterozygous male X calls wiped.
    `removeSNPs` drops each SNP with an error; `removeGPF` sets to missing every
    genotyped member of a family with an error at that SNP.
    """
    genotypes = check.genotypes
    match action:
        case MendelAction.KEEP:
            return markers, genotypes
        case MendelAction.REMOVE_SNPS:
            keep = check.snp_errors == 0
            frame = markers.frame.filter(pl.Series(keep))
            kept = dataclasses.replace(
                genotypes,
                marker_ids=genotypes.marker_ids[keep],
                calls=genotypes.calls[keep],
            )
            return dataclasses.replace(markers, frame=frame), kept
        case MendelAction.REMOVE_GPF:
            _, member_of = sample_families(pedigree, samples)
            _, flagged = family_errors(check, pedigree, samples)
            wipe = flagged[:, member_of]
            calls = np.where(wipe, MISSING, genotypes.calls).astype(
                genotypes.calls.dtype
            )
            return markers, dataclasses.replace(genotypes, calls=calls)
