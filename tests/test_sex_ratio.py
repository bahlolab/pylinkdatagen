"""The absolute sex check on a simulated family: X over autosomal heterozygosity."""

import contextlib
import warnings

import numpy as np
import polars as pl
import pytest
from builders import markers_from

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.pedigree import build_pedigree
from pylinkdatagen.model import MISSING, AnnotationFormat, Genotypes, SampleMap
from pylinkdatagen.options import SexCheckPolicy
from pylinkdatagen.qc import (
    AMBIGUOUS,
    FEMALE,
    FEMALE_MIN_X_HET_RATIO,
    MALE,
    MALE_MAX_X_HET_RATIO,
    NOT_INFERRED,
    SexCheck,
    SexCheckWarning,
    enforce_sex_check,
    infer_sex,
    qc_inputs,
    sex_calls,
    sex_check,
    sex_ratio_flags,
)
from pylinkdatagen.qc_tables import write_x_het_ratios

AUTOSOMAL = 2_000
X_SITES = 500
SEED = 69
# Father, mother, son and daughter (IID, PID, MID), and their true sexes.
MEMBERS = (
    ("dad", "0", "0"),
    ("mum", "0", "0"),
    ("son", "dad", "mum"),
    ("girl", "dad", "mum"),
)
TRUE_SEX = (MALE, FEMALE, MALE, FEMALE)


def simulate_family(rng: np.random.Generator, freq: float) -> np.ndarray:
    """Calls (markers by members) of a nuclear family, autosomes first, then X.

    Founders' alleles are drawn with B allele frequency `freq`; children inherit
    one allele from each parent. Males carry one X, called as a homozygote.
    """
    n = AUTOSOMAL + X_SITES
    dad = rng.random((n, 2)) < freq
    mum = rng.random((n, 2)) < freq
    pick = rng.integers(0, 2, (n, 4))
    rows = np.arange(n)
    son = np.stack([dad[rows, pick[:, 0]], mum[rows, pick[:, 1]]], axis=1)
    girl = np.stack([dad[rows, pick[:, 2]], mum[rows, pick[:, 3]]], axis=1)
    calls = np.stack([a.sum(axis=1) for a in (dad, mum, son, girl)], axis=1)
    x = slice(AUTOSOMAL, n)
    calls[x, 0] = 2 * dad[x, 0]
    calls[x, 2] = 2 * mum[x, 1]
    calls[x, 3] = dad[x, 0].astype(int) + mum[x, 1]
    return calls.astype(np.int8)


def variant_only(calls: np.ndarray) -> np.ndarray:
    """The calls a variant-only VCF gives: homozygous reference is not called."""
    return np.where(calls == 0, MISSING, calls).astype(np.int8)


def family_check(calls: np.ndarray, sexes: tuple[int, ...] = TRUE_SEX) -> tuple:
    """The sex check of the family with the recorded `sexes`, and its pedigree."""
    rows = [
        ("F", iid, pid, mid, str(sex), "1")
        for (iid, pid, mid), sex in zip(MEMBERS, sexes, strict=True)
    ]
    frame = pl.DataFrame(
        rows, schema=["fid", "iid", "pid", "mid", "sex", "affection"], orient="row"
    )
    pedigree = build_pedigree(frame)
    chroms = ["1"] * AUTOSOMAL + ["X"] * X_SITES
    markers = markers_from(
        {
            "id": [f"snp{i}" for i in range(len(chroms))],
            "chrom": chroms,
            "pos": list(range(1, len(chroms) + 1)),
        },
        AnnotationFormat.UNIVERSAL,
        "A",
    )
    genotypes = Genotypes(
        marker_ids=markers.frame["id"],
        sample_ids=tuple(("F", iid) for iid, _, _ in MEMBERS),
        calls=calls,
    )
    samples = SampleMap(columns=tuple(range(1, len(MEMBERS) + 1)))
    return sex_check(qc_inputs(markers, genotypes, pedigree, samples)), pedigree


ROUTES = {
    "all_sites": lambda rng: simulate_family(rng, 0.1),
    "variant_only": lambda rng: variant_only(simulate_family(rng, 0.3)),
}


@pytest.mark.parametrize("route", sorted(ROUTES))
def test_correctly_recorded_family_passes(route: str) -> None:
    # Arrange
    calls = ROUTES[route](np.random.default_rng(SEED))

    # Act
    check, pedigree = family_check(calls)

    # Assert
    assert check.inferred_sex.tolist() == list(TRUE_SEX)
    assert sex_ratio_flags(check) == {}
    assert (check.x_het_ratio[[0, 2]] < MALE_MAX_X_HET_RATIO).all()
    assert (check.x_het_ratio[[1, 3]] > FEMALE_MIN_X_HET_RATIO).all()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        enforce_sex_check(check, pedigree, SexCheckPolicy.FAIL)


@pytest.mark.parametrize("route", sorted(ROUTES))
@pytest.mark.parametrize(
    ("row", "recorded", "reason"),
    [
        (3, MALE, "recorded as male but X heterozygosity suggests female"),
        (2, FEMALE, "recorded as female but X heterozygosity suggests male"),
        (3, 0, "recorded sex is unknown"),
    ],
)
def test_mislabelled_or_unknown_sex_stops_the_run(
    route: str, row: int, recorded: int, reason: str
) -> None:
    # Arrange
    calls = ROUTES[route](np.random.default_rng(SEED))
    sexes = list(TRUE_SEX)
    sexes[row] = recorded

    # Act
    check, pedigree = family_check(calls, tuple(sexes))

    # Assert
    assert list(sex_ratio_flags(check)) == [row]
    assert reason in sex_ratio_flags(check)[row]
    with pytest.raises(InputError, match=f"Individual F {MEMBERS[row][0]} "):
        enforce_sex_check(check, pedigree, SexCheckPolicy.FAIL)


def test_the_within_run_z_score_misses_the_mislabelled_female() -> None:
    # Arrange
    calls = ROUTES["all_sites"](np.random.default_rng(SEED))

    # Act
    check, _ = family_check(calls, (MALE, FEMALE, MALE, MALE))

    # Assert
    assert np.nanmax(np.abs(check.z)) < 5
    assert list(sex_ratio_flags(check)) == [3]


@pytest.mark.parametrize(
    ("policy", "outcome"),
    [
        (SexCheckPolicy.FAIL, pytest.raises(InputError, match="Individual F girl")),
        (SexCheckPolicy.WARN, pytest.warns(SexCheckWarning, match="Individual F girl")),
        (SexCheckPolicy.OFF, contextlib.nullcontext()),
    ],
)
def test_sex_check_policy_applies_to_ratio_flags(
    policy: SexCheckPolicy, outcome: contextlib.AbstractContextManager
) -> None:
    # Arrange
    calls = ROUTES["all_sites"](np.random.default_rng(SEED))
    check, pedigree = family_check(calls, (MALE, FEMALE, MALE, MALE))

    # Act / Assert
    with warnings.catch_warnings():
        warnings.simplefilter("error" if policy is SexCheckPolicy.OFF else "default")
        with outcome:
            enforce_sex_check(check, pedigree, policy)


def test_infer_sex_thresholds() -> None:
    # Arrange
    ratio = np.array([0.0, 0.19, 0.3, 0.41, 1.2, np.nan])

    # Act
    inferred = infer_sex(ratio)

    # Assert
    assert inferred.tolist() == [MALE, MALE, AMBIGUOUS, FEMALE, FEMALE, NOT_INFERRED]


def test_ambiguous_ratio_is_flagged() -> None:
    # Arrange
    check = small_check(x_het_ratio=0.3, sex=FEMALE)

    # Act
    flags = sex_ratio_flags(check)

    # Assert
    assert "ambiguous" in flags[0]


def test_no_x_markers_means_no_flags() -> None:
    # Arrange
    check = small_check(x_het_ratio=np.nan, sex=0, x_snps=0)

    # Act
    flags = sex_ratio_flags(check)

    # Assert
    assert flags == {}


def small_check(x_het_ratio: float, sex: int, x_snps: int = 10) -> SexCheck:
    """A one-individual sex check with the given ratio."""
    ratio = np.array([x_het_ratio])
    return SexCheck(
        sex=np.array([sex]),
        genotyped=np.array([True]),
        x_het_rate=ratio * 0.5,
        z=np.array([np.nan]),
        y_call_rate=np.array([np.nan]),
        y_snps=0,
        autosome_het_rate=np.array([0.5]),
        x_het_ratio=ratio,
        inferred_sex=infer_sex(ratio),
        x_snps=x_snps,
    )


def test_ratio_table_and_summary(tmp_path) -> None:
    # Arrange
    calls = ROUTES["all_sites"](np.random.default_rng(SEED))
    check, pedigree = family_check(calls, (MALE, FEMALE, MALE, 0))

    # Act
    write_x_het_ratios(tmp_path / "ratio.txt", pedigree.frame, check)
    summary = sex_calls(check, pedigree.frame)

    # Assert
    lines = (tmp_path / "ratio.txt").read_text().splitlines()
    assert (
        lines[0] == "FID\tIID\tSex\tProHetX\tProHetAuto\tHetRatioX\tInferredSex\tFlag"
    )
    assert lines[1].startswith("F\tdad\tmale\t0.0000\t")
    assert lines[1].endswith("\tmale\tok")
    assert lines[4].startswith("F\tgirl\tunknown\t")
    assert lines[4].endswith("\tfemale\trecorded sex is unknown")
    assert [c.iid for c in summary] == ["dad", "mum", "son", "girl"]
    assert summary[3].inferred == "female"
    assert summary[3].flag == "recorded sex is unknown"
    assert summary[0].flag is None
