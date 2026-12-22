"""The absolute sex check on a simulated family: X over autosomal heterozygosity."""

import contextlib
import warnings
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from builders import markers_from

from pylinkdatagen import qc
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
    MIN_AUTOSOME_CALLS,
    MIN_X_CALLS,
    NOT_INFERRED,
    SexCheck,
    SexCheckWarning,
    absolute_sex_check_messages,
    enforce_absolute_sex_check,
    enforce_sex_check,
    infer_sex,
    qc_inputs,
    sex_calls,
    sex_check,
    sex_ratio_flags,
)
from pylinkdatagen.qc_tables import write_x_het_ratios

AUTOSOMAL = 6_000
X_SITES = 3_000
SEED = 69
# Father, mother, son and daughter (IID, PID, MID), and their true sexes.
MEMBERS = (
    ("dad", "0", "0"),
    ("mum", "0", "0"),
    ("son", "dad", "mum"),
    ("girl", "dad", "mum"),
)
TRUE_SEX = (MALE, FEMALE, MALE, FEMALE)
EVERYONE = (1, 2, 3, 4)
TABLE_HEADER = (
    "FID\tIID\tSex\tXCalls\tAutoCalls\tProHetX\tProHetAuto\tHetRatioX"
    "\tInferredSex\tFlag"
)


def simulate_family(
    rng: np.random.Generator, freq: float, x_sites: int = X_SITES
) -> np.ndarray:
    """Calls (markers by members) of a nuclear family, autosomes first, then X.

    Founders' alleles are drawn with B allele frequency `freq`; children inherit
    one allele from each parent. Males carry one X, called as a homozygote.
    """
    n = AUTOSOMAL + x_sites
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


def family_check(
    calls: np.ndarray,
    sexes: tuple[int, ...] = TRUE_SEX,
    columns: tuple[int, ...] = EVERYONE,
) -> tuple:
    """The sex check of the family with the recorded `sexes`, and its pedigree.

    `columns` maps pedigree rows to genotype columns (0 for not genotyped).
    """
    rows = [
        ("F", iid, pid, mid, str(sex), "1")
        for (iid, pid, mid), sex in zip(MEMBERS, sexes, strict=True)
    ]
    frame = pl.DataFrame(
        rows, schema=["fid", "iid", "pid", "mid", "sex", "affection"], orient="row"
    )
    pedigree = build_pedigree(frame)
    chroms = ["1"] * AUTOSOMAL + ["X"] * (calls.shape[0] - AUTOSOMAL)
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
        sample_ids=tuple(("F", m[0]) for m, c in zip(MEMBERS, columns) if c),
        calls=calls,
    )
    samples = SampleMap(columns=columns)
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
        enforce_absolute_sex_check(check, pedigree, SexCheckPolicy.FAIL)


@pytest.mark.parametrize("route", sorted(ROUTES))
@pytest.mark.parametrize(
    ("row", "recorded", "reason"),
    [
        (3, MALE, "recorded as male but X heterozygosity suggests female"),
        (2, FEMALE, "recorded as female but X heterozygosity suggests male"),
        (3, 0, "recorded sex is unknown; X heterozygosity suggests female"),
        (2, 0, "recorded sex is unknown; X heterozygosity suggests male"),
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
    assert sex_ratio_flags(check) == {row: reason}
    with pytest.raises(InputError, match=f"Individual F {MEMBERS[row][0]} .*{reason}"):
        enforce_absolute_sex_check(check, pedigree, SexCheckPolicy.FAIL)


def test_the_within_run_z_score_misses_the_mislabelled_female() -> None:
    # Arrange
    calls = ROUTES["all_sites"](np.random.default_rng(SEED))
    check, pedigree = family_check(calls, (MALE, FEMALE, MALE, MALE))

    # Act / Assert
    enforce_sex_check(check, pedigree, SexCheckPolicy.FAIL)
    assert list(sex_ratio_flags(check)) == [3]


def test_the_r997_check_ignores_the_ratio() -> None:
    # Arrange
    calls = ROUTES["all_sites"](np.random.default_rng(SEED))
    check, pedigree = family_check(calls, (MALE, FEMALE, MALE, 0))

    # Act / Assert
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        enforce_sex_check(check, pedigree, SexCheckPolicy.FAIL)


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
            enforce_absolute_sex_check(check, pedigree, policy)


def test_too_few_x_calls_are_not_inferred_or_flagged(tmp_path: Path) -> None:
    # Arrange: four X sites, all homozygous in the daughter
    calls = simulate_family(np.random.default_rng(SEED), 0.1, x_sites=4)
    calls[AUTOSOMAL:, 3] = 0

    # Act
    check, pedigree = family_check(calls)
    write_x_het_ratios(tmp_path / "ratio.txt", pedigree.frame, check)

    # Assert
    assert check.inferred_sex.tolist() == [NOT_INFERRED] * 4
    assert sex_ratio_flags(check) == {}
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        enforce_absolute_sex_check(check, pedigree, SexCheckPolicy.FAIL)
    girl = (tmp_path / "ratio.txt").read_text().splitlines()[4].split("\t")
    assert girl[3:5] == ["4", str(AUTOSOMAL)]
    assert girl[-2:] == ["na", f"not checked: fewer than {MIN_X_CALLS} X calls"]


def test_too_few_autosomal_calls_are_not_inferred() -> None:
    # Arrange: the daughter has fewer autosomal calls than the minimum
    calls = ROUTES["all_sites"](np.random.default_rng(SEED))
    calls[MIN_AUTOSOME_CALLS - 1 : AUTOSOMAL, 3] = MISSING

    # Act
    check, _ = family_check(calls, (MALE, FEMALE, MALE, MALE))

    # Assert
    assert check.inferred_sex[3] == NOT_INFERRED
    assert sex_ratio_flags(check) == {}


def test_unknown_sex_without_genotypes_warns_even_when_failing() -> None:
    # Arrange: the daughter is not genotyped and her sex is unknown
    calls = ROUTES["all_sites"](np.random.default_rng(SEED))[:, :3]
    check, pedigree = family_check(calls, (MALE, FEMALE, MALE, 0), (1, 2, 3, 0))

    # Act / Assert
    with pytest.warns(SexCheckWarning, match="F girl has unknown sex"):
        enforce_absolute_sex_check(check, pedigree, SexCheckPolicy.FAIL)


def test_unknown_sex_without_genotypes_is_silent_without_x() -> None:
    # Arrange
    calls = ROUTES["all_sites"](np.random.default_rng(SEED))[:AUTOSOMAL, :3]
    check, pedigree = family_check(calls, (MALE, FEMALE, MALE, 0), (1, 2, 3, 0))

    # Act / Assert
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        enforce_absolute_sex_check(check, pedigree, SexCheckPolicy.FAIL)


def test_infer_sex_thresholds() -> None:
    # Arrange
    ratio = np.array([0.0, 0.19, 0.3, 0.41, 1.2, np.nan])

    # Act
    inferred = infer_sex(ratio)

    # Assert
    assert inferred.tolist() == [MALE, MALE, AMBIGUOUS, FEMALE, FEMALE, NOT_INFERRED]


def small_check(x_het_ratio: float, sex: int, x_snps: int = 10) -> SexCheck:
    """A one-individual sex check with the given ratio and enough calls."""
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
        x_calls=np.array([MIN_X_CALLS]),
        autosome_calls=np.array([MIN_AUTOSOME_CALLS]),
    )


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


def test_message_leaves_out_a_ratio_that_cannot_be_computed() -> None:
    # Arrange
    check = small_check(x_het_ratio=np.nan, sex=0)
    pedigree = build_pedigree(
        pl.DataFrame(
            [("F", "a", "0", "0", "0", "1")],
            schema=["fid", "iid", "pid", "mid", "sex", "affection"],
            orient="row",
        )
    )

    # Act
    messages = absolute_sex_check_messages(check, pedigree)

    # Assert
    assert len(messages) == 1
    assert "sex cannot be inferred" in messages[0]
    assert "nan" not in messages[0]
    assert "times autosomal" not in messages[0]


def test_ratio_table_and_summary(tmp_path: Path) -> None:
    # Arrange
    calls = ROUTES["all_sites"](np.random.default_rng(SEED))
    check, pedigree = family_check(calls, (MALE, FEMALE, MALE, 0))

    # Act
    write_x_het_ratios(tmp_path / "ratio.txt", pedigree.frame, check)
    summary = sex_calls(check, pedigree.frame)

    # Assert
    lines = (tmp_path / "ratio.txt").read_text().splitlines()
    assert lines[0] == TABLE_HEADER
    assert lines[1].startswith(f"F\tdad\tmale\t{X_SITES}\t{AUTOSOMAL}\t0.0000\t")
    assert lines[1].endswith("\tmale\tok")
    assert lines[4].startswith("F\tgirl\tunknown\t")
    reason = "recorded sex is unknown; X heterozygosity suggests female"
    assert lines[4].endswith(f"\tfemale\t{reason}")
    assert [c.iid for c in summary] == ["dad", "mum", "son", "girl"]
    assert summary[3].inferred == "female"
    assert summary[3].flag == reason
    assert summary[0].flag is None
    assert summary[0].x_calls == X_SITES


def test_ratio_table_marks_ungenotyped_unknown_sex(tmp_path: Path) -> None:
    # Arrange
    calls = ROUTES["all_sites"](np.random.default_rng(SEED))[:, :3]
    check, pedigree = family_check(calls, (MALE, FEMALE, MALE, 0), (1, 2, 3, 0))

    # Act
    write_x_het_ratios(tmp_path / "ratio.txt", pedigree.frame, check)

    # Assert
    girl = (tmp_path / "ratio.txt").read_text().splitlines()[4]
    assert girl == (
        "F\tgirl\tunknown\tna\tna\tna\tna\tna\tna\t"
        "recorded sex is unknown (not genotyped)"
    )


def test_masked_counts_match_across_chunks(monkeypatch: pytest.MonkeyPatch) -> None:
    # Arrange
    calls = ROUTES["variant_only"](np.random.default_rng(SEED))
    rows = np.random.default_rng(SEED).random(calls.shape[0]) < 0.5
    monkeypatch.setattr(qc, "CHUNK_ROWS", 7)

    # Act
    called, hets = qc.masked_counts(calls, rows)

    # Assert
    assert called.tolist() == (calls[rows] != MISSING).sum(axis=0).tolist()
    assert hets.tolist() == (calls[rows] == 1).sum(axis=0).tolist()


@pytest.mark.divergence(70)
def test_sex_from_ratio_sets_only_unknown_sexes_that_the_ratio_settles() -> None:
    # Arrange: the son and the girl are recorded as unknown
    calls = ROUTES["all_sites"](np.random.default_rng(SEED))
    check, pedigree = family_check(calls, sexes=(MALE, FEMALE, 0, 0))

    # Act
    updated, inferred = qc.sex_from_ratio(check, pedigree)

    # Assert
    assert qc.pedigree_sexes(updated).tolist() == list(TRUE_SEX)
    assert [(i.iid, i.sex) for i in inferred] == [("son", "male"), ("girl", "female")]
    assert qc.pedigree_sexes(pedigree).tolist() == [MALE, FEMALE, 0, 0]


@pytest.mark.divergence(70)
def test_sex_from_ratio_keeps_recorded_sexes_even_when_they_disagree() -> None:
    # Arrange: the girl is recorded as male, the son as unknown
    calls = ROUTES["all_sites"](np.random.default_rng(SEED))
    check, pedigree = family_check(calls, sexes=(MALE, FEMALE, 0, MALE))

    # Act
    updated, inferred = qc.sex_from_ratio(check, pedigree)

    # Assert
    assert qc.pedigree_sexes(updated).tolist() == [MALE, FEMALE, MALE, MALE]
    assert [i.iid for i in inferred] == ["son"]


@pytest.mark.divergence(70)
def test_sex_from_ratio_leaves_ambiguous_and_thin_individuals_unknown() -> None:
    # Arrange: the son's X heterozygosity is set to an in-between ratio, and the
    # girl has too few X calls
    calls = ROUTES["all_sites"](np.random.default_rng(SEED)).copy()
    x = slice(AUTOSOMAL, None)
    first, _ = family_check(calls)
    het_every = round(1 / (0.3 * first.autosome_het_rate[2]))
    calls[x, 2] = np.where(np.arange(X_SITES) % het_every == 0, 1, 0)
    calls[AUTOSOMAL : AUTOSOMAL + X_SITES - MIN_X_CALLS + 1, 3] = MISSING
    check, pedigree = family_check(calls, sexes=(MALE, FEMALE, 0, 0))

    # Act
    updated, inferred = qc.sex_from_ratio(check, pedigree)

    # Assert
    assert check.inferred_sex[2] == AMBIGUOUS
    assert check.inferred_sex[3] == NOT_INFERRED
    assert inferred == []
    assert qc.pedigree_sexes(updated).tolist() == [MALE, FEMALE, 0, 0]


@pytest.mark.divergence(70)
def test_sex_from_ratio_does_nothing_without_x_markers() -> None:
    # Arrange
    calls = ROUTES["all_sites"](np.random.default_rng(SEED))[:AUTOSOMAL]
    check, pedigree = family_check(calls, sexes=(MALE, FEMALE, 0, 0))

    # Act
    _, inferred = qc.sex_from_ratio(check, pedigree)

    # Assert
    assert inferred == []
