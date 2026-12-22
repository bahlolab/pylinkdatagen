"""Unit tests of the helpers in `population_fit`, written to kill mutants found by mutmut.

See "Mutation testing" in docs/testing.md.
"""

import math

import numpy as np
import polars as pl
import pytest

from pylinkdatagen.model import MISSING, Pedigree, SampleMap
from pylinkdatagen.population_fit import (
    FREQUENCY_CLIP,
    MIN_FIT_MARKERS,
    OK,
    PopulationFit,
    call_coverage,
    compared_scores,
    fit_individuals,
    fit_status,
    fit_warning,
    frequency_correlation,
    jackknife_se,
    low_coverage,
    observed_frequency,
    row_log_likelihood,
    shared_rows,
)


def test_row_log_likelihood_of_each_genotype() -> None:
    # Arrange
    calls = np.array([[0, 1, 2, MISSING]], dtype=np.int8)
    freq = np.array([0.25])
    p, q = 0.25, 0.75

    # Act
    per_genotype = [
        row_log_likelihood(calls[:, [j]], freq)[0] for j in range(calls.shape[1])
    ]
    together = row_log_likelihood(calls, freq)

    # Assert
    assert per_genotype[0] == pytest.approx(2 * math.log(q))
    assert per_genotype[1] == pytest.approx(math.log(2 * p * q))
    assert per_genotype[2] == pytest.approx(2 * math.log(p))
    assert per_genotype[3] == 0.0
    assert together[0] == pytest.approx(sum(per_genotype))


def test_row_log_likelihood_clips_the_frequency() -> None:
    # Act
    zero = row_log_likelihood(np.array([[2]], dtype=np.int8), np.array([0.0]))
    one = row_log_likelihood(np.array([[0]], dtype=np.int8), np.array([1.0]))

    # Assert
    assert zero[0] == pytest.approx(2 * math.log(FREQUENCY_CLIP))
    assert one[0] == pytest.approx(2 * math.log(FREQUENCY_CLIP))


def test_observed_frequency() -> None:
    # Arrange
    calls = np.array([[0, 2, MISSING], [1, 1, 2], [MISSING, MISSING, MISSING]])

    # Act
    observed = observed_frequency(calls)

    # Assert
    assert observed[0] == 0.5
    assert observed[1] == pytest.approx(4 / 6)
    assert math.isnan(observed[2])


def test_frequency_correlation_needs_variation_in_both_series() -> None:
    # Arrange
    observed = np.array([0.1, 0.5, 0.9, np.nan])

    # Act and assert
    assert frequency_correlation(observed, np.array([0.1, 0.5, 0.9, 0.3])) == (
        pytest.approx(1.0)
    )
    assert frequency_correlation(observed, np.array([0.5, 0.5, 0.5, 0.3])) is None
    assert (
        frequency_correlation(np.array([0.3, 0.3, 0.3]), np.array([0.1, 0.5, 0.9]))
        is None
    )
    assert frequency_correlation(np.array([0.1, np.nan]), np.array([0.1, 0.5])) is None
    assert frequency_correlation(np.array([0.1, 0.9]), np.array([0.2, 0.8])) == (
        pytest.approx(1.0)
    )


def test_jackknife_needs_two_blocks_and_positive_counts() -> None:
    # Arrange
    diffs = np.array([1.0, 2.0, 3.0, 4.0])
    counts = np.array([1, 1, 1, 1])

    # Act and assert
    assert jackknife_se(diffs, counts, blocks=1) is None
    assert jackknife_se(diffs[:1], counts[:1]) is None
    assert jackknife_se(diffs, np.array([0, 0, 1, 1]), blocks=2) is None
    two = jackknife_se(diffs, counts, blocks=2)
    # Estimates leave one block out: (3 + 4) / 2 = 3.5 and (1 + 2) / 2 = 1.5.
    assert two == pytest.approx(math.sqrt(0.5 * ((3.5 - 2.5) ** 2 + (1.5 - 2.5) ** 2)))
    three = jackknife_se(diffs, counts, blocks=4)
    assert three is not None and three > 0


def test_call_coverage_without_usable_sites_is_zero_per_sample() -> None:
    # Arrange
    calls = np.array([[0, MISSING], [1, 1]])

    # Act and assert
    assert call_coverage(calls, 0).tolist() == [0.0, 0.0]
    assert call_coverage(calls, 1).tolist() == [2.0, 1.0]
    assert call_coverage(calls, 4).tolist() == [0.5, 0.25]


def test_shared_rows() -> None:
    # Arrange
    freqs = pl.DataFrame({"A": [0.1, None, 0.3], "B": [0.1, 0.2, None]})

    # Act and assert
    assert shared_rows(freqs, ["A", "B"]).tolist() == [True, False, False]
    assert shared_rows(freqs, []).tolist() == [False, False, False]
    assert shared_rows(freqs, []).dtype == bool


def test_compared_scores_rank_the_better_population_first() -> None:
    # Arrange
    calls = np.array([[2, 2], [0, 0], [1, 1], [2, 0]] * 5, dtype=np.int8)
    freqs = pl.DataFrame(
        {
            "near": [0.9, 0.1, 0.5, 0.5] * 5,
            "far": [0.1, 0.9, 0.5, 0.5] * 5,
        }
    )

    # Act
    scores = compared_scores(calls, freqs)

    # Assert
    assert [s.population for s in scores] == ["near", "far"]
    assert scores[0].gap == 0.0
    near, far = scores
    assert near.mean_log_likelihood is not None and far.mean_log_likelihood is not None
    assert far.gap == pytest.approx(near.mean_log_likelihood - far.mean_log_likelihood)
    assert far.gap_se is not None and far.gap_se >= 0
    total = int((calls != MISSING).sum())
    assert near.mean_log_likelihood == pytest.approx(
        row_log_likelihood(calls, freqs["near"].to_numpy()).sum() / total
    )


def test_fit_individuals_takes_founders_with_no_parent_at_all() -> None:
    # Arrange: row 2 has a father but no mother, so it is not a founder
    frame = pl.DataFrame({"fid": ["F", "F", "F"], "iid": ["a", "b", "c"]})
    pedigree = Pedigree(
        frame=frame,
        father_idx=np.array([-1, -1, 0]),
        mother_idx=np.array([-1, -1, -1]),
    )
    samples = SampleMap(columns=(1, 2, 3))

    # Act
    columns, stand_ins = fit_individuals(pedigree, samples)

    # Assert
    assert columns == (0, 1)
    assert stand_ins == ()


def test_low_coverage_names_one_or_every_individual() -> None:
    # Arrange
    coverage = {"F a": 0.1, "F b": 0.8, "F c": 0.5}

    # Act and assert
    assert low_coverage(coverage) == "low call coverage (0.10 in F a)"
    assert low_coverage(coverage, every=True) == (
        "low call coverage (0.10 in F a; 0.50 in F c)"
    )
    assert low_coverage({"F b": 0.8}) is None


def test_fit_status_limits() -> None:
    # Act and assert
    assert fit_status(MIN_FIT_MARKERS, {}) == OK
    assert fit_status(MIN_FIT_MARKERS - 1, {}) == (
        f"too few markers ({MIN_FIT_MARKERS - 1} < {MIN_FIT_MARKERS})"
    )


def fit(gap: float | None, gap_se: float | None, status: str = OK) -> PopulationFit:
    return PopulationFit(
        chosen="CEU",
        best="TSI",
        gap=gap,
        gap_se=gap_se,
        status=status,
        individuals=(),
        stand_ins=(),
        coverage={},
        markers=0,
        genotypes=0,
        scores=(),
    )


def test_fit_warning_needs_a_gap_beyond_the_threshold_and_twice_its_error() -> None:
    # Act and assert
    assert fit_warning(fit(0.02, 0.001)) is None
    assert fit_warning(fit(0.05, 0.03)) is None
    assert fit_warning(fit(0.05, 0.025)) is None
    assert fit_warning(fit(None, 0.001)) is None
    assert fit_warning(fit(0.05, None)) is None
    assert fit_warning(fit(0.05, 0.001, "too few markers")) is None
    assert fit_warning(fit(0.05, 0.001)) is not None
