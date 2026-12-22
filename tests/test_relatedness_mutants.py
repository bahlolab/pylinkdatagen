"""Unit tests of the helpers in `relatedness`, written to kill mutants found by mutmut.

See "Mutation testing" in docs/testing.md.
"""

import math
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from builders import markers_from

from pylinkdatagen.errors import InputError
from pylinkdatagen.model import AnnotationFormat, Markers
from pylinkdatagen.options import RelatednessCheckPolicy
from pylinkdatagen.relatedness import (
    GENOME_CM,
    MAX_MARKERS,
    MIN_PAIR_MARKERS,
    MIN_SPAN_CM,
    PAIR_SCHEMA,
    PARENT_IBS0_LIMIT,
    Recorded,
    RelatednessCheck,
    RelatednessSummary,
    RelatednessWarning,
    cross_family_message,
    degree_label,
    enforce_relatedness_check,
    format_value,
    full_sibling_matrix,
    generation_order,
    is_flagged,
    king_robust,
    kinship_matrix,
    no_heterozygous_message,
    observed_label,
    pair_spans,
    relatedness_markers,
    span_bins,
    spread_margin,
    summarise_relatedness,
    write_relatedness,
)

NAN = float("nan")


def ints(*values: int) -> np.ndarray:
    return np.array(values, dtype=np.int64)


def markers_with(
    chrom: list[str], cm: list[float | None], freq: list[float]
) -> Markers:
    return markers_from(
        {"chrom": chrom, "cm": cm, "CEU": freq},
        AnnotationFormat.UNIVERSAL,
        "A",
    )


def test_generation_order_puts_parents_before_children() -> None:
    # Act
    chain = generation_order(ints(1, 2, -1, -1), ints(-1, -1, -1, -1))
    only_mother = generation_order(ints(-1, -1, -1), ints(-1, 0, -1))
    only_father = generation_order(ints(-1, 0, -1), ints(-1, -1, -1))

    # Assert
    assert chain.tolist() == [2, 3, 1, 0]
    assert only_mother.tolist() == [0, 2, 1]
    assert only_father.tolist() == [0, 2, 1]


def test_kinship_matrix_of_a_family_with_a_half_cousin_pair() -> None:
    # Arrange: 0 and 1 founders, 2 and 3 their children, 4 a child of 2 and 3
    father = ints(-1, -1, 0, 0, 2)
    mother = ints(-1, -1, 1, 1, 3)

    # Act
    phi = kinship_matrix(father, mother)

    # Assert
    assert phi[2, 0] == 0.25 and phi[0, 2] == 0.25
    assert phi[2, 3] == 0.25
    assert phi[0, 1] == 0.0
    assert phi[0, 0] == 0.5 and phi[2, 2] == 0.5
    assert phi[4, 4] == 0.625  # the child of full siblings is inbred
    assert phi[4, 2] == 0.375


def test_kinship_matrix_with_one_known_parent() -> None:
    # Act
    phi = kinship_matrix(ints(-1, 0), ints(-1, -1))

    # Assert
    assert phi.tolist() == [[0.5, 0.25], [0.25, 0.5]]


def test_kinship_matrix_does_not_use_the_second_parent_of_a_pair_when_absent() -> None:
    # Act
    phi = kinship_matrix(ints(-1, -1, -1), ints(-1, 0, -1))

    # Assert
    assert phi[1, 0] == 0.25
    assert phi[1, 2] == 0.0
    assert phi[1, 1] == 0.5


def test_full_siblings_need_both_parents_known_and_the_same() -> None:
    # Arrange: rows 0 and 1 are full siblings, 2 shares only the father, 3 and 4 have
    # no known parents, 5 and 6 have a father only
    father = ints(10, 10, 10, -1, -1, 11, 11)
    mother = ints(20, 20, 21, -1, -1, -1, -1)

    # Act
    siblings = full_sibling_matrix(_pedigree(father, mother))

    # Assert
    expected = np.zeros((7, 7), dtype=bool)
    expected[0, 1] = expected[1, 0] = True
    assert (siblings == expected).all()


def _pedigree(father: np.ndarray, mother: np.ndarray):
    from pylinkdatagen.model import Pedigree

    frame = pl.DataFrame({"fid": ["F"] * father.size})
    return Pedigree(frame=frame, father_idx=father, mother_idx=mother)


def test_relatedness_markers_use_common_autosomal_markers() -> None:
    # Arrange
    markers = markers_with(
        ["1", "1", "1", "1", "X", "2", "2"],
        [0.0] * 7,
        [0.05, 0.95, 0.049, 0.96, 0.5, 0.5, 1.0],
    )

    # Act
    rows = relatedness_markers(markers, "CEU")

    # Assert
    assert rows.tolist() == [0, 1, 5]


def test_relatedness_markers_are_thinned_evenly_above_the_limit() -> None:
    # Arrange
    n = MAX_MARKERS + 50_001
    markers = markers_with(["1"] * n, [0.0] * n, [0.5] * n)
    exact = markers_with(["1"] * MAX_MARKERS, [0.0] * MAX_MARKERS, [0.5] * MAX_MARKERS)

    # Act
    rows = relatedness_markers(markers, "CEU")
    all_rows = relatedness_markers(exact, "CEU")

    # Assert
    assert rows.size == MAX_MARKERS
    assert rows[0] == 0 and rows[-1] == n - 1
    assert rows.dtype.kind == "i"
    assert all_rows.tolist() == list(range(MAX_MARKERS))


def test_span_bins_group_by_chromosome_and_five_centimorgans() -> None:
    # Arrange: bins 0, 0, then -1 and 3 and 2 for rows that differ
    markers = markers_with(
        ["1", "1", "Y", "1", "11", "1", "1", "1"],
        [0.0, 4.9, 1.0, 60.0, 10.0, None, -1.0, 1.0],
        [0.5] * 8,
    )

    # Act
    bins = span_bins(markers, np.arange(8))

    # Assert
    assert bins[0] == bins[1] == bins[7]
    assert bins[2] == -1 and bins[5] == -1
    assert len({int(bins[0]), int(bins[3]), int(bins[4]), int(bins[6])}) == 4
    assert bins[bins >= 0].min() == 0


def test_pair_spans_count_bins_where_both_samples_have_a_call() -> None:
    # Arrange: three samples, bins 0, 0, 1 and one unusable marker
    calls = np.array([[0, 1, -1], [0, -1, -1], [2, 2, -1], [1, 1, 1]], dtype=np.int8)
    bins = np.array([1, 0, 0, -1])

    # Act
    spans = pair_spans(calls, bins)

    # Assert
    assert spans.tolist() == [[10, 10, 0], [10, 10, 0], [0, 0, 0]]
    assert spans.dtype == np.int64


def test_king_robust_of_one_pair() -> None:
    # Arrange
    calls = np.array([[1, 1], [1, 0], [0, 2], [2, 2]], dtype=np.int8)

    # Act
    observed = king_robust(calls)

    # Assert
    assert observed.kinship[0, 1] == pytest.approx(-0.75)
    assert observed.ibs0[0, 1] == pytest.approx(0.25)
    assert observed.markers.tolist() == [[4, 4], [4, 4]]
    assert observed.markers.dtype == np.int64
    assert observed.heterozygous.tolist() == [2, 1]
    assert observed.heterozygous.dtype == np.int64


def test_king_robust_has_no_kinship_without_heterozygous_calls() -> None:
    # Arrange
    calls = np.array([[0, 0], [2, 2]], dtype=np.int8)

    # Act
    observed = king_robust(calls)

    # Assert
    assert math.isnan(observed.kinship[0, 1])


@pytest.mark.parametrize(
    ("kinship", "label"),
    [
        (0.355, "duplicate"),
        (0.354, "first degree"),
        (0.178, "first degree"),
        (0.177, "second degree"),
        (0.0885, "second degree"),
        (0.0884, "third degree"),
        (0.0443, "third degree"),
        (0.0442, "unrelated"),
        (-0.1, "unrelated"),
    ],
)
def test_degree_label_bounds(kinship: float, label: str) -> None:
    # Act and assert
    assert degree_label(kinship) == label


def test_spread_margin() -> None:
    # Arrange
    base = 4.0 * 0.0309 * 0.1**0.323

    # Act and assert
    assert spread_margin(0.0) == 0.03
    assert spread_margin(-0.1) == 0.03
    assert spread_margin(0.1) == pytest.approx(base)
    assert spread_margin(0.1, GENOME_CM * 2) == pytest.approx(base)
    assert spread_margin(0.1, 0.0) == pytest.approx(base * math.sqrt(GENOME_CM))
    assert spread_margin(0.1, 1.0) == pytest.approx(base * math.sqrt(GENOME_CM))


def test_observed_label_limits_are_inclusive() -> None:
    # Act and assert
    assert (
        observed_label(0.25, 0.0, MIN_PAIR_MARKERS, MIN_SPAN_CM) == "parent-offspring"
    )
    assert observed_label(0.25, 0.0, MIN_PAIR_MARKERS - 1, MIN_SPAN_CM) == "NA"
    assert observed_label(0.25, 0.0, MIN_PAIR_MARKERS, MIN_SPAN_CM - 1) == "NA"
    assert observed_label(NAN, 0.0, MIN_PAIR_MARKERS, MIN_SPAN_CM) == "NA"
    assert (
        observed_label(0.25, PARENT_IBS0_LIMIT, MIN_PAIR_MARKERS, MIN_SPAN_CM)
        == "parent-offspring"
    )
    assert (
        observed_label(0.25, PARENT_IBS0_LIMIT * 2, MIN_PAIR_MARKERS, MIN_SPAN_CM)
        == "full siblings"
    )


def recorded(
    kinship: float,
    king: float,
    parent_offspring: bool = False,
    full_siblings: bool = False,
    same_family: bool = True,
) -> Recorded:
    return Recorded(kinship, king, parent_offspring, full_siblings, same_family)


def test_close_rule_flags_parent_ibs0_above_the_limit_only() -> None:
    # Arrange
    parent = recorded(0.25, 0.25, parent_offspring=True)

    # Act and assert
    assert not is_flagged(parent, 0.25, PARENT_IBS0_LIMIT, "parent-offspring")
    assert is_flagged(parent, 0.25, PARENT_IBS0_LIMIT * 2, "parent-offspring")


def test_close_rule_needs_a_different_degree_and_a_gap_beyond_the_margin() -> None:
    # Arrange
    siblings = recorded(0.25, 0.25, full_siblings=True)
    near = recorded(0.0885 * 2, 0.0885, parent_offspring=True)

    # Act and assert
    assert not is_flagged(near, 0.0880, 0.0, "unrelated")
    assert is_flagged(siblings, 0.175, 0.02, "second degree")


def test_a_pedigree_sibling_pair_is_checked_strictly_not_by_the_spread_margin() -> None:
    # Arrange: kinship 0.175 is 0.075 below 0.25, within the spread margin of 0.079
    siblings = recorded(0.25, 0.25, full_siblings=True)
    cousins = recorded(0.25, 0.25)

    # Act and assert
    assert is_flagged(siblings, 0.175, 0.02, "second degree")
    assert not is_flagged(cousins, 0.175, 0.02, "second degree")


def test_relatives_in_other_families_are_flagged_only_as_duplicates() -> None:
    # Arrange
    other = recorded(0.0, 0.0, same_family=False)

    # Act and assert
    assert is_flagged(other, 0.5, 0.0, "duplicate")
    assert not is_flagged(other, 0.25, 0.02, "full siblings")
    assert not is_flagged(other, 0.5, 0.0, "NA")


def test_no_heterozygous_message() -> None:
    # Act
    message = no_heterozygous_message("F", "a", 1200)

    # Assert
    assert message == (
        "Individual F a has no heterozygous calls at the 1200 relatedness markers, "
        "so its relatedness cannot be estimated. Check its calls."
    )


def pair_frame(rows: list[tuple]) -> pl.DataFrame:
    return pl.DataFrame(rows, schema=PAIR_SCHEMA, orient="row")


FIRST = (
    "F",
    "a",
    "G",
    "b",
    0.0,
    0.0,
    "unrelated",
    0.25,
    0.01,
    5000,
    3000,
    "first degree",
    False,
)
SECOND = (
    "F",
    "c",
    "H",
    "d",
    0.0,
    0.0,
    "unrelated",
    0.12,
    0.02,
    5000,
    3000,
    "second degree",
    False,
)
FLAGGED = (
    "F",
    "e",
    "F",
    "f",
    0.25,
    0.25,
    "full siblings",
    0.0,
    0.2,
    4000,
    2500,
    "unrelated",
    True,
)


def test_cross_family_message_names_the_first_pair() -> None:
    # Act
    message = cross_family_message(pair_frame([FIRST, SECOND]))

    # Assert
    assert message == (
        "2 pairs of individuals in different families look related, for example "
        "F a and G b (first degree); see relatedness.txt. This is expected when a "
        "pedigree is split into sub-pedigrees; otherwise check for a sample swap."
    )


def test_enforce_fail_joins_the_problems_and_names_the_marker_count() -> None:
    # Arrange
    check = RelatednessCheck(
        pairs=pair_frame([FLAGGED, FLAGGED]),
        markers=4000,
        span_cm=2500,
        no_heterozygous=(("F", "z"),),
    )

    # Act and assert
    with pytest.raises(InputError) as caught:
        enforce_relatedness_check(check, RelatednessCheckPolicy.FAIL)
    lines = str(caught.value).split("\n")
    assert len(lines) == 3
    assert lines[0].startswith("Individual F z has no heterozygous calls at the 4000 ")
    assert lines[1].startswith("Individuals F e and F f are full siblings")


def test_enforce_warn_reports_each_problem_and_the_cross_family_pairs() -> None:
    # Arrange
    check = RelatednessCheck(
        pairs=pair_frame([FLAGGED, FIRST]), markers=4000, span_cm=2500
    )

    # Act
    with pytest.warns(RelatednessWarning) as record:
        enforce_relatedness_check(check, RelatednessCheckPolicy.WARN)

    # Assert
    texts = [str(w.message) for w in record]
    assert len(texts) == 2
    assert texts[0].startswith("Individuals F e and F f")
    assert texts[1].startswith("1 pairs of individuals in different families")


def test_format_value() -> None:
    # Act and assert
    assert format_value(True) == "Yes"
    assert format_value(False) == "No"
    assert format_value(0.5) == "0.5000"
    assert format_value(NAN) == "NA"
    assert format_value(math.inf) == "NA"
    assert format_value(7) == "7"
    assert format_value("x") == "x"


def test_write_relatedness_writes_a_tab_separated_table(tmp_path: Path) -> None:
    # Arrange
    check = RelatednessCheck(pairs=pair_frame([FLAGGED]), markers=4000, span_cm=2500)
    path = tmp_path / "relatedness.txt"

    # Act
    write_relatedness(path, check)

    # Assert
    lines = path.read_text().splitlines()
    assert lines[0].split("\t")[:3] == ["FID1", "IID1", "FID2"]
    assert lines[1] == (
        "F\te\tF\tf\t0.2500\t0.2500\tfull siblings\t0.0000\t0.2000\t4000\t2500\t"
        "unrelated\tYes"
    )


def test_summaries_of_a_check_and_of_a_check_that_is_off() -> None:
    # Arrange
    check = RelatednessCheck(
        pairs=pair_frame([FLAGGED, FIRST]),
        markers=4000,
        span_cm=2500,
        no_heterozygous=(("F", "z"),),
    )

    # Act
    off = summarise_relatedness(None, RelatednessCheckPolicy.OFF)
    summary = summarise_relatedness(check, RelatednessCheckPolicy.WARN)

    # Assert
    assert off == RelatednessSummary("off", "off", 0, 0, 0, [], [], [])
    assert summary.policy == "warn"
    assert summary.status == check.status
    assert (summary.markers, summary.span_cm, summary.pairs) == (4000, 2500, 2)
    assert [row["iid1"] for row in summary.flagged] == ["e"]
    assert [row["iid1"] for row in summary.cross_family] == ["a"]
    assert "flagged" not in summary.flagged[0]
    assert summary.no_heterozygous == ["F z"]
