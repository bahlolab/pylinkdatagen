"""Unit tests of the small helpers in `qc`, written to kill mutants found by mutmut.

See "Mutation testing" in docs/testing.md.
"""

import warnings

import numpy as np
import polars as pl
import pytest
from test_qc import (
    TRIO_ROWS,
    everyone,
    make_genotypes,
    make_markers,
    make_pedigree,
)

from pylinkdatagen.errors import InputError
from pylinkdatagen.model import MISSING, Genotypes, Markers, Pedigree
from pylinkdatagen.options import MendelAction, SexCheckPolicy, WfhbsMode
from pylinkdatagen.qc import (
    AMBIGUOUS,
    FEMALE,
    MALE,
    MIN_AUTOSOME_CALLS,
    MIN_X_CALLS,
    NOT_INFERRED,
    MaskedX,
    QcInputs,
    SexCheck,
    SexCheckWarning,
    call_counts,
    check_masked_calls,
    chromosome_classes,
    enforce_absolute_sex_check,
    enforce_sex_check,
    enough_calls,
    finite_or_none,
    het_ratio,
    infer_sex,
    inference_phrase,
    mask_unknown_sex_x,
    masked_counts,
    masked_individuals,
    mendel_errors,
    mendel_keep,
    parent_columns,
    per_row,
    qc_inputs,
    rate,
    ratio_clause,
    remove_wfhbs,
    sample_families,
    sex_calls,
    sex_check,
    sex_check_failures,
    sex_ratio_flags,
    sex_z_scores,
    trio_errors,
    ungenotyped_unknown_sex,
    unknown_sex_rows,
    wfhbs_markers,
    wfhbs_mask,
)

NAN = float("nan")


def make_check(
    sex: list[int],
    genotyped: list[bool] | None = None,
    x_snps: int = 5,
    inferred: list[int] | None = None,
    x_calls: list[int] | None = None,
    auto_calls: list[int] | None = None,
    z: list[float] | None = None,
) -> SexCheck:
    """A `SexCheck` with chosen sexes, genotyped rows and inferred sexes."""
    n = len(sex)
    nan = np.full(n, np.nan)
    return SexCheck(
        sex=np.array(sex),
        genotyped=np.array(genotyped if genotyped is not None else [True] * n),
        x_het_rate=nan,
        z=np.array(z) if z is not None else nan,
        y_call_rate=nan,
        y_snps=0,
        autosome_het_rate=nan,
        x_het_ratio=nan,
        inferred_sex=np.array(inferred if inferred is not None else [MALE] * n),
        x_snps=x_snps,
        x_calls=np.array(x_calls if x_calls is not None else [1000] * n),
        autosome_calls=np.array(auto_calls if auto_calls is not None else [2000] * n),
    )


def test_unchecked_reports_the_limits_as_inclusive() -> None:
    # Arrange
    at_x = make_check([1], x_calls=[MIN_X_CALLS])
    at_auto = make_check([1], auto_calls=[MIN_AUTOSOME_CALLS])
    below_x = make_check([1], x_calls=[MIN_X_CALLS - 1])
    below_auto = make_check([1], auto_calls=[MIN_AUTOSOME_CALLS - 1])

    # Act and assert
    assert at_x.unchecked(0) is None
    assert at_auto.unchecked(0) is None
    assert below_x.unchecked(0) == f"fewer than {MIN_X_CALLS} X calls"
    assert below_auto.unchecked(0) == f"fewer than {MIN_AUTOSOME_CALLS} autosomal calls"


def test_chromosome_classes_of_odd_names() -> None:
    # Arrange
    names = ["1", "22", "X", "Y", "MT", "2X", "chrX", None]
    frame = pl.DataFrame({"id": [f"s{i}" for i in range(len(names))], "chrom": names})
    markers = Markers(frame=frame, format=make_markers(["1"]).format, freq_allele="A")

    # Act
    classes = chromosome_classes(markers)

    # Assert
    assert classes.numbered.tolist() == [1, 1, 0, 0, 0, 1, 0, 0]
    assert classes.x_suffix.tolist() == [0, 0, 1, 0, 0, 1, 1, 0]
    assert classes.x.tolist() == [0, 0, 1, 0, 0, 0, 0, 0]
    assert classes.y.tolist() == [0, 0, 0, 1, 0, 0, 0, 0]
    assert classes.slot.tolist() == [0, 21, 22, -1, -1, -1, -1, -1]
    assert classes.group.tolist() == [0, 21, 22, -1, -1, -1, 22, -1]
    assert classes.slot.dtype == np.int8


def test_all_heterozygous_message_is_exact() -> None:
    # Arrange
    het_rate = np.array([1.0, 1.0])
    sex = np.array([MALE, MALE])

    # Act and assert
    with pytest.raises(
        InputError,
        match=r"^Every genotyped male is heterozygous at every X SNP; "
        r"the sex check cannot be computed\. Please check your data\.$",
    ):
        sex_z_scores(het_rate, sex)


def test_per_row_keeps_the_type_of_values_and_fill() -> None:
    # Arrange
    genotyped = np.array([True, False, True])

    # Act
    floats = per_row(np.array([0.5, 0.25]), genotyped, 0)
    ints = per_row(np.array([3, 4]), genotyped, 0)
    ints_with_nan = per_row(np.array([3, 4]), genotyped, np.nan)

    # Assert
    assert floats.tolist() == [0.5, 0.0, 0.25]
    assert ints.tolist() == [3, 0, 4]
    assert ints.dtype.kind == "i"
    assert ints_with_nan.dtype == np.float64
    assert ints_with_nan[0] == 3 and np.isnan(ints_with_nan[1])


def test_masked_counts_are_integer_and_chunked_by_rows() -> None:
    # Arrange
    calls = np.array([[0, 1], [1, MISSING], [2, 1]], dtype=np.int8)
    rows = np.array([True, True, False])

    # Act
    called, hets = masked_counts(calls, rows)

    # Assert
    assert called.tolist() == [2, 1]
    assert hets.tolist() == [1, 1]
    assert called.dtype == np.int64
    assert hets.dtype == np.int64


def test_rate_and_ratio_are_nan_without_a_denominator_and_do_not_warn() -> None:
    # Arrange
    top = np.array([1.0, 0.0, 1.0])
    bottom = np.array([0.0, 0.0, 2.0])

    # Act
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        rates = rate(top, bottom)
        ratios = het_ratio(top, bottom)

    # Assert
    assert np.isnan(rates[:2]).all() and rates[2] == 0.5
    assert np.isnan(ratios[:2]).all() and ratios[2] == 0.5


def test_infer_sex_limits() -> None:
    # Arrange
    ratio = np.array([0.1, 0.2, 0.3, 0.4, 0.5, np.nan])

    # Act
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        inferred = infer_sex(ratio)

    # Assert
    assert inferred.tolist() == [MALE, AMBIGUOUS, AMBIGUOUS, AMBIGUOUS, FEMALE, -1]
    assert inferred.dtype == np.int8


def test_enough_calls_limits_are_inclusive() -> None:
    # Arrange
    x = np.array([MIN_X_CALLS, MIN_X_CALLS, MIN_X_CALLS - 1])
    auto = np.array([MIN_AUTOSOME_CALLS, MIN_AUTOSOME_CALLS - 1, MIN_AUTOSOME_CALLS])

    # Act and assert
    assert enough_calls(x, auto).tolist() == [True, False, False]


def test_sex_check_pads_ungenotyped_rows_and_has_no_y_rate_without_y() -> None:
    # Arrange
    rows = [*TRIO_ROWS, ("F", "ghost", "0", "0", "1", "1")]
    pedigree = make_pedigree(rows)
    markers = make_markers(["1", "X"])
    genotypes = make_genotypes(markers, [[0, 1, 2], [1, 1, 1]])
    samples = type(everyone(pedigree))(columns=(1, 2, 3, 0))

    # Act
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        check = sex_check(
            qc_inputs(markers, genotypes, pedigree, samples), SexCheckPolicy.OFF
        )

    # Assert
    assert check.x_calls.tolist() == [1, 1, 1, 0]
    assert check.autosome_calls.tolist() == [1, 1, 1, 0]
    assert check.inferred_sex.dtype == np.int8
    assert check.inferred_sex.tolist() == [NOT_INFERRED] * 4
    assert check.y_call_rate.dtype == np.float64
    assert np.isnan(check.y_call_rate).all()


def test_sex_check_failures_need_a_z_score_beyond_the_limit() -> None:
    # Arrange
    check = make_check([1, 1, 1, 1], z=[5.0, 5.01, -5.01, NAN])

    # Act
    failures = sex_check_failures(check)

    # Assert
    assert failures.tolist() == [1, 2]


def test_inference_phrases() -> None:
    # Act and assert
    assert inference_phrase(MALE) == "X heterozygosity suggests male"
    assert inference_phrase(FEMALE) == "X heterozygosity suggests female"
    assert (
        inference_phrase(AMBIGUOUS)
        == "X heterozygosity is ambiguous between male and female"
    )
    assert inference_phrase(NOT_INFERRED) == "sex cannot be inferred"


def test_ratio_clause() -> None:
    # Act and assert
    assert ratio_clause(NAN) == ""
    assert ratio_clause(0.12345) == " (X heterozygosity 0.123 times autosomal)"


def test_ratio_flags_with_a_single_x_marker() -> None:
    # Arrange
    check = make_check([FEMALE], inferred=[MALE], x_snps=1)

    # Act
    flags = sex_ratio_flags(check)

    # Assert
    assert flags == {0: "recorded as female but X heterozygosity suggests male"}


def test_ungenotyped_unknown_sex_rows() -> None:
    # Arrange
    check = make_check([0, 0, 1, 2], genotyped=[True, False, False, True])
    no_x = make_check([0, 0, 1, 2], genotyped=[True, False, False, True], x_snps=0)

    # Act and assert
    assert ungenotyped_unknown_sex(check).tolist() == [1]
    assert unknown_sex_rows(check).tolist() == [0]
    assert ungenotyped_unknown_sex(no_x).size == 0
    assert ungenotyped_unknown_sex(no_x).dtype == np.int64
    assert unknown_sex_rows(no_x).size == 0
    assert unknown_sex_rows(no_x).dtype == np.int64


def test_finite_or_none() -> None:
    # Act and assert
    assert finite_or_none(NAN) is None
    assert finite_or_none(np.float64(0.25)) == 0.25


def test_sex_calls_lists_each_genotyped_individual() -> None:
    # Arrange
    pedigree = make_pedigree(
        [("F", "a", "0", "0", "1", "1"), ("G", "b", "0", "0", "2", "1")]
    )
    check = SexCheck(
        sex=np.array([MALE, FEMALE]),
        genotyped=np.array([False, True]),
        x_het_rate=np.array([NAN, 0.25]),
        z=np.array([NAN, 0.0]),
        y_call_rate=np.array([NAN, NAN]),
        y_snps=0,
        autosome_het_rate=np.array([NAN, 0.5]),
        x_het_ratio=np.array([NAN, 0.5]),
        inferred_sex=np.array([NOT_INFERRED, FEMALE]),
        x_snps=3,
        x_calls=np.array([0, 700]),
        autosome_calls=np.array([0, 1500]),
    )

    # Act
    calls = sex_calls(check, pedigree.frame)

    # Assert
    assert len(calls) == 1
    call = calls[0]
    assert (call.fid, call.iid, call.recorded, call.inferred) == (
        "G",
        "b",
        "female",
        "female",
    )
    assert (call.x_calls, call.autosome_calls) == (700, 1500)
    assert (call.x_het_rate, call.autosome_het_rate, call.x_het_ratio) == (
        0.25,
        0.5,
        0.5,
    )
    assert call.flag is None


def test_sex_check_warnings_point_at_the_caller() -> None:
    # Arrange
    pedigree = make_pedigree(
        [
            ("F", "a", "0", "0", "1", "1"),
            ("F", "b", "0", "0", "0", "1"),
        ]
    )
    failing = make_check(
        [1, 0], genotyped=[True, False], z=[9.0, NAN], inferred=[FEMALE, -1]
    )

    # Act
    with pytest.warns(SexCheckWarning) as first:
        enforce_sex_check(failing, pedigree)
    with pytest.warns(SexCheckWarning) as second:
        enforce_absolute_sex_check(failing, pedigree)

    # Assert
    assert str(first[0].message) == (
        "Individual F a seems unlikely to have the recorded sex "
        "(X heterozygosity z-score 9.00). Please check your data."
    )
    assert str(second[1].message) == (
        "Individual F b has unknown sex and no genotypes; MINX needs "
        "a sex for every individual on X. Please set it in the pedigree."
    )


def test_parent_columns_use_minus_one_for_missing_parents() -> None:
    # Arrange
    pedigree = make_pedigree(TRIO_ROWS)
    samples = type(everyone(pedigree))(columns=(1, 2, 3))

    # Act
    father, mother = parent_columns(pedigree, samples)

    # Assert
    assert father.tolist() == [-1, -1, 0]
    assert mother.tolist() == [-1, -1, 1]


@pytest.mark.parametrize(
    ("father", "mother", "child", "error"),
    [
        (1, 2, MISSING, False),  # a heterozygous parent and a missing child
        (2, 1, MISSING, False),
        (MISSING, MISSING, 1, False),  # a heterozygous child of missing parents
        (MISSING, 0, 1, False),
        (0, MISSING, 1, False),
        (2, MISSING, 0, True),  # one parent is enough
        (MISSING, 2, 0, True),
    ],
)
def test_trio_errors_edge_cases(
    father: int, mother: int, child: int, error: bool
) -> None:
    # Arrange
    calls = np.array([[father, mother, child]], dtype=np.int8)
    x = np.array([False])
    male = np.array([False, False, False])

    # Act
    errors, checked = trio_errors(
        calls, x, male, np.array([-1, -1, 0]), np.array([-1, -1, 1])
    )

    # Assert
    assert errors[0].tolist() == [False, False, error]
    assert checked.tolist() == [False, False, True]


def test_trio_errors_with_a_parent_in_the_first_column_only() -> None:
    # Arrange: the father is column 0 and the mother is not genotyped, then the reverse
    calls = np.array([[2, 0, 0], [0, 2, 0]], dtype=np.int8)
    x = np.array([False, False])
    male = np.array([False] * 3)

    # Act
    errors, checked = trio_errors(
        calls, x, male, np.array([-1, -1, 0]), np.array([-1, -1, -1])
    )
    errors_m, checked_m = trio_errors(
        calls, x, male, np.array([-1, -1, -1]), np.array([-1, -1, 0])
    )

    # Assert
    assert errors[:, 2].tolist() == [True, False]
    assert checked.tolist() == [False, False, True]
    assert errors_m[:, 2].tolist() == [True, False]
    assert checked_m.tolist() == [False, False, True]


def test_call_counts_skip_chromosomes_that_r997_does_not_count() -> None:
    # Arrange
    markers = make_markers(["1", "X", "Y"])
    calls = np.array([[0, MISSING], [1, 1], [2, 2]], dtype=np.int8)

    # Act
    called, called_x = call_counts(calls, chromosome_classes(markers))

    # Assert
    assert called.tolist() == [2, 1]
    assert called_x.tolist() == [1, 1]


def test_sample_families_index_is_integer() -> None:
    # Arrange
    pedigree = make_pedigree([*TRIO_ROWS, ("G", "x", "0", "0", "1", "1")])
    samples = type(everyone(pedigree))(columns=(1, 2, 3, 4))

    # Act
    families, member_of = sample_families(pedigree, samples)

    # Assert
    assert families == ("F", "G")
    assert member_of.tolist() == [0, 0, 0, 1]
    assert member_of.dtype == np.int64


def test_mendel_errors_fill_ungenotyped_rows_with_zero() -> None:
    # Arrange
    pedigree = make_pedigree([*TRIO_ROWS, ("G", "ghost", "0", "0", "1", "1")])
    markers = make_markers(["X"])
    genotypes = make_genotypes(markers, [[0, 2, 1]])
    samples = type(everyone(pedigree))(columns=(1, 2, 3, 0))

    # Act
    check = mendel_errors(qc_inputs(markers, genotypes, pedigree, samples))

    # Assert
    assert check.sample_errors[3] == 0
    assert check.called_x[3] == 0
    assert check.called[3] == 0
    assert check.called_x.tolist()[:3] == [1, 1, 1]


def test_mendel_keep_has_one_entry_per_marker() -> None:
    # Arrange
    pedigree = make_pedigree(TRIO_ROWS)
    markers = make_markers(["1", "1"])
    genotypes = make_genotypes(markers, [[0, 2, 1], [0, 0, 2]])
    check = mendel_errors(qc_inputs(markers, genotypes, pedigree, everyone(pedigree)))

    # Act
    keep = mendel_keep(check, MendelAction.KEEP)
    removed = mendel_keep(check, MendelAction.REMOVE_SNPS)

    # Assert
    assert keep.tolist() == [True, True] and keep.dtype == bool
    assert removed.tolist() == [True, False]


def test_wfhbs_markers_and_mask_when_off_or_without_families() -> None:
    # Arrange
    pedigree = make_pedigree(TRIO_ROWS)
    markers = make_markers(["1", "1", "1"])
    genotypes = make_genotypes(markers, [[0, 0, 0], [0, 2, 1], [1, 1, 1]])
    check = mendel_errors(qc_inputs(markers, genotypes, pedigree, everyone(pedigree)))

    # Act
    off = wfhbs_mask(genotypes, check, WfhbsMode.OFF)
    union = wfhbs_mask(genotypes, check, WfhbsMode.UNION)
    empty = wfhbs_markers(np.zeros((3, 0), dtype=bool), WfhbsMode.UNION)

    # Assert
    assert off.tolist() == [False, False, False] and off.dtype == bool
    assert union.tolist() == [True, False, False]
    assert empty.tolist() == [False, False, False] and empty.dtype == bool


def unknown_sex_case() -> tuple[Markers, Genotypes, SexCheck, Pedigree, QcInputs]:
    """Two genotyped individuals, the second of unknown sex, on X and chromosome 1."""
    pedigree = make_pedigree(
        [("F", "m", "0", "0", "1", "1"), ("F", "u", "0", "0", "0", "1")]
    )
    markers = make_markers(["1", "X", "X"])
    genotypes = make_genotypes(markers, [[1, 1], [0, 2], [1, 1]])
    samples = everyone(pedigree)
    inputs = qc_inputs(markers, genotypes, pedigree, samples)
    check = sex_check(inputs, SexCheckPolicy.OFF)
    return markers, genotypes, check, pedigree, inputs


def test_mask_unknown_sex_x_sets_only_their_x_calls_missing() -> None:
    # Arrange
    _, genotypes, check, pedigree, inputs = unknown_sex_case()

    # Act
    masked = mask_unknown_sex_x(genotypes, inputs.classes, check, inputs.samples)

    # Assert
    assert masked.calls.tolist() == [[1, 1], [0, MISSING], [1, MISSING]]
    assert genotypes.calls.tolist() == [[1, 1], [0, 2], [1, 1]]
    assert masked_individuals(check, pedigree) == [MaskedX("F", "u")]


def test_mask_unknown_sex_x_without_unknown_sex_returns_the_input() -> None:
    # Arrange
    pedigree = make_pedigree(TRIO_ROWS)
    markers = make_markers(["X"])
    genotypes = make_genotypes(markers, [[0, 2, 1]])
    inputs = qc_inputs(markers, genotypes, pedigree, everyone(pedigree))
    check = sex_check(inputs, SexCheckPolicy.OFF)

    # Act
    masked = mask_unknown_sex_x(genotypes, inputs.classes, check, inputs.samples)

    # Assert
    assert masked is genotypes
    assert masked_individuals(check, pedigree) == []


def test_check_masked_calls_stops_when_nothing_is_called() -> None:
    # Arrange
    _, genotypes, check, pedigree, inputs = unknown_sex_case()
    empty = Genotypes(
        marker_ids=genotypes.marker_ids,
        sample_ids=genotypes.sample_ids,
        calls=np.full(genotypes.calls.shape, MISSING, dtype=np.int8),
    )

    # Act and assert
    with pytest.raises(
        InputError,
        match=r"^Every genotype call is on chromosome X and belongs to an individual "
        r"of unknown sex, whose X calls are set missing: F u\. Set their "
        r"sex in the PED file or use --sex-check off\.$",
    ):
        check_masked_calls(
            empty, masked_individuals(check, pedigree), check, inputs.samples
        )


def test_check_masked_calls_warns_of_an_individual_left_without_calls() -> None:
    # Arrange
    _, genotypes, check, pedigree, inputs = unknown_sex_case()
    masked = mask_unknown_sex_x(genotypes, inputs.classes, check, inputs.samples)
    bare = Genotypes(
        marker_ids=masked.marker_ids,
        sample_ids=masked.sample_ids,
        calls=np.array([[1, MISSING], [0, MISSING], [1, MISSING]], dtype=np.int8),
    )

    # Act
    with pytest.warns(SexCheckWarning) as record:
        check_masked_calls(
            bare, masked_individuals(check, pedigree), check, inputs.samples
        )

    # Assert
    assert str(record[0].message) == (
        "No calls are left for F u after setting their X calls missing "
        "because their sex is unknown. Set their sex in the PED file or use "
        "--sex-check off."
    )


def test_check_masked_calls_is_quiet_when_calls_remain() -> None:
    # Arrange
    _, genotypes, check, pedigree, inputs = unknown_sex_case()
    masked = mask_unknown_sex_x(genotypes, inputs.classes, check, inputs.samples)

    # Act
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        check_masked_calls(
            masked, masked_individuals(check, pedigree), check, inputs.samples
        )


def test_wfhbs_union_and_intersection_over_two_families() -> None:
    # Arrange: family F is the trio, family G one individual
    pedigree = make_pedigree([*TRIO_ROWS, ("G", "x", "0", "0", "1", "1")])
    markers = make_markers(["1", "1", "1"])
    genotypes = make_genotypes(markers, [[0, 0, 0, 0], [0, 2, 1, 0], [0, 2, 1, 1]])
    samples = type(everyone(pedigree))(columns=(1, 2, 3, 4))
    check = mendel_errors(qc_inputs(markers, genotypes, pedigree, samples))

    # Act
    off = wfhbs_mask(genotypes, check, WfhbsMode.OFF)
    union = wfhbs_mask(genotypes, check, WfhbsMode.UNION)
    intersection = wfhbs_mask(genotypes, check, WfhbsMode.INTERSECTION)
    kept, _ = remove_wfhbs(markers, genotypes, check, WfhbsMode.UNION)

    # Assert
    assert off.tolist() == [False, False, False]
    assert union.tolist() == [True, True, False]
    assert intersection.tolist() == [True, False, False]
    assert kept.frame["id"].to_list() == ["snp2"]


def test_trio_errors_without_a_father_do_not_read_the_last_column() -> None:
    # Arrange: columns are the mother, the child and an unrelated BB sample
    calls = np.array([[0, 0, 2]], dtype=np.int8)
    x = np.array([False])
    male = np.array([False, False, False])
    absent = np.array([-1, -1, -1])

    # Act
    no_father, _ = trio_errors(calls, x, male, absent, np.array([-1, 0, -1]))
    no_mother, _ = trio_errors(calls, x, male, np.array([-1, 0, -1]), absent)

    # Assert
    assert no_father.tolist() == [[False, False, False]]
    assert no_mother.tolist() == [[False, False, False]]
