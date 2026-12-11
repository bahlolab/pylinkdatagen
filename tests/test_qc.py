"""Sex check, Mendel checks, actions and their tables on small synthetic families."""

import contextlib
import warnings
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from builders import markers_from

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.pedigree import build_pedigree
from pylinkdatagen.model import (
    MISSING,
    AnnotationFormat,
    Genotypes,
    Markers,
    Pedigree,
    SampleMap,
)
from pylinkdatagen.options import MendelAction, SexCheckPolicy, WfhbsMode
from pylinkdatagen.qc import (
    QcInputs,
    SexCheck,
    SexCheckWarning,
    apply_mendel_action,
    chromosome_classes,
    enforce_sex_check,
    mendel_errors,
    qc_inputs,
    remove_wfhbs,
    sex_check,
    sex_check_failures,
    sex_z_scores,
    wfhbs_flags,
    wfhbs_markers,
)
from pylinkdatagen.qc_tables import (
    mendel_error_snps,
    write_mendel_errors,
    write_mendel_errors_per_chromosome,
    write_mendel_errors_per_sample,
    write_mendel_errors_per_snp,
    write_wiped_genotypes,
    write_x_het_rates,
    write_y_call_rates,
)

_ = MISSING
TRIO_ROWS = [
    ("F", "dad", "0", "0", "1", "1"),
    ("F", "mum", "0", "0", "2", "1"),
    ("F", "kid", "dad", "mum", "2", "2"),
]


def make_pedigree(rows: Sequence[tuple[str, ...]]) -> Pedigree:
    frame = pl.DataFrame(
        rows,
        schema=["fid", "iid", "pid", "mid", "sex", "affection"],
        orient="row",
    )
    return build_pedigree(frame)


def make_markers(chroms: list[str], positions: list[int] | None = None) -> Markers:
    n = len(chroms)
    pos = positions or list(range(1000, 1000 * (n + 1), 1000))
    columns = {
        "id": [f"snp{i}" for i in range(n)],
        "rsid": [f"rs{i}" for i in range(n)],
        "chrom": chroms,
        "pos": pos,
        "cm": [0.5 * i for i in range(n)],
        "pos_text": [str(p) for p in pos],
    }
    return markers_from(columns, AnnotationFormat.UNIVERSAL, "A")


def make_genotypes(markers: Markers, calls: list[list[int]]) -> Genotypes:
    array = np.array(calls, dtype=np.int8)
    return Genotypes(
        marker_ids=markers.frame["id"],
        sample_ids=tuple(("F", str(j)) for j in range(array.shape[1])),
        calls=array,
    )


def everyone(pedigree: Pedigree) -> SampleMap:
    return SampleMap(columns=tuple(range(1, pedigree.frame.height + 1)))


@pytest.mark.parametrize(
    ("dad", "mum", "kid", "error"),
    [
        (0, 2, 0, True),  # mother and child opposite homozygotes
        (0, 2, 2, True),  # father and child opposite homozygotes
        (0, 0, 1, True),  # both parents AA, child heterozygous
        (2, 2, 1, True),  # both parents BB, child heterozygous
        (0, 2, 1, False),
        (1, 1, 0, False),
        (1, 1, 2, False),
        (2, 1, 2, False),
        (_, 2, 0, True),  # one missing parent still checks the other
        (_, 0, 1, False),  # no trio check without both parents
        (0, 0, _, False),  # missing child
    ],
)
def test_autosomal_mendel_rules(dad, mum, kid, error):
    # Arrange
    pedigree = make_pedigree(TRIO_ROWS)
    markers = make_markers(["1"])
    genotypes = make_genotypes(markers, [[dad, mum, kid]])

    # Act
    check = mendel_errors(qc_inputs(markers, genotypes, pedigree, everyone(pedigree)))

    # Assert
    assert check.errors[0].tolist() == [False, False, error]


def test_son_on_x_is_checked_against_mother_only():
    # Arrange: father and son opposite homozygotes, then mother and son
    rows = [*TRIO_ROWS[:2], ("F", "son", "dad", "mum", "1", "2")]
    pedigree = make_pedigree(rows)
    markers = make_markers(["X", "X"])
    genotypes = make_genotypes(markers, [[0, 2, 2], [0, 2, 0]])

    # Act
    check = mendel_errors(qc_inputs(markers, genotypes, pedigree, everyone(pedigree)))

    # Assert
    assert check.errors[:, 2].tolist() == [False, True]


def test_male_x_heterozygotes_are_wiped_and_counted():
    # Arrange: XY is not X, so a son there is checked with the autosomal rules
    rows = [*TRIO_ROWS[:2], ("F", "son", "dad", "mum", "1", "2")]
    pedigree = make_pedigree(rows)
    markers = make_markers(["X", "XY", "X"])
    genotypes = make_genotypes(markers, [[1, 1, 1], [2, 0, 0], [2, 0, 0]])

    # Act
    check = mendel_errors(qc_inputs(markers, genotypes, pedigree, everyone(pedigree)))

    # Assert
    assert check.genotypes.calls.tolist() == [[_, 1, _], [2, 0, 0], [2, 0, 0]]
    assert check.errors.tolist() == [
        [True, False, True],
        [False, False, True],
        [False, False, False],
    ]
    assert check.sample_errors.tolist() == [1, 0, 2]


@pytest.mark.divergence(38)
def test_unknown_sex_x_heterozygotes_count_but_are_kept():
    # Arrange
    pedigree = make_pedigree([("F", "a", "0", "0", "0", "1")])
    markers = make_markers(["X", "1"])
    genotypes = make_genotypes(markers, [[1], [1]])

    # Act
    check = mendel_errors(qc_inputs(markers, genotypes, pedigree, everyone(pedigree)))

    # Assert
    assert check.sample_errors.tolist() == [1]
    assert not check.errors.any()
    assert check.genotypes.calls.tolist() == [[1], [1]]


def test_parents_found_through_sample_columns():
    # Arrange: the father is not genotyped, so the child is checked against mum
    pedigree = make_pedigree(TRIO_ROWS)
    samples = SampleMap(columns=(0, 1, 2))
    markers = make_markers(["1", "1"])
    genotypes = make_genotypes(markers, [[0, 0], [2, 0]])

    # Act
    check = mendel_errors(qc_inputs(markers, genotypes, pedigree, samples))

    # Assert
    assert check.checked.tolist() == [False, False, True]
    assert check.errors[:, 1].tolist() == [False, True]
    assert check.called.tolist() == [0, 2, 2]


def test_chromosome_classes():
    # Act
    classes = chromosome_classes(make_markers(["1", "22", "X", "XY", "Y", "MT"]))

    # Assert
    assert classes.slot.tolist() == [0, 21, 22, -1, -1, -1]
    assert classes.group.tolist() == [0, 21, 22, -1, -1, -1]
    assert classes.x_suffix.tolist() == [False, False, True, False, False, False]


def test_sex_check_rates() -> None:
    # Arrange
    pedigree = make_pedigree(TRIO_ROWS)
    markers = make_markers(["X", "X", "X", "X", "Y", "Y"])
    genotypes = make_genotypes(
        markers,
        [[0, 1, 0], [0, 1, 2], [_, 0, 0], [0, 1, 2], [0, _, 0], [_, _, 2]],
    )

    # Act
    check = sex_check(qc_inputs(markers, genotypes, pedigree, everyone(pedigree)))

    # Assert
    assert check.x_het_rate.tolist() == pytest.approx([0, 0.75, 0])
    assert check.z[0] == 0
    assert check.z[1] == pytest.approx(0.375 / np.sqrt(0.375 * 0.625 / 2))
    assert check.y_call_rate.tolist() == [0.5, 0, 1]
    assert check.y_snps == 2


def test_sex_z_scores_standardise_within_sex():
    # Arrange
    rates = np.array([0.2, 0.4, 0.3, np.nan])
    sex = np.array([2, 2, 0, 1])

    # Act
    z = sex_z_scores(rates, sex)

    # Assert
    se = np.sqrt(0.3 * 0.7 / 2)
    assert z[:2] == pytest.approx([-0.1 / se, 0.1 / se])
    assert np.isnan(z[2:]).all()


def test_sex_z_scores_all_heterozygous_is_an_error():
    # Act / Assert
    with pytest.raises(InputError, match="heterozygous at every X SNP"):
        sex_z_scores(np.array([1.0, 1.0]), np.array([1, 1]))


def failing_sex_check(
    policy: SexCheckPolicy = SexCheckPolicy.FAIL,
) -> tuple[SexCheck, Pedigree]:
    """Ninety-nine women with X heterozygosity 0.3 and one with none."""
    rows = [("F", f"w{i}", "0", "0", "2", "1") for i in range(100)]
    pedigree = make_pedigree(rows)
    markers = make_markers(["X"] * 10)
    woman = [1, 1, 1, 0, 0, 0, 0, 2, 2, 2]
    calls = np.array([woman] * 99 + [[0] * 10], dtype=np.int8).T
    genotypes = make_genotypes(markers, calls.tolist())
    return sex_check(
        qc_inputs(markers, genotypes, pedigree, everyone(pedigree)), policy
    ), pedigree


@pytest.mark.divergence(16)
def test_sex_check_failure_warns_by_default() -> None:
    # Arrange
    check, pedigree = failing_sex_check()

    # Act / Assert
    assert sex_check_failures(check).tolist() == [99]
    with pytest.warns(SexCheckWarning, match="Individual F w99"):
        enforce_sex_check(check, pedigree)


@pytest.mark.divergence(16)
@pytest.mark.parametrize(
    ("policy", "outcome"),
    [
        (SexCheckPolicy.FAIL, pytest.raises(InputError, match="Individual F w99")),
        (SexCheckPolicy.WARN, pytest.warns(SexCheckWarning, match="Individual F w99")),
        (SexCheckPolicy.OFF, contextlib.nullcontext()),
    ],
)
def test_sex_check_policy_decides_what_a_failure_does(
    policy: SexCheckPolicy, outcome: contextlib.AbstractContextManager
) -> None:
    # Arrange
    check, pedigree = failing_sex_check()

    # Act / Assert
    with warnings.catch_warnings():
        warnings.simplefilter("error" if policy is SexCheckPolicy.OFF else "default")
        with outcome:
            enforce_sex_check(check, pedigree, policy=policy)


def two_families() -> tuple[Markers, Genotypes, Pedigree, SampleMap]:
    rows = [*TRIO_ROWS, ("G", "g", "0", "0", "2", "1")]
    pedigree = make_pedigree(rows)
    markers = make_markers(["1", "1", "2"])
    genotypes = make_genotypes(markers, [[0, 0, 2, 1], [0, 0, 0, 1], [0, 2, 1, 1]])
    return markers, genotypes, pedigree, everyone(pedigree)


@pytest.mark.parametrize(
    ("action", "ids", "calls"),
    [
        (
            MendelAction.KEEP,
            ["snp0", "snp1", "snp2"],
            [[0, 0, 2, 1], [0, 0, 0, 1], [0, 2, 1, 1]],
        ),
        (MendelAction.REMOVE_SNPS, ["snp1", "snp2"], [[0, 0, 0, 1], [0, 2, 1, 1]]),
        (
            MendelAction.REMOVE_GPF,
            ["snp0", "snp1", "snp2"],
            [[_, _, _, 1], [0, 0, 0, 1], [0, 2, 1, 1]],
        ),
    ],
)
def test_mendel_actions(action, ids, calls):
    # Arrange
    markers, genotypes, pedigree, samples = two_families()
    check = mendel_errors(qc_inputs(markers, genotypes, pedigree, samples))

    # Act
    kept_markers, kept = apply_mendel_action(markers, check, action)

    # Assert
    assert kept_markers.frame["id"].to_list() == ids
    assert kept.marker_ids.to_list() == ids
    assert kept.calls.tolist() == calls


@pytest.mark.parametrize(
    ("calls", "flagged"),
    [
        ([0, 0, _], True),  # AA or missing
        ([2, _, 2], True),  # BB or missing
        ([_, _, _], True),  # all missing counts, as in r997
        ([0, 1, 0], False),
        ([0, 2, 0], False),  # homozygous, but not by state
    ],
)
def test_wfhbs_flags_one_family(calls: list[int], flagged: bool) -> None:
    # Arrange
    array = np.array([calls], dtype=np.int8)
    member_of = np.zeros(3, dtype=np.int64)

    # Act
    flags = wfhbs_flags(array, member_of, 1)

    # Assert
    assert flags.tolist() == [[flagged]]


def test_wfhbs_flags_per_family() -> None:
    # Arrange: samples 0 and 1 in family 0, sample 2 in family 1
    array = np.array([[0, 0, 1], [0, 1, 2]], dtype=np.int8)
    member_of = np.array([0, 0, 1])

    # Act
    flags = wfhbs_flags(array, member_of, 2)

    # Assert
    assert flags.tolist() == [[True, False], [False, True]]


@pytest.mark.parametrize(
    ("mode", "removed"),
    [
        (WfhbsMode.OFF, [False, False, False]),
        (WfhbsMode.UNION, [True, True, False]),
        (WfhbsMode.INTERSECTION, [False, True, False]),
    ],
)
def test_wfhbs_markers_by_mode(mode: WfhbsMode, removed: list[bool]) -> None:
    # Arrange
    flags = np.array([[True, False], [True, True], [False, False]])

    # Act
    result = wfhbs_markers(flags, mode)

    # Assert
    assert result.tolist() == removed


@pytest.mark.parametrize("mode", list(WfhbsMode))
def test_wfhbs_markers_without_families_removes_nothing(mode: WfhbsMode) -> None:
    # Arrange
    flags = np.zeros((3, 0), dtype=bool)

    # Act
    result = wfhbs_markers(flags, mode)

    # Assert
    assert result.tolist() == [False, False, False]


@pytest.mark.divergence(36)
def test_remove_wfhbs_ignores_families_without_genotypes() -> None:
    # Arrange: family H has no genotyped member (divergence 36)
    pedigree = make_pedigree([*TRIO_ROWS, ("H", "h", "0", "0", "1", "1")])
    samples = SampleMap(columns=(1, 2, 3, 0))
    markers = make_markers(["1", "1", "1"])
    genotypes = make_genotypes(markers, [[0, 0, 0], [0, 1, 1], [2, 2, 2]])
    check = mendel_errors(qc_inputs(markers, genotypes, pedigree, samples))

    # Act
    kept_markers, kept = remove_wfhbs(markers, genotypes, check, WfhbsMode.UNION)

    # Assert
    assert kept_markers.frame["id"].to_list() == ["snp1"]
    assert kept.calls.tolist() == [[0, 1, 1]]


def test_mendel_tables(tmp_path):
    # Arrange
    markers, genotypes, pedigree, samples = two_families()
    check = mendel_errors(qc_inputs(markers, genotypes, pedigree, samples))
    frame = pedigree.frame

    # Act
    write_mendel_errors(tmp_path / "me.txt", markers, check)
    write_mendel_errors_per_sample(tmp_path / "sample.txt", frame, check)
    write_mendel_errors_per_snp(tmp_path / "snp.txt", check, frame.height)
    write_mendel_errors_per_chromosome(tmp_path / "chrom.txt", check, {"1"})
    write_wiped_genotypes(tmp_path / "wiped.txt", markers, check)

    # Assert
    rule = "=" * 27
    assert (tmp_path / "me.txt").read_text().splitlines() == [
        "Chr\tcM\tbp\tSNP_rsID",
        rule,
        "1\t0.00\t1000\tsnp0",
        rule,
    ]
    assert (tmp_path / "sample.txt").read_text().splitlines()[1:] == [
        (
            "F\tdad\t0\tna\tno SNPs for chromosome X available; "
            "no Mendelian error check possible"
        ),
        (
            "F\tmum\tna\tna\tno Mendelian error check; "
            "individual likely a female without parents genotyped"
        ),
        "F\tkid\t1\t3.3e-01\tautosome",
        (
            "G\tg\tna\tna\tno Mendelian error check; "
            "individual likely a female without parents genotyped"
        ),
    ]
    assert (tmp_path / "snp.txt").read_text().splitlines() == [
        "ME_Freq\t#_SNPs",
        "0\t2",
        "1\t1",
        "2\t0",
        "3\t0",
        "4\t0",
    ]
    assert (tmp_path / "chrom.txt").read_text().splitlines() == [
        "Chr\tME_Freq\tME_Rate",
        "1\t1\t0.5000",
    ]
    assert (tmp_path / "wiped.txt").read_text().splitlines() == [
        "Family\tChr\tPhyPos\tSNP_ID",
        "F\t1\t1000\tsnp0",
    ]


def test_mendel_errors_sorted_by_position_then_id(tmp_path):
    # Arrange: two sons heterozygous on X, at the same position
    pedigree = make_pedigree([("F", "a", "0", "0", "1", "1")])
    markers = make_markers(["X", "X", "1"], positions=[500, 500, 900])
    markers = Markers(
        frame=markers.frame.with_columns(id=pl.Series(["z", "b", "c"])),
        format=markers.format,
    )
    genotypes = make_genotypes(markers, [[1], [1], [0]])
    check = mendel_errors(qc_inputs(markers, genotypes, pedigree, everyone(pedigree)))

    # Act
    write_mendel_errors(tmp_path / "me.txt", markers, check)
    write_mendel_errors_per_sample(tmp_path / "sample.txt", pedigree.frame, check)

    # Assert
    lines = (tmp_path / "me.txt").read_text().splitlines()
    assert lines[2:4] == ["X\t0.50\t500\tb", "X\t0.00\t500\tz"]
    assert (tmp_path / "sample.txt").read_text().splitlines()[1] == (
        "F\ta\t2\t1.0e+00\tchromosome X only"
    )


def test_sex_tables(tmp_path):
    # Arrange
    pedigree = make_pedigree(TRIO_ROWS)
    markers = make_markers(["X", "X"])
    genotypes = make_genotypes(markers, [[0, 1, _], [0, 0, _]])
    check = sex_check(
        qc_inputs(markers, genotypes, pedigree, SampleMap(columns=(1, 2, 3)))
    )

    # Act
    write_x_het_rates(tmp_path / "x.txt", pedigree.frame, check)
    write_y_call_rates(tmp_path / "y.txt", pedigree.frame, check)

    # Assert
    assert (tmp_path / "x.txt").read_text().splitlines() == [
        "FID\tIID\tSex\tProHetX\tSex_Specific_z-Stat",
        "F\tdad\tmale\t0.0000\t0.0000",
        "F\tmum\tfemale\t0.5000\t0.0000",
        "F\tkid\tfemale\tna\tna",
    ]
    assert (tmp_path / "y.txt").read_text() == ""


def all_het_females_inputs() -> QcInputs:
    """Two males and two females; the only X site has every female called 0/1."""
    pedigree = make_pedigree(
        [
            ("F", "m1", "0", "0", "1", "1"),
            ("F", "m2", "0", "0", "1", "1"),
            ("F", "f1", "0", "0", "2", "1"),
            ("F", "f2", "0", "0", "2", "1"),
        ]
    )
    markers = make_markers(["X"])
    genotypes = make_genotypes(markers, [[0, 2, 1, 1]])
    return qc_inputs(markers, genotypes, pedigree, everyone(pedigree))


def test_sex_check_off_neither_warns_nor_stops_on_uncomputable_z_scores() -> None:
    # Arrange
    inputs = all_het_females_inputs()

    # Act
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        check = sex_check(inputs, SexCheckPolicy.OFF)

    # Assert
    assert check.z[:2].tolist() == [0.0, 0.0]
    assert np.isnan(check.z[2:]).all()


def test_sex_check_off_still_computes_the_z_scores_on_normal_data() -> None:
    # Arrange
    reference, _ = failing_sex_check(SexCheckPolicy.FAIL)

    # Act
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        check, _ = failing_sex_check(SexCheckPolicy.OFF)

    # Assert
    assert not np.isnan(check.z).any()
    assert check.z.tolist() == pytest.approx(reference.z.tolist())


@pytest.mark.divergence(16)
def test_sex_check_warn_scores_the_sex_that_can_be_scored() -> None:
    # Arrange: females cannot be scored; one of 100 males has a female-like rate
    rows = [("F", f"m{i}", "0", "0", "1", "1") for i in range(100)]
    rows += [("F", f"f{i}", "0", "0", "2", "1") for i in range(2)]
    pedigree = make_pedigree(rows)
    markers = make_markers(["X"] * 10)
    man, odd_man, woman = [0] * 10, [1, 1, 1, 0, 0, 0, 0, 2, 2, 2], [1] * 10
    calls = np.array([man] * 99 + [odd_man] + [woman] * 2, dtype=np.int8).T
    inputs = qc_inputs(
        markers, make_genotypes(markers, calls.tolist()), pedigree, everyone(pedigree)
    )

    # Act
    with pytest.warns(SexCheckWarning, match="Every genotyped female"):
        check = sex_check(inputs, SexCheckPolicy.WARN)

    # Assert
    assert np.isnan(check.z[100:]).all()
    assert sex_check_failures(check).tolist() == [99]


@pytest.mark.divergence(16)
def test_sex_check_warn_warns_that_the_z_scores_cannot_be_computed() -> None:
    # Arrange
    inputs = all_het_females_inputs()

    # Act
    with pytest.warns(SexCheckWarning, match="z-score check cannot be computed"):
        check = sex_check(inputs, SexCheckPolicy.WARN)

    # Assert
    assert check.z[:2].tolist() == [0.0, 0.0]
    assert np.isnan(check.z[2:]).all()
    assert check.x_het_rate.tolist() == [0.0, 0.0, 1.0, 1.0]


def test_sex_check_fail_stops_when_the_z_scores_cannot_be_computed() -> None:
    # Arrange
    inputs = all_het_females_inputs()

    # Act / Assert
    with pytest.raises(InputError, match="heterozygous at every X SNP"):
        sex_check(inputs, SexCheckPolicy.FAIL)


@pytest.mark.divergence(48)
def test_mendel_errors_name_legacy_illumina_markers_by_rs_name(tmp_path: Path) -> None:
    # Arrange: r997 would print the probe ID (rsid), the port prints the rs name (id).
    pedigree = make_pedigree(TRIO_ROWS)
    columns = {
        "id": ["rs1"],
        "rsid": ["probe1"],
        "chrom": ["1"],
        "pos": [1000],
        "cm": [0.5],
        "pos_text": ["1000"],
    }
    markers = markers_from(columns, AnnotationFormat.ILLUMINA_LEGACY, "A")
    genotypes = make_genotypes(markers, [[0, 2, 0]])
    check = mendel_errors(qc_inputs(markers, genotypes, pedigree, everyone(pedigree)))

    # Act
    snps = mendel_error_snps(markers, check)
    write_mendel_errors(tmp_path / "me.txt", markers, check)

    # Assert
    text = (tmp_path / "me.txt").read_text()
    assert snps["id"].to_list() == ["rs1"]
    assert "rs1" in text
    assert "probe1" not in text
