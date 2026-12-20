"""`--pop-het-test` and `--best-pop-test`: the chi-square of genotypes against a
population's frequencies, and the tables that report it."""

import dataclasses
import json
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from test_run import (
    AUTOSOMAL,
    X_SITES,
    genetic_map,
    make_inputs,
    run_args,
    site_table,
)
from typer.testing import CliRunner

from pylinkdatagen.cli import app, population_test_warning
from pylinkdatagen.model import MISSING, AnnotationFormat, Genotypes, Markers
from pylinkdatagen.options import (
    MendelAction,
    PopHetMode,
    RelatednessCheckPolicy,
    SexCheckPolicy,
)
from pylinkdatagen.pop_test_tables import (
    best_pop_text,
    pop_het_details,
    pop_het_summary,
)
from pylinkdatagen.pop_tests import (
    Individual,
    Tally,
    best_pop_test,
    individual,
    pop_het_test,
    window_rows,
)
from pylinkdatagen.resources.build import BuildInfo, build_annotation, write_annotation
from pylinkdatagen.run.pipeline import RunConfig, population_test_note, run_pipeline


def small_markers(
    chrom: list[str], frequencies: dict[str, list[float | None]]
) -> Markers:
    """Markers with `frequencies` of allele A, one list for each population."""
    frame = pl.DataFrame(
        {"id": [f"m{i}" for i in range(len(chrom))], "chrom": chrom, **frequencies}
    )
    return Markers(frame, AnnotationFormat.ILLUMINA_LEGACY, freq_allele="A")


def small_genotypes(rows: list[list[int]]) -> Genotypes:
    """Genotypes with a row for each marker and a column for each individual."""
    calls = np.array(rows, dtype=np.int8)
    ids = pl.Series([f"m{i}" for i in range(len(rows))])
    return Genotypes(ids, tuple(("F", str(k)) for k in range(calls.shape[1])), calls)


FEMALE = individual("F", "0", "2", 0)
MALE = individual("F", "1", "1", 1)


def test_window_is_closed() -> None:
    # Arrange
    markers = small_markers(["1"] * 5, {"CEU": [0.39, 0.4, 0.5, 0.6, 0.61]})

    # Act
    inside = window_rows(markers, "CEU")

    # Assert
    assert inside.tolist() == [False, True, True, True, False]


def test_window_leaves_out_missing_frequencies() -> None:
    # Arrange
    markers = small_markers(["1"] * 2, {"CEU": [None, 0.5]})

    # Act
    inside = window_rows(markers, "CEU")

    # Assert
    assert inside.tolist() == [False, True]


def test_chi_square_compares_observed_with_hardy_weinberg_counts() -> None:
    # Arrange: four markers at p = 0.5 expect 1 AA, 2 AB and 1 BB.
    markers = small_markers(["1"] * 4, {"CEU": [0.5] * 4})
    genotypes = small_genotypes([[0, 0], [1, 0], [1, 0], [2, 0]])

    # Act
    test = pop_het_test(
        markers, genotypes, (FEMALE, dataclasses.replace(FEMALE, column=1)), "CEU"
    )

    # Assert
    assert test is not None
    assert test.autosome_chi2() == pytest.approx((0.0, 12.0))
    assert test.genome.tallies[1].chi2 == pytest.approx(12.0)
    assert test.autosome is not None
    assert test.autosome.snps == 4
    assert test.autosome.mean_het == pytest.approx(0.5)


def test_markers_outside_the_window_are_not_tested() -> None:
    # Arrange
    markers = small_markers(["1"] * 3, {"CEU": [0.5, 0.1, 0.9]})
    genotypes = small_genotypes([[1], [0], [2]])

    # Act
    test = pop_het_test(markers, genotypes, (FEMALE,), "CEU")

    # Assert
    assert test is not None
    assert test.genome.snps == 1


def test_no_marker_in_the_window_gives_no_test() -> None:
    # Arrange
    markers = small_markers(["1"], {"CEU": [0.1]})
    genotypes = small_genotypes([[0]])

    # Act
    test = pop_het_test(markers, genotypes, (FEMALE,), "CEU")

    # Assert
    assert test is None


def test_frequencies_of_allele_b_are_turned_into_those_of_allele_a() -> None:
    # Arrange: both rows of one marker, p(B) = 0.45 and p(A) = 0.55 with 0 = AA.
    legacy = small_markers(["1"] * 2, {"CEU": [0.55] * 2})
    version2 = dataclasses.replace(
        small_markers(["1"] * 2, {"CEU": [0.45] * 2}), freq_allele="B"
    )
    genotypes = small_genotypes([[0], [1]])

    # Act
    expected = [
        pop_het_test(m, genotypes, (FEMALE,), "CEU") for m in (legacy, version2)
    ]

    # Assert
    assert expected[0] is not None
    assert expected[1] is not None
    assert expected[0].genome.exp_aa == pytest.approx(expected[1].genome.exp_aa)


def male_on_x() -> Tally:
    """The X row of a male with an AA call and a heterozygous call at p = 0.5."""
    markers = small_markers(["X", "X"], {"CEU": [0.5, 0.5]})
    genotypes = small_genotypes([[0], [1]])
    test = pop_het_test(markers, genotypes, (individual("F", "1", "1", 0),), "CEU")
    assert test is not None
    assert test.autosome is None
    return test.chromosomes[-1].tallies[0]


def test_male_x_calls_are_hemizygous() -> None:
    # Arrange and act
    x = male_on_x()

    # Assert: expected AA with probability p and BB with 1 - p, and no AB.
    assert (x.exp_aa, x.exp_het, x.exp_bb) == (0.5, 0.0, 0.5)


def test_a_heterozygous_male_x_call_is_missing() -> None:
    # Arrange and act
    x = male_on_x()

    # Assert
    assert (x.geno, x.miss, x.hom_aa, x.het, x.hom_bb) == (1, 1, 1, 0, 0)


def test_chromosome_without_markers_has_no_chi_square() -> None:
    # Arrange
    markers = small_markers(["1"], {"CEU": [0.5]})
    genotypes = small_genotypes([[1]])

    # Act
    test = pop_het_test(markers, genotypes, (FEMALE,), "CEU")

    # Assert
    assert test is not None
    empty = test.chromosomes[1]
    assert (empty.label, empty.snps, empty.mean_het) == ("2", 0, -9.0)
    assert empty.tallies[0].chi2 is None


def test_best_population_is_the_one_with_the_smallest_chi_square() -> None:
    # Arrange: genotypes of heterozygotes fit p = 0.5 better than p = 0.4.
    markers = small_markers(["1"] * 4, {"AAA": [0.4] * 4, "BBB": [0.5] * 4})
    genotypes = small_genotypes([[1], [1], [1], [1]])

    # Act
    best = best_pop_test(markers, genotypes, (FEMALE,), ("AAA", "BBB"))

    # Assert
    assert best.best(0) == "BBB"


def test_best_population_is_the_first_on_a_tie() -> None:
    # Arrange: two populations with the same frequencies, so the same chi-square.
    markers = small_markers(["1"] * 2, {"AAA": [0.5] * 2, "BBB": [0.5] * 2})
    genotypes = small_genotypes([[1], [1]])

    # Act
    best = best_pop_test(markers, genotypes, (FEMALE,), ("AAA", "BBB"))

    # Assert
    assert best.best(0) == "AAA"


def test_summary_table_has_a_row_for_each_individual() -> None:
    # Arrange
    markers = small_markers(["1"] * 4, {"CEU": [0.5] * 4})
    genotypes = small_genotypes([[0, 1], [1, 1], [1, 1], [2, 1]])
    test = pop_het_test(markers, genotypes, (FEMALE, MALE), "CEU")
    assert test is not None

    # Act
    text = pop_het_summary(test)

    # Assert
    assert text.splitlines() == [
        "Family\tMember\tSex\tGenomeChi^2\tAutosomeChi^2",
        "F\t0\tFemale\t  0.000\t   0.000",
        "F\t1\tMale\t  4.000\t   4.000",
    ]


def test_sex_of_an_individual_with_no_recorded_sex_is_spelled_unknown() -> None:
    # Arrange
    markers = small_markers(["1"], {"CEU": [0.5]})
    genotypes = small_genotypes([[1]])
    test = pop_het_test(markers, genotypes, (individual("F", "9", "0", 0),), "CEU")
    assert test is not None

    # Act
    text = pop_het_summary(test)

    # Assert
    assert text.splitlines()[1].split("\t")[2] == "Unknown"


def test_details_table_depends_on_the_mode() -> None:
    # Arrange
    markers = small_markers(["1", "2"], {"CEU": [0.5, 0.5]})
    genotypes = small_genotypes([[1], [1]])
    test = pop_het_test(markers, genotypes, (FEMALE,), "CEU")
    assert test is not None

    # Act
    texts = {m: pop_het_details(test, m, None) for m in PopHetMode if m != "summary"}

    # Assert
    assert "Hom_AA" in texts[PopHetMode.VERBOSE]
    assert "   1\t      1" not in texts[PopHetMode.VERBOSE]
    assert "ObsGeno" in texts[PopHetMode.PER_CHR]
    assert "Expect" not in texts[PopHetMode.PER_CHR]
    assert "   1\t      1" in texts[PopHetMode.PER_CHR_VERBOSE]
    assert "Expect" in texts[PopHetMode.PER_CHR_VERBOSE]


def test_details_table_lists_only_the_chromosomes_asked_for() -> None:
    # Arrange
    markers = small_markers(["1", "2"], {"CEU": [0.5, 0.5]})
    genotypes = small_genotypes([[1], [1]])
    test = pop_het_test(markers, genotypes, (FEMALE,), "CEU")
    assert test is not None

    # Act
    text = pop_het_details(test, PopHetMode.PER_CHR, {"2"})

    # Assert
    rows = [line.split("\t")[0].strip() for line in text.splitlines()]
    assert "2" in rows
    assert "1" not in rows
    assert "3" not in rows


def test_best_table_marks_populations_with_no_marker_as_not_available() -> None:
    # Arrange
    markers = small_markers(["1"] * 2, {"AAA": [0.5] * 2, "BBB": [0.1] * 2})
    genotypes = small_genotypes([[1], [1]])
    best = best_pop_test(markers, genotypes, (FEMALE,), ("AAA", "BBB"))

    # Act
    lines = best_pop_text(best).splitlines()

    # Assert
    assert lines[3] == "Family\tMember\tAAA\tBBB\t\tBEST"
    assert lines[5] == "F\t0\t2.000\tN/A\t\tAAA"
    assert lines[7] == "Number of SNPs\t\t2\t0"
    assert lines[8] == "Mean heterozyg\t\t0.500\tN/A"


# ---- `linkdatagen run` ---------------------------------------------------------------


def window_inputs(tmp_path: Path) -> dict[str, Path]:
    """The synthetic family with every site's frequency in the window.

    `ALL` is 0.5 at every site, so the Mendel-error site at index 10 is in the window;
    `OTHER` is 0.45.
    """
    inputs = make_inputs(tmp_path)
    sites = site_table().with_columns(
        pl.lit(0.5).alias("ALL"), pl.lit(0.45).alias("OTHER")
    )
    write_annotation(
        inputs["annot"],
        build_annotation(sites, genetic_map()),
        BuildInfo("GRCh38", "test", "test", "test", "test"),
    )
    return inputs


def pop_config(inputs: dict[str, Path], **options: object) -> RunConfig:
    return RunConfig(
        ped=inputs["ped"],
        vcfs=(inputs["vcf"],),
        annotation=inputs["annot"],
        pop="ALL",
        sex_check=SexCheckPolicy.OFF,
        relatedness_check=RelatednessCheckPolicy.OFF,
        **options,  # ty: ignore[invalid-argument-type]
    )


@pytest.mark.divergence(2)
def test_pop_het_test_does_not_restrict_the_other_outputs(tmp_path: Path) -> None:
    # Arrange: the default annotation has frequencies from 0.2 to 0.5, so only the
    # last third of the markers are in the window.
    inputs = make_inputs(tmp_path)
    plain = inputs["out"].with_name("plain")
    baseline = CliRunner().invoke(app, run_args(inputs, "--out", str(plain)))
    assert baseline.exit_code == 0, baseline.output

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--pop-het-test", "summary"))

    # Assert
    assert result.exit_code == 0, result.output
    out = inputs["out"]
    for name in ("orderedSNPs.txt", "selectedSNPs.txt", "MendelErrors.txt"):
        assert (out / name).read_bytes() == (plain / name).read_bytes(), name
    ordered = (out / "orderedSNPs.txt").read_text().splitlines()
    assert len(ordered) > AUTOSOMAL // 2
    assert (out / "popHetTest.txt").exists()
    assert not (plain / "popHetTest.txt").exists()


@pytest.mark.divergence(2)
def test_pop_het_test_counts_markers_that_a_mendel_action_removes(
    tmp_path: Path,
) -> None:
    # Arrange: site 10 has a Mendelian error and is in the window.
    inputs = window_inputs(tmp_path)

    # Act
    result = run_pipeline(
        pop_config(
            inputs, pop_het_test=PopHetMode.SUMMARY, mendel=MendelAction.REMOVE_SNPS
        )
    )

    # Assert
    assert result.pop_het is not None
    assert result.pop_het.autosome is not None
    assert result.pop_het.autosome.snps == AUTOSOMAL
    assert result.pop_het.genome.snps == AUTOSOMAL + X_SITES
    assert result.after_mendel == AUTOSOMAL + X_SITES - 1


@pytest.mark.divergence(14)
@pytest.mark.parametrize("action", [MendelAction.REMOVE_SNPS, MendelAction.REMOVE_GPF])
def test_best_pop_test_does_not_see_what_the_mendel_action_changes(
    tmp_path: Path, action: MendelAction
) -> None:
    # Arrange: removeGPF sets the genotypes of the Mendel-error site missing.
    inputs = window_inputs(tmp_path)
    kept = run_pipeline(
        pop_config(inputs, best_pop_test=True, mendel=MendelAction.KEEP)
    )

    # Act
    acted = run_pipeline(pop_config(inputs, best_pop_test=True, mendel=action))

    # Assert
    assert acted.best_pop is not None
    assert kept.best_pop is not None
    assert acted.best_pop.populations == ("ALL", "OTHER")
    for ours, theirs in zip(acted.best_pop.tests, kept.best_pop.tests, strict=True):
        assert ours is not None
        assert theirs is not None
        assert ours.autosome_chi2() == theirs.autosome_chi2()
        assert ours.genome.tallies == theirs.genome.tallies
    wiped = (
        acted.genotypes.calls.shape[0] != kept.genotypes.calls.shape[0]
        or (acted.genotypes.calls != kept.genotypes.calls).any()
    )
    assert wiped


@pytest.mark.divergence(51)
def test_best_pop_test_runs_with_the_other_options(tmp_path: Path) -> None:
    # Arrange
    inputs = window_inputs(tmp_path)

    # Act
    result = CliRunner().invoke(
        app,
        run_args(
            inputs, "--best-pop-test", "--pop-het-test", "per-chr", "--prog", "merlin"
        ),
    )

    # Assert
    assert result.exit_code == 0, result.output
    out = inputs["out"]
    assert (out / "bestPopTest.txt").exists()
    assert (out / "popHetTest.txt").exists()
    assert (out / "popHetTestDetails.txt").exists()
    assert (out / "merlin" / "merlin_1_fam.ped").exists()
    assert (out / "selectedSNPs.txt").exists()


@pytest.mark.divergence(52)
def test_sex_with_no_recorded_value_is_spelled_unknown_in_the_summary(
    tmp_path: Path,
) -> None:
    # Arrange: an individual whose pedigree sex is 0.
    inputs = window_inputs(tmp_path)
    inputs["ped"].write_text(
        "F P1 0 0 1 1\nF P2 0 0 2 1\nF C1 P1 P2 0 2\nF C2 P1 P2 2 2\n"
    )

    # Act
    result = CliRunner().invoke(
        app, run_args(inputs, "--pop-het-test", "summary", "--sex-check", "off")
    )

    # Assert
    assert result.exit_code == 0, result.output
    rows = (inputs["out"] / "popHetTest.txt").read_text().splitlines()[1:]
    assert [r.split("\t")[2] for r in rows] == ["Male", "Female", "Unknown", "Female"]


@pytest.mark.parametrize(
    ("mode", "details"),
    [
        ("summary", False),
        ("verbose", True),
        ("per-chr", True),
        ("per-chr-verbose", True),
    ],
)
def test_pop_het_test_writes_the_details_table_for_every_mode_but_summary(
    tmp_path: Path, mode: str, details: bool
) -> None:
    # Arrange
    inputs = window_inputs(tmp_path)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--pop-het-test", mode))

    # Assert
    assert result.exit_code == 0, result.output
    out = inputs["out"]
    assert (out / "popHetTest.txt").exists()
    assert (out / "popHetTestDetails.txt").exists() is details
    assert not (out / "bestPopTest.txt").exists()


def test_run_writes_no_population_test_table_unless_asked(tmp_path: Path) -> None:
    # Arrange
    inputs = window_inputs(tmp_path)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    names = {p.name for p in inputs["out"].iterdir()}
    assert not names & {"popHetTest.txt", "popHetTestDetails.txt", "bestPopTest.txt"}


def test_pop_het_test_stops_when_no_marker_is_in_the_window(tmp_path: Path) -> None:
    # Arrange: the default annotation's frequencies are 0.2 to 0.5, so use a population
    # with frequencies outside the window.
    inputs = window_inputs(tmp_path)
    sites = site_table().with_columns(pl.lit(0.1).alias("ALL"))
    write_annotation(
        inputs["annot"],
        build_annotation(sites, genetic_map()),
        BuildInfo("GRCh38", "test", "test", "test", "test"),
    )

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--pop-het-test", "summary"))

    # Assert
    assert result.exit_code != 0
    assert "from 0.4 to 0.6" in str(result.exception)


def test_individual_keeps_its_genotype_column() -> None:
    # Arrange
    sex, column = "Male", 3

    # Act
    person = Individual("F", "1", sex, column)

    # Assert
    assert person.male
    assert person.column == 3


@pytest.mark.divergence(53)
@pytest.mark.parametrize("mode", [PopHetMode.VERBOSE, PopHetMode.PER_CHR])
def test_details_table_starts_a_line_for_the_genome_rule_without_autosomal_markers(
    mode: PopHetMode,
) -> None:
    # Arrange: two X markers at p = 0.5 and no autosomal marker.
    markers = small_markers(["X", "X"], {"CEU": [0.5, 0.5]})
    genotypes = small_genotypes([[1], [1]])
    test = pop_het_test(markers, genotypes, (FEMALE,), "CEU")
    assert test is not None
    assert test.autosome is None

    # Act
    lines = pop_het_details(test, mode, {"X"}).splitlines()

    # Assert: every dashed rule is a line of its own.
    rules = [line for line in lines if "-------" in line]
    assert len(rules) >= 2
    assert all(set(line.replace("\t", "")) == {"-"} for line in rules)


@pytest.mark.divergence(54)
def test_best_population_is_not_available_when_no_population_has_a_value() -> None:
    # Arrange: every frequency is outside the window, so no population has a test.
    markers = small_markers(["1"] * 2, {"AAA": [0.1] * 2, "BBB": [0.9] * 2})
    genotypes = small_genotypes([[1], [1]])
    best = best_pop_test(markers, genotypes, (FEMALE,), ("AAA", "BBB"))

    # Act
    text = best_pop_text(best)

    # Assert
    assert best.best(0) == "N/A"
    assert "F\t0\tN/A\tN/A\t\tN/A" in text.splitlines()


@pytest.mark.divergence(59)
def test_a_male_with_no_autosomal_marker_has_no_genome_or_autosome_chi_square() -> None:
    # Arrange: two X markers at p = 0.5 and a male with an AA and a BB call.
    markers = small_markers(["X", "X"], {"CEU": [0.5, 0.5]})
    genotypes = small_genotypes([[0], [2]])
    male = dataclasses.replace(MALE, column=0)

    # Act
    test = pop_het_test(markers, genotypes, (male,), "CEU")

    # Assert: the X row has a value, the genome has none (no expected het count).
    assert test is not None
    assert test.autosome is None
    assert test.autosome_chi2() == (None,)
    assert test.genome.tallies[0].chi2 is None
    assert test.chromosomes[-1].tallies[0].chi2 is not None


@pytest.mark.divergence(60)
def test_a_female_with_no_autosomal_marker_has_no_autosome_chi_square() -> None:
    # Arrange: two X markers in the window and no autosomal one.
    markers = small_markers(["X", "X"], {"CEU": [0.5, 0.5]})
    genotypes = small_genotypes([[0], [1]])

    # Act
    test = pop_het_test(markers, genotypes, (FEMALE,), "CEU")

    # Assert: r997 prints 0.000 here.
    assert test is not None
    assert test.autosome_chi2() == (None,)


@pytest.mark.divergence(60)
def test_an_individual_with_no_call_in_the_window_has_no_chi_square() -> None:
    # Arrange: the second individual has no call at the window markers.
    markers = small_markers(["1"] * 2, {"CEU": [0.5, 0.5]})
    genotypes = small_genotypes([[0, MISSING], [1, MISSING]])
    people = (FEMALE, dataclasses.replace(FEMALE, column=1))

    # Act
    test = pop_het_test(markers, genotypes, people, "CEU")

    # Assert: r997 divides by zero here.
    assert test is not None
    assert test.autosome_chi2()[1] is None
    assert test.genome.tallies[1].chi2 is None


@pytest.mark.divergence(54)
def test_best_population_skips_a_population_with_no_value_unlike_r997() -> None:
    # Arrange: the first population has no marker in the window, the second has.
    markers = small_markers(["1"] * 2, {"AAA": [0.1] * 2, "BBB": [0.5] * 2})
    genotypes = small_genotypes([[0], [2]])
    best = best_pop_test(markers, genotypes, (FEMALE,), ("AAA", "BBB"))

    # Act
    name = best.best(0)

    # Assert: r997 would name AAA, the first population.
    assert name == "BBB"


@pytest.mark.divergence(57)
def test_a_males_heterozygous_x_calls_do_not_change_his_autosomal_chi_square() -> None:
    # Arrange: four autosomal markers and two X markers, all at p = 0.5. In r997
    # the male's two heterozygous X calls would be taken off his autosomal count of
    # heterozygotes (2 less 2 leaves 0 against 2 expected), so his autosomal
    # chi-square would be 2.0 rather than 0.
    markers = small_markers(["1"] * 4 + ["X"] * 2, {"CEU": [0.5] * 6})
    male = dataclasses.replace(MALE, column=0)
    het_x = small_genotypes([[0], [1], [1], [2], [1], [1]])
    hom_x = small_genotypes([[0], [1], [1], [2], [0], [2]])

    # Act
    with_het = pop_het_test(markers, het_x, (male,), "CEU")
    without = pop_het_test(markers, hom_x, (male,), "CEU")

    # Assert
    assert with_het is not None and without is not None
    assert with_het.autosome_chi2() == pytest.approx((0.0,))
    assert without.autosome_chi2() == pytest.approx((0.0,))
    x_row = with_het.chromosomes[-1].tallies[0]
    assert (x_row.geno, x_row.miss, x_row.het) == (0, 2, 0)


def test_population_tests_note_names_an_individual_with_low_coverage() -> None:
    # Arrange: ten autosomal sites. Two founders are called at every site and a
    # child at three of them.
    markers = small_markers(["1"] * 10, {"CEU": [0.5] * 10})
    rows = [[0, 1, 0]] * 3 + [[0, 1, MISSING]] * 7
    genotypes = small_genotypes(rows)
    people = (
        individual("F", "P1", "1", 0),
        individual("F", "P2", "2", 1),
        individual("F", "C1", "1", 2),
    )
    asked = RunConfig(
        ped=Path("x"),
        vcfs=(),
        annotation=Path("x"),
        pop="CEU",
        pop_het_test=PopHetMode.SUMMARY,
    )

    # Act
    note = population_test_note(markers, genotypes, people, 10, asked)
    plain = population_test_note(
        markers, genotypes, people, 10, dataclasses.replace(asked, pop_het_test=None)
    )

    # Assert: the founders are fine, so only the child is named.
    assert note is not None
    assert note.text == "low call coverage (0.30 in F C1)"
    assert note.individuals == 1
    assert plain is None


def test_population_tests_note_is_empty_when_every_individual_is_covered() -> None:
    # Arrange
    markers = small_markers(["1"] * 4, {"CEU": [0.5] * 4})
    genotypes = small_genotypes([[0, 1]] * 4)
    people = (individual("F", "P1", "1", 0), individual("F", "P2", "2", 1))
    asked = RunConfig(
        ped=Path("x"),
        vcfs=(),
        annotation=Path("x"),
        pop="CEU",
        best_pop_test=True,
    )

    # Act
    note = population_test_note(markers, genotypes, people, 4, asked)

    # Assert
    assert note is None


def test_population_tests_note_measures_x_sites_when_there_is_no_autosome() -> None:
    # Arrange: ten X sites, a founder called at all of them and a child at two.
    markers = small_markers(["X"] * 10, {"CEU": [0.5] * 10})
    rows = [[0, 1]] * 2 + [[0, MISSING]] * 8
    genotypes = small_genotypes(rows)
    people = (individual("F", "P1", "1", 0), individual("F", "C1", "1", 1))
    asked = RunConfig(
        ped=Path("x"),
        vcfs=(),
        annotation=Path("x"),
        pop="CEU",
        pop_het_test=PopHetMode.SUMMARY,
    )

    # Act
    note = population_test_note(markers, genotypes, people, 10, asked, autosomal=False)

    # Assert
    assert note is not None
    assert note.text == "low call coverage (0.20 in F C1)"
    assert note.individuals == 1


def test_population_tests_note_is_empty_without_autosomal_sites(
    tmp_path: Path,
) -> None:
    # Arrange: only X is tested, so there is no autosomal site to cover.
    inputs = window_inputs(tmp_path)

    # Act
    result = CliRunner().invoke(
        app, run_args(inputs, "--regions", "X", "--pop-het-test", "summary")
    )

    # Assert
    assert result.exit_code == 0, result.output
    assert "not reliable" not in result.output
    summary = json.loads((inputs["out"] / "run.json").read_text())
    assert summary["population_test_note"] is None


def test_population_test_warning_names_a_variant_only_vcf_for_vcf_runs() -> None:
    # Arrange
    note = "low call coverage (0.30 in F C1; 0.35 in F C2)"

    # Act
    text = population_test_warning(note, 2, True, 3)

    # Assert
    assert note in text
    assert "variant-only VCF" in text


def test_population_test_warning_blames_a_poor_sample_when_few_are_named() -> None:
    # Arrange: one of ten individuals is below the threshold.
    note = "low call coverage (0.30 in F C1)"

    # Act
    text = population_test_warning(note, 1, True, 10)

    # Assert
    assert "VCF" not in text


def test_population_test_warning_does_not_blame_a_vcf_for_finalreport_runs() -> None:
    # Arrange
    note = "low call coverage (0.30 in F C1)"

    # Act
    text = population_test_warning(note, 1, False)

    # Assert
    assert note in text
    assert "VCF" not in text


def test_no_marker_in_the_window_stops_the_run_before_the_genotypes_are_read(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange: no site has a frequency in the window, and reading fails if reached.
    inputs = make_inputs(tmp_path)
    sites = site_table().with_columns(pl.lit(0.1).alias("ALL"))
    write_annotation(
        inputs["annot"],
        build_annotation(sites, genetic_map()),
        BuildInfo("GRCh38", "test", "test", "test", "test"),
    )

    def unreachable(*args: object, **kwargs: object) -> None:
        raise AssertionError("the genotypes were read")

    monkeypatch.setattr("pylinkdatagen.run.pipeline.read_genotypes", unreachable)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--pop-het-test", "summary"))

    # Assert
    assert result.exit_code != 0
    assert "from 0.4 to 0.6" in str(result.exception) + result.output


def test_run_json_records_the_population_tests_asked_for(tmp_path: Path) -> None:
    # Arrange
    inputs = window_inputs(tmp_path)

    # Act
    result = CliRunner().invoke(
        app, run_args(inputs, "--pop-het-test", "per-chr", "--best-pop-test")
    )

    # Assert
    assert result.exit_code == 0, result.output
    summary = json.loads((inputs["out"] / "run.json").read_text())
    assert summary["pop_het_test"] == "per-chr"
    assert summary["best_pop_test"] is True


@pytest.mark.divergence(56)
def test_best_pop_test_tests_each_population_on_the_markers_of_the_pop_population(
    tmp_path: Path,
) -> None:
    # Arrange: the --pop population has no frequency at the first ten sites, where
    # `OTHER` is in the window, so a run on `OTHER` has ten more markers to test.
    inputs = window_inputs(tmp_path)
    sites = site_table().with_columns(
        pl.when(pl.int_range(pl.len()) < 10).then(None).otherwise(0.5).alias("ALL"),
        pl.lit(0.45).alias("OTHER"),
    )
    write_annotation(
        inputs["annot"],
        build_annotation(sites, genetic_map()),
        BuildInfo("GRCh38", "test", "test", "test", "test"),
    )
    other = inputs["out"].with_name("other")

    # Act
    first = CliRunner().invoke(app, run_args(inputs, "--best-pop-test"))
    second = CliRunner().invoke(
        app, run_args(inputs, "--best-pop-test", "--pop", "OTHER", "--out", str(other))
    )

    # Assert: "Number of SNPs", then the counts of ALL and OTHER.
    assert first.exit_code == 0, first.output
    assert second.exit_code == 0, second.output

    def other_count(out: Path) -> int:
        lines = (out / "bestPopTest.txt").read_text().splitlines()
        row = next(line for line in lines if line.startswith("Number of SNPs"))
        return int(row.split("\t")[-1])

    assert other_count(inputs["out"]) < other_count(other)


def test_run_removes_population_test_tables_left_by_an_earlier_run(
    tmp_path: Path,
) -> None:
    # Arrange: a first run that writes every population-test table.
    inputs = window_inputs(tmp_path)
    first = CliRunner().invoke(
        app, run_args(inputs, "--pop-het-test", "verbose", "--best-pop-test")
    )
    assert first.exit_code == 0, first.output
    out = inputs["out"]
    assert (out / "popHetTestDetails.txt").exists()

    # Act: a second run in the same folder, asking for the summary only.
    second = CliRunner().invoke(app, run_args(inputs, "--pop-het-test", "summary"))

    # Assert
    assert second.exit_code == 0, second.output
    assert (out / "popHetTest.txt").exists()
    assert not (out / "popHetTestDetails.txt").exists()
    assert not (out / "bestPopTest.txt").exists()
