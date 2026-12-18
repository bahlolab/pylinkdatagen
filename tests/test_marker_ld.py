"""scripts/marker_ld.py: selection, samples, adjacent r-squared and summaries.

Inputs are tiny and made in each test: an annotation, a sample table and a VCF.
"""

import gzip
from collections.abc import Sequence
from pathlib import Path

import marker_ld as ml
import numpy as np
import polars as pl
import pytest


def write_annotation(path: Path, rows: list[tuple[int, float, float]]) -> None:
    """A version-2 annotation on chromosome 1 with one population, `EUR`."""
    header = (
        "##linkdatagen_annotation=2\n##build=GRCh38\n##populations=EUR\n"
        "#chrom\tpos\tid\tref\talt\tallele_a\tallele_b\tcm\tEUR\n"
    )
    body = "".join(
        f"1\t{pos}\trs{pos}\tA\tG\tA\tG\t{cm}\t{freq}\n" for pos, cm, freq in rows
    )
    with gzip.open(path, "wt") as out:
        out.write(header + body)


def write_vcf(
    path: Path, samples: list[str], records: list[tuple[int, list[str]]]
) -> None:
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=1000000>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "\t".join(
            [
                "#CHROM",
                "POS",
                "ID",
                "REF",
                "ALT",
                "QUAL",
                "FILTER",
                "INFO",
                "FORMAT",
                *samples,
            ]
        ),
    ]
    for pos, gts in records:
        fixed = ["chr1", str(pos), ".", "A", "G", "50", "PASS", ".", "GT"]
        lines.append("\t".join([*fixed, *gts]))
    path.write_text("\n".join(lines) + "\n")


def test_perfect_ld_gives_one() -> None:
    # Arrange
    base = np.array([0, 1, 2, 0, 1, 2, 0, 1, 2, 1], dtype=float)
    dosage = np.stack([base, 2 - base])

    # Act
    r2 = ml.adjacent_r2(dosage)

    # Assert
    assert r2[0] == pytest.approx(1.0)


def test_independent_markers_give_a_low_r2() -> None:
    # Arrange
    base = np.array([0, 1, 2, 0, 1, 2, 0, 1, 2, 1], dtype=float)
    independent = np.array([0, 0, 0, 1, 1, 1, 2, 2, 2, 0], dtype=float)
    dosage = np.stack([base, independent])

    # Act
    r2 = ml.adjacent_r2(dosage)

    # Assert
    assert r2[0] < 0.1


def test_monomorphic_marker_has_undefined_r2() -> None:
    # Arrange
    varying = np.array([0, 1, 2, 1, 0], dtype=float)
    dosage = np.stack([varying, np.zeros(5), varying])

    # Act
    r2 = ml.adjacent_r2(dosage)

    # Assert
    assert np.isnan(r2).all()


def test_missing_calls_are_left_out_pairwise() -> None:
    # Arrange
    first = np.array([0, 1, 2, 0, np.nan, 2])
    second = np.array([2, 1, 0, 2, 0, np.nan])

    # Act
    r2 = ml.adjacent_r2(np.stack([first, second]))

    # Assert
    assert r2[0] == pytest.approx(1.0)


def test_too_few_shared_samples_is_undefined() -> None:
    # Arrange
    first = np.array([0, 1, np.nan, np.nan])
    second = np.array([0, 1, 1, 2])

    # Act
    r2 = ml.adjacent_r2(np.stack([first, second]))

    # Assert
    assert np.isnan(r2[0])


def sample_table(tmp_path: Path) -> pl.DataFrame:
    path = tmp_path / "samples.txt"
    path.write_text(
        "FamilyID SampleID FatherID MotherID Sex Population Superpopulation\n"
        "f1 A1 0 0 1 GBR EUR\n"
        "f2 A2 0 0 2 GBR EUR\n"
        "f3 A3 0 0 2 GBR EUR\n"
        "f4 B1 0 0 2 YRI AFR\n"
    )
    return ml.read_sample_table(path)


def test_unrelated_samples_are_those_of_the_population_on_the_list(
    tmp_path: Path,
) -> None:
    # Arrange
    samples = sample_table(tmp_path)

    # Act
    chosen = ml.unrelated_samples(samples, "GBR", {"A1", "A2", "B1"})

    # Assert
    assert chosen == ["A1", "A2"]


def test_x_chromosome_samples_are_females_only(tmp_path: Path) -> None:
    # Arrange
    samples = sample_table(tmp_path)

    # Act
    females = ml.unrelated_samples(
        samples, "EUR", {"A1", "A2", "B1"}, females_only=True
    )

    # Assert
    assert females == ["A2"]


def test_select_matches_the_package_selection(tmp_path: Path) -> None:
    # Arrange: marker 200 is the most heterozygous but lies within 0.15 cM of the start
    annotation = tmp_path / "annot.tsv.gz"
    write_annotation(
        annotation,
        [
            (100, 0.05, 0.1),
            (200, 0.10, 0.5),
            (300, 0.20, 0.3),
            (400, 0.35, 0.2),
            (500, 0.45, 0.45),
            (600, 0.55, 0.05),
        ],
    )
    out = tmp_path / "selected"

    # Act
    result = ml.write_selection(annotation, ["EUR", "FIN"], out)
    chosen = pl.read_csv(out / "default" / "EUR.tsv", separator="\t")

    # Assert
    assert result == {"held": ["EUR"], "missing": ["FIN"]}
    assert chosen["pos"].to_list() == [300, 500]
    assert set(ml.SETTINGS) == {p.name for p in out.iterdir() if p.is_dir()}
    assert (out / "sites.tsv").exists()


def test_pairs_from_a_vcf_flag_the_pair_in_perfect_ld(tmp_path: Path) -> None:
    # Arrange: markers 100 and 200 are copies, 300 is independent of both
    samples = [f"S{i}" for i in range(8)]
    one = ["0|0", "0|1", "1|1", "0|0", "0|1", "1|1", "0|0", "0|1"]
    two = ["1|1", "0|1", "0|0", "1|1", "0|1", "0|0", "1|1", "0|1"]
    three = ["0|0", "0|0", "0|1", "0|1", "1|1", "1|1", "0|0", "0|1"]
    vcf = tmp_path / "chr1.vcf"
    write_vcf(vcf, samples, [(100, one), (200, two), (300, three)])
    selected = pl.DataFrame(
        {
            "chrom": ["1", "1", "1", "1"],
            "pos": [100, 200, 300, 400],
            "ref": ["A"] * 4,
            "alt": ["G"] * 4,
            "cm": [0.1, 0.4, 0.7, 1.0],
        }
    )
    keys = {(p, "A", "G") for p in (100, 200, 300, 400)}

    # Act
    dosages = ml.read_dosages(str(vcf), samples, keys)
    pairs, missing = ml.chromosome_pairs(selected, dosages)

    # Assert
    assert missing == 1
    assert pairs["pos1"].to_list() == [100, 200, 300]
    assert pairs["r2"][0] == pytest.approx(1.0)
    assert pairs["r2"][1] < 0.5
    assert pairs["r2"].is_nan()[2]


def pair_frame(r2: list[float | None], null: list[float | None]) -> pl.DataFrame:
    n = len(r2)
    return pl.DataFrame(
        {
            "chrom": ["1"] * n,
            "pos1": list(range(1, n + 1)),
            "pos2": list(range(2, n + 2)),
            "cm1": [0.1 * i for i in range(n)],
            "cm2": [0.1 * (i + 1) for i in range(n)],
            "r2": r2,
            "r2_null": null,
        },
        schema=ml.PAIR_SCHEMA,
    )


def tag_summary(summary: pl.DataFrame, pop: str = "EUR") -> pl.DataFrame:
    return summary.with_columns(
        setting=pl.lit("default"),
        pop=pl.lit(pop),
        eval_pop=pl.lit(pop),
        n_samples=pl.lit(99),
    )


def test_summary_counts_pairs_and_shares_over_defined_pairs() -> None:
    # Arrange
    pairs = pair_frame([0.0, 0.05, 0.15, 0.6, None], [0.0, 0.0, 0.2, 0.0, None])

    # Act
    summary = ml.summarise_pairs(pairs)
    overall = summary.filter(pl.col("chrom") == "all").row(0, named=True)

    # Assert
    assert overall["n_pairs"] == 5
    assert overall["n_undefined"] == 1
    assert overall["share_gt_0.1"] == pytest.approx(0.5)
    assert overall["share_gt_0.5"] == pytest.approx(0.25)
    assert overall["null_gt_0.1"] == pytest.approx(0.25)
    assert overall["excess_gt_0.1"] == pytest.approx(0.25)


def test_verdicts_fail_on_the_observed_share_and_on_the_excess() -> None:
    # Arrange
    pairs = pair_frame([0.0, 0.05, 0.15, 0.6, None], [0.0, 0.0, 0.2, 0.0, None])
    summary = tag_summary(ml.summarise_pairs(pairs))

    # Act
    graded = ml.verdict(summary)

    # Assert
    assert graded["verdict"].to_list() == ["FAIL"]
    assert graded["verdict_excess"].to_list() == ["FAIL"]


def test_a_pair_file_with_no_defined_value_can_join_the_others() -> None:
    # Arrange
    nothing = pair_frame([None, None], [None, None])
    something = pair_frame([0.0, 0.2], [0.0, 0.0])

    # Act
    summaries = pl.concat(
        [
            tag_summary(ml.summarise_pairs(nothing), "AFR"),
            tag_summary(ml.summarise_pairs(something), "EUR"),
        ],
        how="vertical_relaxed",
    )

    # Assert
    assert summaries.filter(pl.col("chrom") == "all").height == 2


def test_worst_pairs_ignore_undefined_values_whether_null_or_nan() -> None:
    # Arrange
    pairs = pair_frame([0.2, float("nan"), None, 0.4], [None] * 4)

    # Act
    worst = ml.worst_pairs(pairs, 4)

    # Assert
    assert worst["r2"].to_list() == [0.4, 0.2]


def test_worst_runs_do_not_count_nan_as_a_high_value() -> None:
    # Arrange
    nan = float("nan")
    pairs = pair_frame([0.3, nan, 0.4, 0.5, nan], [None] * 5)

    # Act
    runs = ml.worst_runs(pairs)

    # Assert
    assert runs["n_pairs"].to_list() == [2]
    assert runs["start_bp"].to_list() == [3]


def test_worst_runs_report_positions_of_consecutive_hot_pairs() -> None:
    # Arrange
    pairs = pl.DataFrame(
        {
            "chrom": ["1"] * 6,
            "pos1": [10, 20, 30, 40, 50, 60],
            "pos2": [20, 30, 40, 50, 60, 70],
            "cm1": [0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
            "cm2": [0.2, 0.3, 0.4, 0.5, 0.6, 0.7],
            "r2": [0.0, 0.3, 0.9, 0.0, 0.4, 0.0],
        }
    )

    # Act
    runs = ml.worst_runs(pairs)
    worst = ml.worst_pairs(pairs, 1)

    # Assert
    assert runs.row(0, named=True)["start_bp"] == 20
    assert runs.row(0, named=True)["end_bp"] == 40
    assert runs["n_pairs"].to_list() == [2]
    assert worst["r2"].to_list() == [0.9]


def write_index(path: Path) -> None:
    row = "ftp://x/{0}.cram\tmd5\trun\tstudy\tname\tctr\tsub\tdate\tsrs\t{0}\tGBR\n"
    padded = row.replace("\t{0}\tGBR", "\t{0} \tGBR").format("A3")
    path.write_text(
        "##comment\n#ENA_FILE_PATH\tMD5SUM\n" + row.format("A1") * 2 + padded
    )


def test_unrelated_list_reads_stripped_names_from_the_sample_name_column(
    tmp_path: Path,
) -> None:
    # Arrange
    index = tmp_path / "unrelated.index"
    write_index(index)

    # Act
    names = ml.read_unrelated_list(index)

    # Assert
    assert names == {"A1", "A3"}


def test_a_list_that_does_not_total_2504_stops_the_run() -> None:
    # Arrange
    table = pl.DataFrame({"sample": ["A1", "A2"]})

    # Act / Assert
    with pytest.raises(SystemExit, match="expected 2504"):
        ml.check_unrelated_total(table, {"A1", "A3"})


def perfect_pair() -> np.ndarray:
    base = np.random.default_rng(3).integers(0, 3, 400).astype(float)
    return np.stack([base, 2 - base])


def test_permuted_null_is_near_zero_for_perfect_ld() -> None:
    # Arrange
    dosage = perfect_pair()

    # Act
    null = ml.null_r2(dosage, seed=5)

    # Assert
    assert null[0] < 0.05


def test_permuted_null_is_repeatable_with_the_same_seed() -> None:
    # Arrange
    dosage = perfect_pair()

    # Act
    first = ml.null_r2(dosage, seed=5)
    second = ml.null_r2(dosage, seed=5)

    # Assert
    assert first.tolist() == second.tolist()


def report_for_two_markers() -> str:
    rng = np.random.default_rng(1)
    base = rng.integers(0, 3, 60).astype(float)
    selected = pl.DataFrame(
        {"chrom": ["1"] * 3, "pos": [1, 2, 3], "cm": [0.1, 0.4, 0.7]}
    )
    dosage = np.stack([base, 2 - base, rng.integers(0, 3, 60).astype(float)])
    pairs = ml.pair_table(selected, dosage)
    summary = tag_summary(ml.summarise_pairs(pairs), "GBR")
    runs = ml.worst_runs(pairs).with_columns(
        setting=pl.lit("default"), pop=pl.lit("GBR"), eval_pop=pl.lit("GBR")
    )
    return ml.report_text(summary, runs, None)


def test_report_names_the_verdict_columns() -> None:
    # Arrange / Act
    text = report_for_two_markers()

    # Assert
    assert "`verdict_excess`" in text
    assert "adjacent pairs and `n_undefined`" in text


def test_report_marks_a_failing_setting() -> None:
    # Arrange / Act
    text = report_for_two_markers()

    # Assert
    assert "## Setting default: FAIL" in text
    assert "| GBR | GBR | 99 |" in text


def test_a_selected_marker_missing_from_the_genotypes_leaves_a_gap() -> None:
    # Arrange: marker 200 is not in the genotypes, so 100 and 300 must not be paired
    base = np.array([0, 1, 2, 0, 1, 2, 0, 1], dtype=float)
    selected = pl.DataFrame(
        {
            "chrom": ["1"] * 3,
            "pos": [100, 200, 300],
            "ref": ["A"] * 3,
            "alt": ["G"] * 3,
            "cm": [0.1, 0.4, 0.7],
        }
    )
    dosages = {(100, "A", "G"): base, (300, "A", "G"): 2 - base}

    # Act
    pairs, missing = ml.chromosome_pairs(selected, dosages)

    # Assert
    assert missing == 1
    assert pairs["pos1"].to_list() == [100, 200]
    assert pairs["r2"].is_nan().all()


def test_selection_stops_when_the_annotation_has_none_of_the_populations(
    tmp_path: Path,
) -> None:
    # Arrange
    annotation = tmp_path / "annot.tsv.gz"
    write_annotation(annotation, [(100, 0.1, 0.3), (200, 0.5, 0.4)])

    # Act / Assert
    with pytest.raises(SystemExit, match="none of the populations"):
        ml.write_selection(annotation, ["FIN"], tmp_path / "out")


LD_HEADER = "  CHR_A         BP_A            SNP_A  CHR_B         BP_B            SNP_B           R2 \n"


def ld_text(rows: list[tuple[str, int, int, str]]) -> str:
    body = "".join(
        f"{c:>6} {p1:>12} {'chr' + c + ':' + str(p1):>16} {c:>6} {p2:>12} "
        f"{'chr' + c + ':' + str(p2):>16} {r:>12} \n"
        for c, p1, p2, r in rows
    )
    return LD_HEADER + body


def script_pairs(values: Sequence[tuple[int, int, float | None]]) -> pl.DataFrame:
    return pl.DataFrame(
        {
            "chrom": ["1"] * len(values),
            "pos1": [v[0] for v in values],
            "pos2": [v[1] for v in values],
            "r2": [v[2] for v in values],
        },
        schema={
            "chrom": pl.String,
            "pos1": pl.Int64,
            "pos2": pl.Int64,
            "r2": pl.Float64,
        },
    )


def compare(
    tmp_path: Path,
    mine: Sequence[tuple[int, int, float | None]],
    theirs: list[tuple[str, int, int, str]],
) -> dict[str, float | int | None]:
    ld = tmp_path / "chr1.ld"
    ld.write_text(ld_text(theirs))
    return ml.crosscheck_pairs(script_pairs(mine), ml.read_plink_ld(ld))


def test_crosscheck_passes_when_the_values_agree(tmp_path: Path) -> None:
    # Arrange
    mine = [(1, 2, 0.25), (2, 3, 0.5)]
    theirs = [("1", 1, 2, "0.25"), ("1", 2, 3, "0.50003")]

    # Act
    row = compare(tmp_path, mine, theirs)

    # Assert
    assert row["n_both"] == 2
    assert not ml.crosscheck_failed(row)


def test_crosscheck_fails_on_a_difference_above_the_tolerance(tmp_path: Path) -> None:
    # Arrange
    mine = [(1, 2, 0.25), (2, 3, 0.5)]
    theirs = [("1", 1, 2, "0.25"), ("1", 2, 3, "0.51")]

    # Act
    row = compare(tmp_path, mine, theirs)

    # Assert
    assert row["n_over_tolerance"] == 1
    assert row["max_abs_diff"] == pytest.approx(0.01)
    assert ml.crosscheck_failed(row)


def test_crosscheck_fails_when_plink_lacks_a_defined_pair(tmp_path: Path) -> None:
    # Arrange
    mine = [(1, 2, 0.25), (2, 3, 0.5)]
    theirs = [("1", 1, 2, "0.25")]

    # Act
    row = compare(tmp_path, mine, theirs)

    # Assert
    assert row["n_only_script"] == 1
    assert row["n_missing_defined"] == 1
    assert ml.crosscheck_failed(row)


def test_crosscheck_fails_when_the_script_lacks_a_defined_pair(tmp_path: Path) -> None:
    # Arrange
    mine = [(1, 2, 0.25)]
    theirs = [("1", 1, 2, "0.25"), ("1", 2, 3, "0.5")]

    # Act
    row = compare(tmp_path, mine, theirs)

    # Assert
    assert row["n_only_plink"] == 1
    assert ml.crosscheck_failed(row)


def test_crosscheck_accepts_nan_on_both_sides_and_an_undefined_pair_plink_omits(
    tmp_path: Path,
) -> None:
    # Arrange
    mine = [(1, 2, 0.25), (2, 3, None), (3, 4, float("nan"))]
    theirs = [("1", 1, 2, "0.25"), ("1", 2, 3, "nan")]

    # Act
    row = compare(tmp_path, mine, theirs)

    # Assert
    assert row["n_undefined_mismatch"] == 0
    assert not ml.crosscheck_failed(row)


def test_crosscheck_fails_when_only_plink_gives_nan(tmp_path: Path) -> None:
    # Arrange
    mine = [(1, 2, 0.25)]
    theirs = [("1", 1, 2, "nan")]

    # Act
    row = compare(tmp_path, mine, theirs)

    # Assert
    assert row["n_undefined_mismatch"] == 1
    assert ml.crosscheck_failed(row)


def test_plink_table_names_x_as_23_and_strips_a_chr_prefix(tmp_path: Path) -> None:
    # Arrange
    ld = tmp_path / "chrX.ld"
    ld.write_text(ld_text([("23", 5, 9, "0.1"), ("chrX", 9, 12, "0.2")]))

    # Act
    pairs = ml.read_plink_ld(ld)

    # Assert
    assert pairs["chrom"].to_list() == ["X", "X"]


def test_plink_inputs_hold_the_selected_records_and_females_on_x(
    tmp_path: Path,
) -> None:
    # Arrange
    samples = sample_table(tmp_path)
    selected = pl.DataFrame(
        {
            "chrom": ["1", "X"],
            "pos": [100, 5],
            "ref": ["A", "C"],
            "alt": ["G", "T"],
        }
    )
    out = tmp_path / "plink"

    # Act
    chroms = ml.write_plink_inputs(selected, samples, {"A1", "A2"}, "GBR", out)

    # Assert
    assert chroms == ["1", "X"]
    assert (out / "chr1.ids.txt").read_text() == "chr1:100:A:G\n"
    assert (out / "chrX.samples.txt").read_text() == "A2\n"
    assert (out / "chrX.sex.txt").read_text() == "A2 A2 2\n"


def test_crosscheck_command_writes_a_table_and_exits_1_on_a_difference(
    tmp_path: Path,
) -> None:
    # Arrange
    pairs_dir = tmp_path / "r2" / "default"
    pairs_dir.mkdir(parents=True)
    pair_frame([0.25, 0.5], [None, None]).write_csv(
        pairs_dir / "EUR.pairs.tsv", separator="\t"
    )
    plink = tmp_path / "plink" / "EUR"
    plink.mkdir(parents=True)
    (plink / "chr1.ld").write_text(ld_text([("1", 1, 2, "0.25"), ("1", 2, 3, "0.9")]))
    out = tmp_path / "report" / "crosscheck.tsv"

    # Act
    with pytest.raises(SystemExit) as stopped:
        ml.main(
            [
                "crosscheck",
                "--pairs-dir",
                str(tmp_path / "r2"),
                "--plink-dir",
                str(tmp_path / "plink"),
                "--out",
                str(out),
            ]
        )
    table = ml.read_summary_file(out.parent, "crosscheck.tsv")

    # Assert
    assert stopped.value.code == 1
    assert table["status"].to_list() == ["FAIL"]
    assert "Cross-check with PLINK" in ml.report_text(
        tag_summary(ml.summarise_pairs(pair_frame([0.2], [0.0]))),
        tag_summary(ml.worst_runs(pair_frame([0.2], [0.0]))),
        None,
        table,
    )


def test_larger_evaluation_is_skipped_when_its_population_was_not_selected(
    capsys: pytest.CaptureFixture[str],
) -> None:
    # Arrange
    held = ["CEU", "GBR"]

    # Act
    chosen = ml.evaluation_populations("CEU", held)

    # Assert
    assert chosen == ["CEU"]
    assert "no larger-sample evaluation" in capsys.readouterr().out


def test_larger_evaluation_is_kept_when_its_population_was_selected() -> None:
    # Arrange / Act
    chosen = ml.evaluation_populations("CEU", ["CEU", "EUR"])

    # Assert
    assert chosen == ["CEU", "EUR"]


def test_crosscheck_ignores_a_plink_pair_that_spans_a_missing_marker(
    tmp_path: Path,
) -> None:
    # Arrange: the script leaves marker 2 as a gap (NaN pairs), PLINK pairs 1 with 3
    mine = [(1, 2, float("nan")), (2, 3, float("nan")), (3, 4, 0.4)]
    theirs = [("1", 1, 3, "0.3"), ("1", 3, 4, "0.4")]

    # Act
    row = compare(tmp_path, mine, theirs)

    # Assert
    assert row["n_plink_spanning"] == 1
    assert row["n_only_plink"] == 0
    assert not ml.crosscheck_failed(row)


def write_default_pairs(root: Path, pop: str) -> None:
    folder = root / "r2" / "default"
    folder.mkdir(parents=True, exist_ok=True)
    pair_frame([0.25], [None]).write_csv(folder / f"{pop}.pairs.tsv", separator="\t")


def test_crosscheck_fails_when_a_population_has_no_plink_folder(tmp_path: Path) -> None:
    # Arrange
    write_default_pairs(tmp_path, "EUR")
    write_default_pairs(tmp_path, "AFR")
    folder = tmp_path / "plink" / "EUR"
    folder.mkdir(parents=True)
    (folder / "chr1.ld").write_text(ld_text([("1", 1, 2, "0.25")]))
    arguments = [
        "crosscheck",
        "--pairs-dir",
        str(tmp_path / "r2"),
        "--plink-dir",
        str(tmp_path / "plink"),
        "--out",
        str(tmp_path / "crosscheck.tsv"),
    ]

    # Act / Assert
    with pytest.raises(SystemExit, match="AFR"):
        ml.main(arguments)


def test_summarise_removes_an_old_crosscheck_table(tmp_path: Path) -> None:
    # Arrange
    write_default_pairs(tmp_path, "EUR")
    (tmp_path / "r2" / "EUR.coverage.tsv").write_text(
        "setting\teval_pop\tchrom\tn_samples\tn_selected\tn_missing\tpop\n"
        "default\tEUR\t1\t10\t2\t0\tEUR\n"
    )
    out = tmp_path / "report"
    out.mkdir()
    (out / "crosscheck.tsv").write_text("old\n")

    # Act
    ml.main(["summarise", "--pairs-dir", str(tmp_path / "r2"), "--out", str(out)])

    # Assert
    assert not (out / "crosscheck.tsv").exists()
    assert (out / "summary.tsv").exists()


def test_longest_runs_table_keeps_cm_decimals_and_whole_positions() -> None:
    # Arrange
    runs = pl.DataFrame(
        {
            "start_bp": [123456789],
            "end_cm": [123.456],
            "max_r2": [0.123456],
        }
    )

    # Act
    text = ml.markdown_table(runs)

    # Assert
    assert "| 123456789 | 123.46 | 0.123 |" in text
