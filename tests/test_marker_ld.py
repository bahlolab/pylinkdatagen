"""scripts/marker_ld.py: selection, samples, adjacent r-squared and summaries.

Inputs are tiny and made in each test: an annotation, a sample table and a VCF.
"""

import gzip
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


def test_perfect_ld_gives_one_and_independent_markers_give_zero() -> None:
    # Arrange
    base = np.array([0, 1, 2, 0, 1, 2, 0, 1, 2, 1], dtype=float)
    perfect = 2 - base
    independent = np.array([0, 0, 0, 1, 1, 1, 2, 2, 2, 0], dtype=float)
    dosage = np.stack([base, perfect, independent])

    # Act
    r2 = ml.adjacent_r2(dosage)

    # Assert
    assert r2[0] == pytest.approx(1.0)
    assert r2[1] < 0.1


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


def test_unrelated_samples_of_a_population_and_females_on_x(tmp_path: Path) -> None:
    # Arrange
    table = tmp_path / "samples.txt"
    table.write_text(
        "FamilyID SampleID FatherID MotherID Sex Population Superpopulation\n"
        "f1 A1 0 0 1 GBR EUR\n"
        "f2 A2 0 0 2 GBR EUR\n"
        "f3 A3 0 0 2 GBR EUR\n"
        "f4 B1 0 0 2 YRI AFR\n"
    )
    samples = ml.read_sample_table(table)

    # Act
    listed = {"A1", "A2", "B1"}
    both = ml.unrelated_samples(samples, "GBR", listed)
    females = ml.unrelated_samples(samples, "EUR", listed, females_only=True)

    # Assert
    assert both == ["A1", "A2"]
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
    assert pairs["pos1"].to_list() == [100, 200]
    assert pairs["r2"][0] == pytest.approx(1.0)
    assert pairs["r2"][1] < 0.5


def test_summary_counts_shares_and_verdict() -> None:
    # Arrange
    r2 = [0.0, 0.05, 0.15, 0.6, None]
    pairs = pl.DataFrame(
        {
            "chrom": ["1"] * 5,
            "pos1": [1, 2, 3, 4, 5],
            "pos2": [2, 3, 4, 5, 6],
            "cm1": [0.0, 0.1, 0.2, 0.3, 0.4],
            "cm2": [0.1, 0.2, 0.3, 0.4, 0.5],
            "r2": r2,
            "r2_null": [0.0, 0.0, 0.2, 0.0, None],
        }
    )

    # Act
    summary = ml.summarise_pairs(pairs).with_columns(
        setting=pl.lit("default"),
        pop=pl.lit("EUR"),
        eval_pop=pl.lit("EUR"),
        n_samples=pl.lit(99),
    )
    overall = summary.filter(pl.col("chrom") == "all").row(0, named=True)
    graded = ml.verdict(summary)

    # Assert
    assert overall["n_pairs"] == 5
    assert overall["n_undefined"] == 1
    assert overall["share_gt_0.1"] == pytest.approx(0.5)
    assert overall["share_gt_0.5"] == pytest.approx(0.25)
    assert graded["verdict"].to_list() == ["FAIL"]
    assert overall["null_gt_0.1"] == pytest.approx(0.25)
    assert overall["excess_gt_0.1"] == pytest.approx(0.25)
    assert graded["verdict_excess"].to_list() == ["FAIL"]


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


def test_unrelated_list_reads_the_sample_name_column_and_checks_the_total(
    tmp_path: Path,
) -> None:
    # Arrange
    index = tmp_path / "unrelated.index"
    row = "ftp://x/{0}.cram\tmd5\trun\tstudy\tname\tctr\tsub\tdate\tsrs\t{0}\tGBR\n"
    padded = row.replace("\t{0}\tGBR", "\t{0} \tGBR").format("A3")
    index.write_text(
        "##comment\n#ENA_FILE_PATH\tMD5SUM\n" + row.format("A1") * 2 + padded
    )
    table = pl.DataFrame({"sample": ["A1", "A2"]})

    # Act
    names = ml.read_unrelated_list(index)

    # Assert
    assert names == {"A1", "A3"}
    with pytest.raises(SystemExit, match="expected 2504"):
        ml.check_unrelated_total(table, names)


def test_permuted_null_is_near_zero_for_perfect_ld_and_repeatable() -> None:
    # Arrange
    rng = np.random.default_rng(3)
    base = rng.integers(0, 3, 400).astype(float)
    dosage = np.stack([base, 2 - base])

    # Act
    observed = ml.adjacent_r2(dosage)
    null = ml.null_r2(dosage, seed=5)
    again = ml.null_r2(dosage, seed=5)

    # Assert
    assert observed[0] == pytest.approx(1.0)
    assert null[0] < 0.05
    assert null.tolist() == again.tolist()


def test_report_names_the_columns_and_both_verdicts(tmp_path: Path) -> None:
    # Arrange
    rng = np.random.default_rng(1)
    base = rng.integers(0, 3, 60).astype(float)
    selected = pl.DataFrame(
        {
            "chrom": ["1"] * 3,
            "pos": [1, 2, 3],
            "cm": [0.1, 0.4, 0.7],
        }
    )
    dosage = np.stack([base, 2 - base, rng.integers(0, 3, 60).astype(float)])
    pairs = ml.pair_table(selected, dosage)
    summary = ml.summarise_pairs(pairs).with_columns(
        setting=pl.lit("default"),
        pop=pl.lit("GBR"),
        eval_pop=pl.lit("GBR"),
        n_samples=pl.lit(60),
    )
    runs = ml.worst_runs(pairs).with_columns(
        setting=pl.lit("default"), pop=pl.lit("GBR"), eval_pop=pl.lit("GBR")
    )

    # Act
    text = ml.report_text(summary, runs, None)

    # Assert
    assert "`verdict_excess`" in text
    assert "| GBR | GBR | 60 |" in text
    assert "## Setting default: FAIL" in text
