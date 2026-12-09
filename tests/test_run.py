"""End-to-end test of `linkdatagen run` on a synthetic family VCF."""

import json
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from builders import vcf_header
from typer.testing import CliRunner

from pylinkdatagen.cli import app
from pylinkdatagen.errors import InputError
from pylinkdatagen.resources.build import BuildInfo, build_annotation, write_annotation

PEDIGREE = "F P1 0 0 1 1\nF P2 0 0 2 1\nF C1 P1 P2 1 2\nF C2 P1 P2 2 2\n"
SAMPLES = ("P1", "P2", "C1", "C2")
AUTOSOMAL = 200
X_SITES = 50
PAR_POS = 100_000
ERROR_SITE = 10


def site_table() -> pl.DataFrame:
    """Chromosome 1 every 1 kb, X beyond PAR1 every 1 kb, and one X PAR site."""
    pos = [1_000 * (i + 1) for i in range(AUTOSOMAL)]
    x_pos = [3_000_000 + 1_000 * i for i in range(X_SITES)] + [PAR_POS]
    chrom = ["chr1"] * AUTOSOMAL + ["chrX"] * (X_SITES + 1)
    n = len(chrom)
    return pl.DataFrame(
        {
            "chrom": chrom,
            "pos": pos + x_pos,
            "id": ["."] * n,
            "ref": ["A"] * n,
            "alt": ["G"] * n,
            "ALL": np.linspace(0.2, 0.5, n),
        }
    )


def genetic_map() -> pl.DataFrame:
    return pl.DataFrame(
        {
            "chrom": ["1", "1", "X", "X"],
            "pos": [0, 1_000_000, 0, 4_000_000],
            "cm": [0.0, 10.0, 0.0, 40.0],
        }
    )


def family_genotypes(rng: np.random.Generator) -> tuple[list[str], list[list[str]]]:
    """GT strings per site and sample, Mendel-consistent except at ERROR_SITE."""
    chrom, rows = [], []
    for i in range(AUTOSOMAL):
        father, mother = rng.integers(0, 2, 2), rng.integers(0, 2, 2)
        c1 = (father[0], mother[0])
        c2 = (father[1], mother[1])
        if i == ERROR_SITE:
            father, mother, c1 = np.array([0, 0]), np.array([0, 0]), (1, 1)
        rows.append([f"{a}/{b}" for a, b in (father, mother, c1, c2)])
        chrom.append("chr1")
    for _ in range(X_SITES + 1):
        father, mother = rng.integers(0, 2), rng.integers(0, 2, 2)
        rows.append(
            [
                f"{father}",
                f"{mother[0]}/{mother[1]}",
                f"{mother[0]}",
                f"{father}/{mother[1]}",
            ]
        )
        chrom.append("chrX")
    return chrom, rows


def write_vcf(path: Path, sites: pl.DataFrame, rng: np.random.Generator) -> None:
    chrom, rows = family_genotypes(rng)
    header = vcf_header(SAMPLES, contigs=(("chr1", 248_956_422), ("chrX", 156_040_895)))
    records = [
        f"{c}\t{p}\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t"
        + "\t".join(f"{gt}:30:99" for gt in gts)
        for c, p, gts in zip(chrom, sites["pos"].to_list(), rows, strict=True)
    ]
    path.write_text(header + "\n".join(records) + "\n")


def make_inputs(
    tmp_path: Path, build: str = "GRCh38", pedigree: str = PEDIGREE
) -> dict[str, Path]:
    rng = np.random.default_rng(1)
    sites = site_table()
    annot = tmp_path / "annot.tsv.gz"
    write_annotation(
        annot,
        build_annotation(sites, genetic_map()),
        BuildInfo(build, "test", "test", "test", "test"),
    )
    vcf = tmp_path / "family.vcf"
    write_vcf(vcf, sites, rng)
    ped = tmp_path / "fam.ped"
    ped.write_text(pedigree)
    return {"annot": annot, "vcf": vcf, "ped": ped, "out": tmp_path / "out"}


@pytest.fixture
def inputs(tmp_path: Path) -> dict[str, Path]:
    return make_inputs(tmp_path)


def run_args(inputs: dict[str, Path], *extra: str) -> list[str]:
    return [
        "run",
        "--ped", str(inputs["ped"]),
        "--vcf", str(inputs["vcf"]),
        "--annot", str(inputs["annot"]),
        "--pop", "ALL",
        "--out", str(inputs["out"]),
        *extra,
    ]  # fmt: skip


def run_markers(inputs: dict[str, Path]) -> dict:
    return json.loads((inputs["out"] / "run.json").read_text())["markers"]


def test_run_writes_linkage_inputs_and_removes_mendel_errors(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    args = run_args(inputs, "--binsize", "0.3")

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 0, result.output
    out = inputs["out"]
    markers = run_markers(inputs)
    assert markers["pseudoautosomal_dropped"] == 1
    assert markers["called"] == AUTOSOMAL + X_SITES
    assert markers["after_mendel"] == markers["called"] - 1
    assert 0 < markers["selected"] < markers["after_mendel"]
    assert (out / "merlin" / "merlin_1_fam.ped").exists()
    assert (out / "merlin" / "merlin_23_fam.ped").exists()
    assert (out / "plink" / "plink.ped").exists()
    assert (out / "MendelErrorsPerSNP.txt").exists()
    assert markers["after_wfhbs"] == markers["after_mendel"]


def test_run_removes_wfhbs_markers_when_asked(inputs: dict[str, Path]) -> None:
    # Arrange
    args = run_args(inputs, "--wfhbs", "union")

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 0, result.output
    markers = run_markers(inputs)
    assert 0 < markers["after_wfhbs"] < markers["after_mendel"]
    assert "after WFHBS removal" in result.output
    summary = json.loads((inputs["out"] / "run.json").read_text())
    assert summary["wfhbs"] == "union"


def test_build_aliases_find_the_pseudoautosomal_regions(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, build="hg38")

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    assert run_markers(inputs)["pseudoautosomal_dropped"] == 1


def test_unknown_build_with_x_markers_is_an_error(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, build="T2T-CHM13")

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "pseudoautosomal" in str(result.exception)


def test_individuals_sharing_an_iid_cannot_share_a_vcf_sample(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, pedigree=PEDIGREE + "G P1 0 0 1 1\n")

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "F P1 and G P1 both match VCF sample P1" in str(result.exception)


def test_sample_names_can_be_qualified_by_family(tmp_path: Path) -> None:
    # Arrange
    pedigree = PEDIGREE.replace("F ", "A ") + "B P1 0 0 1 1\n"
    inputs = make_inputs(tmp_path, pedigree=pedigree)
    names = tmp_path / "names.txt"
    names.write_text("A P1 P1\nB P1 other_sample\n")

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--sample-names", str(names)))

    # Assert
    assert result.exit_code == 0, result.output
    table = (inputs["out"] / "pedigree.txt").read_text().splitlines()
    assert "A\tP1\t0\t0\t1\t1\tYes" in table
    assert "B\tP1\t0\t0\t1\t1\tNo" in table


def test_regions_take_chromosome_ranges(inputs: dict[str, Path]) -> None:
    # Arrange
    args = run_args(inputs, "--regions", "chr1:1-100000", "--binsize", "0")

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 0, result.output
    assert run_markers(inputs)["called"] == 100
    assert not (inputs["out"] / "merlin" / "merlin_23_fam.ped").exists()


@pytest.mark.parametrize(
    "extra",
    [
        ("--mendel", "removesnp"),
        ("--sex-check", "maybe"),
        ("--binsize", "-0.3"),
        ("--prog", "merlin,lod"),
        ("--regions", "chr1:a-b"),
        ("--absent-window", "500"),
        ("--absent-as-ref", "--absent-window", "-1"),
        ("--absent-as-ref", "--callable", "P1=missing.bed"),
        ("--absent-as-ref", "--callable", "missing.bed"),
    ],
)
def test_invalid_options_are_usage_errors(
    inputs: dict[str, Path], extra: tuple[str, ...]
) -> None:
    # Act
    result = CliRunner().invoke(app, run_args(inputs, *extra))

    # Assert
    assert result.exit_code == 2, result.output


def test_callable_beds_only_apply_with_absent_as_ref(inputs: dict[str, Path]) -> None:
    # Arrange
    bed = inputs["out"].parent / "callable.bed"
    bed.write_text("chr1\t0\t1000000\n")

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--callable", str(bed)))

    # Assert
    assert result.exit_code == 2, result.output


def test_absent_as_ref_records_its_evidence_in_run_json(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    shared = inputs["out"].parent / "shared.bed"
    shared.write_text("chr1\t0\t1000000\n")
    own = inputs["out"].parent / "P1.bed"
    own.write_text("chr1\t0\t5000\n")
    args = run_args(
        inputs,
        "--absent-as-ref",
        "--callable", str(shared),
        "--callable", f"P1={own}",
        "--absent-window", "2000",
    )  # fmt: skip

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 0, result.output
    summary = json.loads((inputs["out"] / "run.json").read_text())
    assert summary["absent_window"] == 2000
    assert summary["callable"] == {
        "P1": str(own),
        "P2": str(shared),
        "C1": str(shared),
        "C2": str(shared),
    }
    assert set(summary["vcf"]["imputed_ref_per_sample"]) == set(SAMPLES)
    assert summary["vcf"]["cohort_files"] == []


def test_callable_bed_for_a_sample_not_in_the_vcfs_is_an_error(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    bed = inputs["out"].parent / "callable.bed"
    bed.write_text("chr1\t0\t1000000\n")
    args = run_args(inputs, "--absent-as-ref", "--callable", f"NOBODY={bed}")

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert isinstance(result.exception, InputError)
    assert "NOBODY" in str(result.exception)


def test_annot_build_rejects_an_unknown_build(tmp_path: Path) -> None:
    # Arrange
    sites = tmp_path / "sites.tsv"
    sites.write_text("chrom\tpos\n")
    gmap = tmp_path / "map.txt"
    gmap.write_text("")
    args = [
        "annot", "build", str(sites),
        "--map", str(gmap), "--out", str(tmp_path / "a.tsv.gz"), "--build", "CHM13",
    ]  # fmt: skip

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 2
    assert "unknown build" in result.output


EDITED_POS = 5_000
"""A chromosome 1 site whose genetic position the map-order tests change."""


def write_edited_map(path: Path, cm: pl.Expr, pos: int = EDITED_POS) -> None:
    """Rewrite the test annotation with `cm` as the genetic position at `pos`."""
    annotation = build_annotation(site_table(), genetic_map()).with_columns(
        pl.when(pl.col("pos") == pos).then(cm).otherwise(pl.col("cm")).alias("cm")
    )
    write_annotation(
        path, annotation, BuildInfo("GRCh38", "test", "test", "test", "test")
    )


def test_a_marker_without_a_genetic_position_is_an_error(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    write_edited_map(inputs["annot"], pl.lit(None, dtype=pl.Float64))

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert isinstance(result.exception, InputError)
    message = str(result.exception)
    assert "1:5000:A:G at 1:5000" in message
    assert "no genetic position" in message


def test_a_decreasing_genetic_position_is_an_error(inputs: dict[str, Path]) -> None:
    # Arrange
    write_edited_map(inputs["annot"], pl.lit(0.01))

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert isinstance(result.exception, InputError)
    message = str(result.exception)
    assert "1:5000:A:G at 1:5000 (0.01 cM)" in message
    assert "1:4000:A:G at 1:4000 (0.04 cM)" in message


def test_equal_genetic_positions_at_neighbouring_markers_run(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    write_edited_map(inputs["annot"], pl.col("cm").shift())

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output


def test_markers_at_one_position_are_checked_in_output_order(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    annotation = build_annotation(site_table(), genetic_map())
    second = annotation.filter(pl.col("pos") == EDITED_POS).with_columns(
        pl.lit("1:5000:A:C").alias("id"),
        pl.lit("C").alias("alt"),
        pl.lit("C").alias("allele_b"),
        pl.lit(0.06).alias("cm"),
    )
    write_annotation(
        inputs["annot"],
        pl.concat([annotation, second]),
        BuildInfo("GRCh38", "test", "test", "test", "test"),
    )

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert isinstance(result.exception, InputError)
    message = str(result.exception)
    assert "1:5000:A:G at 1:5000 (0.05 cM) has a smaller" in message
    assert "1:5000:A:C at 1:5000 (0.06 cM)" in message


def test_a_chromosome_may_start_below_the_previous_one_ending(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    write_edited_map(inputs["annot"], pl.lit(0.5), pos=3_000_000)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
