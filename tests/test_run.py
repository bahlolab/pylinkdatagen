"""End-to-end test of `linkdatagen run` on a synthetic family VCF."""

import json
import os
import subprocess
import sys
import warnings
from collections.abc import Callable, Iterator, Sequence
from pathlib import Path
from typing import Any

import numpy as np
import polars as pl
import pytest
from builders import vcf_header
from typer.testing import CliRunner

from pylinkdatagen import qc
from pylinkdatagen.cli import app, clean_warnings
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.annotation import filter_minor_allele, parse_regions
from pylinkdatagen.io.genotypes import vcf as vcf_io
from pylinkdatagen.qc import SexCheckWarning
from pylinkdatagen.relatedness import RelatednessWarning
from pylinkdatagen.resources.build import BuildInfo, build_annotation, write_annotation
from pylinkdatagen.run.pipeline import RunConfig, run_pipeline

PEDIGREE = "F P1 0 0 1 1\nF P2 0 0 2 1\nF C1 P1 P2 1 2\nF C2 P1 P2 2 2\n"
SAMPLES = ("P1", "P2", "C1", "C2")
AUTOSOMAL = 1_000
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
    """10 cM per Mb, then 4 cM per site on the second half of chromosome 1.

    The genotypes are drawn independently at each site, so the sites are unlinked.
    The fast second half makes the chromosome 1 sites span about 2,000 cM, enough
    for the relatedness check to classify pairs.
    """
    return pl.DataFrame(
        {
            "chrom": ["1", "1", "1", "X", "X"],
            "pos": [0, 500_000, 1_000_000, 0, 4_000_000],
            "cm": [0.0, 5.0, 2_005.0, 0.0, 40.0],
        }
    )


def family_genotypes(rng: np.random.Generator) -> tuple[list[str], list[list[str]]]:
    """GT strings per site and sample, Mendel-consistent except at ERROR_SITE."""
    chrom, rows = [], []
    for i in range(AUTOSOMAL):
        father, mother = rng.integers(0, 2, 2), rng.integers(0, 2, 2)
        # Each child takes a random allele from each parent, as full siblings do.
        f1, f2, m1, m2 = rng.integers(0, 2, 4)
        c1 = (father[f1], mother[m1])
        c2 = (father[f2], mother[m2])
        if i == ERROR_SITE:
            father, mother, c1, c2 = np.array([0, 0]), np.array([0, 0]), (1, 1), (0, 0)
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


@pytest.mark.divergence(17)
def test_pseudoautosomal_markers_are_dropped_before_every_check(
    tmp_path: Path,
) -> None:
    # Arrange: the father and the son are heterozygous at the pseudoautosomal site,
    # which r997 counts as an error on X.
    inputs = make_inputs(tmp_path)
    lines = inputs["vcf"].read_text().splitlines()
    par = next(i for i, line in enumerate(lines) if f"chrX\t{PAR_POS}\t" in line)
    fields = lines[par].split("\t")
    fields[9:] = ["0/1:30:99", "0/1:30:99", "0/1:30:99", "0/0:30:99"]
    lines[par] = "\t".join(fields)
    inputs["vcf"].write_text("\n".join(lines) + "\n")

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    assert "Warning" not in result.stderr
    out = inputs["out"]
    markers = run_markers(inputs)
    assert markers["pseudoautosomal_dropped"] == 1
    assert markers["called"] == AUTOSOMAL + X_SITES
    assert markers["after_mendel"] == markers["called"] - 1
    maps = sorted((out / "merlin").rglob("*.map"))
    assert {"merlin_23_fam.map", "merlin_genome_fam.map"} <= {p.name for p in maps}
    for path in [out / "MendelErrors.txt", out / "plink" / "plink.map", *maps]:
        assert f"X:{PAR_POS}:" not in path.read_text(), path.name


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


def split_vcf(source: Path, path: Path, keep: Sequence[str], extra: str) -> Path:
    """Copy the `keep` columns of `source` to `path`, adding sample `extra` as 0/1."""
    meta, body = [], []
    for line in source.read_text().splitlines():
        (meta if line.startswith("##") else body).append(line)
    columns = body[0].split("\t")
    picked = [*range(9), *(columns.index(name) for name in keep)]
    rows = [
        "\t".join([*(fields[i] for i in picked), extra if n == 0 else "0/1:30:99"])
        for n, fields in enumerate(line.split("\t") for line in body)
    ]
    path.write_text("\n".join(meta + rows) + "\n")
    return path


def records_vcf(source: Path, path: Path, keep: Callable[[str, int], bool]) -> Path:
    """Copy the header of `source` and the records whose (CHROM, POS) `keep` passes."""
    kept = []
    for line in source.read_text().splitlines():
        fields = line.split("\t", 2)
        if line.startswith("#") or keep(fields[0], int(fields[1])):
            kept.append(line)
    path.write_text("\n".join(kept) + "\n")
    return path


def run_with(inputs: dict[str, Path], name: str, vcfs: Sequence[Path]) -> Path:
    """Run on `vcfs` into the folder `name`, returning the folder."""
    out = inputs["out"].with_name(name)
    vcf_args = [arg for vcf in vcfs[1:] for arg in ("--vcf", str(vcf))]
    args = run_args(inputs | {"vcf": vcfs[0], "out": out}, *vcf_args)
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, result.output
    return out


def outputs(out: Path) -> dict[str, bytes]:
    """Every output file's bytes, except run.json, which records the VCF paths."""
    return {
        str(path.relative_to(out)): path.read_bytes()
        for path in sorted(out.rglob("*"))
        if path.is_file() and path.name != "run.json"
    }


def test_requested_sample_in_two_vcfs_is_an_error(inputs: dict[str, Path]) -> None:
    # Arrange
    vcf = inputs["vcf"]
    second = split_vcf(vcf, vcf.with_name("p1.vcf"), ["P1"], "OTHER")
    args = run_args(inputs, "--vcf", str(second))

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert isinstance(result.exception, InputError)
    message = str(result.exception)
    assert f"sample P1 has records at 1:1000 in both {vcf} and {second}" in message


def test_unrequested_sample_in_two_vcfs_gives_the_outputs_of_one_vcf(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    vcf = inputs["vcf"]
    parents = split_vcf(vcf, vcf.with_name("parents.vcf"), ["P1", "P2"], "OTHER")
    children = split_vcf(vcf, vcf.with_name("children.vcf"), ["C1", "C2"], "OTHER")
    expected = outputs(run_with(inputs, "one", [vcf]))

    # Act
    out = run_with(inputs, "two", [parents, children])

    # Assert
    assert outputs(out) == expected


@pytest.mark.parametrize(
    "first_part",
    [
        pytest.param(lambda chrom, pos: chrom == "chr1", id="by-chromosome"),
        pytest.param(
            lambda chrom, pos: chrom == "chr1" and pos <= 100_000, id="blocks-of-chr1"
        ),
    ],
)
def test_vcfs_with_disjoint_records_give_the_outputs_of_one_vcf(
    inputs: dict[str, Path], first_part: Callable[[str, int], bool]
) -> None:
    # Arrange
    vcf = inputs["vcf"]
    expected = outputs(run_with(inputs, "one", [vcf]))
    split = [
        records_vcf(vcf, vcf.with_name("part1.vcf"), first_part),
        records_vcf(vcf, vcf.with_name("part2.vcf"), lambda c, p: not first_part(c, p)),
    ]

    # Act
    out = run_with(inputs, "split", split)

    # Assert
    assert outputs(out) == expected


def test_same_vcf_given_twice_is_read_once_with_a_warning(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    vcf = inputs["vcf"]
    link = vcf.with_name("link.vcf")
    link.symlink_to(vcf)
    expected = outputs(run_with(inputs, "one", [vcf]))
    args = run_args(inputs, "--vcf", str(link))

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 0, result.output
    assert f"Warning: {link} is the same file as {vcf}; reading it once" in (
        result.output
    )
    summary = json.loads((inputs["out"] / "run.json").read_text())
    assert summary["vcfs"] == [str(vcf)]
    assert summary["duplicate_vcfs"] == [str(link)]
    assert outputs(inputs["out"]) == expected


def test_regions_take_chromosome_ranges(inputs: dict[str, Path]) -> None:
    # Arrange
    args = run_args(inputs, "--regions", "chr1:1-100000", "--binsize", "0")

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 0, result.output
    assert run_markers(inputs)["called"] == 100
    assert not (inputs["out"] / "merlin" / "merlin_23_fam.ped").exists()


def called_with(inputs: dict[str, Path], *extra: str) -> int:
    """Markers called in a `run` of the fixture inputs with the extra options."""
    result = CliRunner().invoke(app, run_args(inputs, *extra))
    assert result.exit_code == 0, result.output
    return run_markers(inputs)["called"]


@pytest.mark.parametrize(
    "extra",
    [
        ("--min-maf", "0.35"),
        ("--max-maf", "0.35"),
        ("--min-maf", "0.3", "--max-maf", "0.4"),
    ],
    ids=["min", "max", "range"],
)
def test_maf_options_keep_some_but_not_all_markers(
    inputs: dict[str, Path], extra: tuple[str, ...]
) -> None:
    # Arrange
    total = called_with(inputs)

    # Act
    kept = called_with(inputs, *extra)

    # Assert
    assert 0 < kept < total


def test_a_marker_at_the_threshold_is_kept_by_both_maf_options(
    inputs: dict[str, Path],
) -> None:
    # Arrange: site 3 sits exactly at the threshold, and the rest differ from it
    write_frequencies(inputs, {3: 0.351234})
    total = called_with(inputs)

    # Act
    common = called_with(inputs, "--min-maf", "0.351234")
    rare = called_with(inputs, "--max-maf", "0.351234")

    # Assert
    assert common + rare == total + 1


def test_maf_options_are_recorded_in_run_json(inputs: dict[str, Path]) -> None:
    # Arrange
    extra = ("--min-maf", "0.3", "--max-maf", "0.4")

    # Act
    called_with(inputs, *extra)
    recorded = json.loads((inputs["out"] / "run.json").read_text())

    # Assert
    assert (recorded["min_maf"], recorded["max_maf"]) == (0.3, 0.4)


def write_frequencies(inputs: dict[str, Path], stored: dict[int, float]) -> None:
    """Rewrite the test annotation with `ALL` set at the given site indexes."""
    sites = site_table()
    for index, value in stored.items():
        sites = sites.with_columns(
            pl.when(pl.int_range(pl.len()) == index)
            .then(value)
            .otherwise(pl.col("ALL"))
            .alias("ALL")
        )
    write_annotation(
        inputs["annot"],
        build_annotation(sites, genetic_map()),
        BuildInfo("GRCh38", "test", "test", "test", "test"),
    )


def ordered_names(inputs: dict[str, Path]) -> set[str]:
    """Names of the markers a run ordered."""
    lines = (inputs["out"] / "orderedSNPs.txt").read_text().splitlines()
    rows = [line.split("\t") for line in lines[1:]]
    return {row[1] for row in rows if len(row) > 1}


@pytest.mark.divergence(55)
def test_min_maf_keeps_vcf_markers_stored_at_either_allele(
    inputs: dict[str, Path],
) -> None:
    # Arrange: sites at 1,000 and 2,000 are stored at 0.93 and 0.07 (MAF 0.07),
    # and the site at 3,000 has MAF 0.03
    write_frequencies(inputs, {0: 0.93, 1: 0.07, 2: 0.03})

    # Act
    called_with(inputs, "--min-maf", "0.07")
    kept = ordered_names(inputs)

    # Assert
    assert {"1:1000:A:G", "1:2000:A:G"} <= kept
    assert "1:3000:A:G" not in kept


@pytest.mark.divergence(55)
@pytest.mark.parametrize("option", ["--min-maf", "--max-maf"])
@pytest.mark.parametrize("bad", [1.2, float("nan")])
def test_a_vcf_annotation_frequency_out_of_range_stops_before_the_maf_filter(
    inputs: dict[str, Path], option: str, bad: float
) -> None:
    # Arrange: the filter would drop or pass the bad row, which must not hide it
    write_frequencies(inputs, {0: bad})

    # Act
    result = CliRunner().invoke(app, run_args(inputs, option, "0.3"))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "Allele frequency out of 0 to 1 range" in str(result.exception)


@pytest.mark.divergence(55)
def test_a_vcf_run_without_maf_options_does_not_check_the_frequency_range(
    inputs: dict[str, Path],
) -> None:
    # Arrange: a NaN frequency at one site, as an ordinary run has always accepted
    write_frequencies(inputs, {0: float("nan")})

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output


@pytest.mark.parametrize(
    ("extra", "named"),
    [
        (("--min-maf", "0.5"), "--min-maf 0.5"),
        (("--max-maf", "0.0"), "--max-maf 0.0"),
    ],
)
def test_maf_options_that_remove_every_marker_are_named_in_the_error(
    inputs: dict[str, Path], extra: tuple[str, ...], named: str
) -> None:
    # Arrange: every site has a frequency of 0.3, below 0.5 and above 0
    write_frequencies(inputs, {i: 0.3 for i in range(AUTOSOMAL + X_SITES + 1)})

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *extra))

    # Assert
    assert isinstance(result.exception, InputError)
    assert named in str(result.exception)
    assert "removed every annotation marker" in str(result.exception)


@pytest.mark.divergence(55)
@pytest.mark.parametrize("threshold", [0.07, 0.33, 0.43])
def test_minor_allele_filter_keeps_a_threshold_marker_on_either_allele(
    threshold: float,
) -> None:
    # Arrange: one marker stores the threshold, the other its complement
    frame = pl.DataFrame({"CEU": [threshold, 1 - float(f"{threshold:.2f}")]})
    frame = frame.with_columns(pl.col("CEU").round(2))

    # Act
    above = filter_minor_allele(frame, "CEU", threshold, None)
    below = filter_minor_allele(frame, "CEU", None, threshold)

    # Assert
    assert above.height == 2
    assert below.height == 2


def test_minor_allele_filter_drops_a_marker_just_below_the_threshold() -> None:
    # Arrange: 1e-9 below 0.07 is a real miss, not float error
    frame = pl.DataFrame({"CEU": [0.07 - 1e-9, 1 - (0.07 - 1e-9), 0.07]})

    # Act
    kept = filter_minor_allele(frame, "CEU", 0.07, None)

    # Assert
    assert kept["CEU"].to_list() == [0.07]


@pytest.mark.parametrize(
    "extra",
    [
        ("--mendel", "removesnp"),
        ("--sex-check", "maybe"),
        ("--binsize", "-0.3"),
        ("--prog", "merlin,lod"),
        ("--prog", "morgan", "--morgan-penetrances", "0.1,0.9"),
        ("--prog", "morgan", "--morgan-disease-freqs", "0.5,2"),
        ("--regions", "chr1:a-b"),
        ("--min-maf", "0.6"),
        ("--max-maf", "-0.1"),
        ("--min-maf", "nan"),
        ("--max-maf", "nan"),
        ("--min-maf", "0.3", "--max-maf", "0.2"),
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


def vcf_lines(path: Path) -> list[str]:
    return path.read_text().splitlines()


def write_lines(path: Path, lines: list[str]) -> None:
    path.write_text("\n".join(lines) + "\n")


def with_ref_mismatches(path: Path, count: int) -> None:
    """Give the records at the first `count` annotation sites another REF base."""
    sites = site_table().head(count)
    targets = set(zip(sites["chrom"].to_list(), sites["pos"].to_list(), strict=True))
    lines = vcf_lines(path)
    changed = 0
    for i, line in enumerate(lines):
        fields = line.split("\t")
        if line.startswith("#") or (fields[0], int(fields[1])) not in targets:
            continue
        fields[3] = "C" if fields[3] != "C" else "T"
        lines[i] = "\t".join(fields)
        changed += 1
    assert changed == count
    write_lines(path, lines)


def test_vcf_with_grch37_contig_lengths_stops_a_grch38_run(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    grch37 = {"248956422": "249250621", "156040895": "155270560"}
    lines = vcf_lines(inputs["vcf"])
    for old, new in grch37.items():
        lines = [line.replace(f"length={old}>", f"length={new}>") for line in lines]
    write_lines(inputs["vcf"], lines)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "GRCh37" in str(result.exception)
    assert not (inputs["out"] / "run.json").exists()


@pytest.mark.usefixtures("few_records_enforced")
def test_two_percent_ref_mismatches_stop_the_run(inputs: dict[str, Path]) -> None:
    # Arrange: 21 of the 1,050 records at annotation sites outside the PAR (2.0%)
    with_ref_mismatches(inputs["vcf"], 21)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert isinstance(result.exception, InputError)
    assert f"{inputs['vcf']}: 21 of 1050 " in str(result.exception)
    assert not (inputs["out"] / "run.json").exists()


@pytest.mark.usefixtures("few_records_enforced")
def test_max_ref_mismatch_raises_the_limit(inputs: dict[str, Path]) -> None:
    # Arrange
    with_ref_mismatches(inputs["vcf"], 21)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--max-ref-mismatch", "0.05"))

    # Assert
    assert result.exit_code == 0, result.output
    run = json.loads((inputs["out"] / "run.json").read_text())
    assert run["vcf"]["ref_mismatch"] == 21
    assert run["filters"]["max_ref_mismatch"] == 0.05


def test_vcf_without_contig_lines_or_mismatches_runs_and_is_noted(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    lines = vcf_lines(inputs["vcf"])
    write_lines(inputs["vcf"], [x for x in lines if not x.startswith("##contig")])

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    vcf = json.loads((inputs["out"] / "run.json").read_text())["vcf"]
    assert vcf["ref_mismatch"] == 0
    assert vcf["unknown_build_files"] == [str(inputs["vcf"])]


@pytest.fixture
def enough_sites(monkeypatch: pytest.MonkeyPatch) -> None:
    """Enough autosomal and X sites for the absolute sex check to infer sex."""
    monkeypatch.setattr(sys.modules[__name__], "AUTOSOMAL", 1_000)
    monkeypatch.setattr(sys.modules[__name__], "X_SITES", 600)


@pytest.mark.usefixtures("enough_sites")
def test_run_records_the_absolute_sex_check(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--sex-check", "fail"))

    # Assert
    assert result.exit_code == 0, result.output
    sexes = json.loads((inputs["out"] / "run.json").read_text())["sex"]
    assert [(s["iid"], s["inferred"], s["flag"]) for s in sexes] == [
        ("P1", "male", None),
        ("P2", "female", None),
        ("C1", "male", None),
        ("C2", "female", None),
    ]
    table = (inputs["out"] / "chrX_HetRatioPerSample.txt").read_text().splitlines()
    assert len(table) == 5
    assert table[4].endswith("\tfemale\tok")


@pytest.mark.usefixtures("enough_sites")
def test_run_stops_on_a_daughter_recorded_as_male(tmp_path: Path) -> None:
    # Arrange
    pedigree = PEDIGREE.replace("F C2 P1 P2 2 2", "F C2 P1 P2 1 2")
    inputs = make_inputs(tmp_path, pedigree=pedigree)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--sex-check", "fail"))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "Individual F C2" in str(result.exception)
    assert "suggests female" in str(result.exception)


def test_run_leaves_too_few_x_calls_unchecked(inputs: dict[str, Path]) -> None:
    # Arrange: the default inputs have 50 X sites, fewer than the check needs
    args = run_args(inputs, "--sex-check", "fail")

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 0, result.output
    sexes = json.loads((inputs["out"] / "run.json").read_text())["sex"]
    assert {(s["inferred"], s["flag"]) for s in sexes} == {("na", None)}
    table = (inputs["out"] / "chrX_HetRatioPerSample.txt").read_text().splitlines()
    assert table[4].endswith("\tna\tnot checked: fewer than 500 X calls")


GAPS_PEDIGREE = (
    "F P1 0 0 1 1\nF P2 0 0 2 1\nF C1 P1 P2 1 2\nF GM 0 0 2 2\nF UN 0 0 1 1\n"
    "G S1 0 0 1 2\n"
)
"""C2 has no pedigree row; GM, UN and family G have no VCF sample."""


def test_run_prints_matching_warnings(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, pedigree=GAPS_PEDIGREE)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    assert "Warning: 1 unaffected or unknown pedigree individual" in result.stderr
    assert "Warning: 1 VCF sample is not in the pedigree" in result.stderr
    assert "Warning: 2 affected individuals have no VCF sample" in result.stderr
    assert "Warning: family G has 0 typed members" in result.stderr
    assert "Warning: family G has no typed affected member" in result.stderr


def test_run_json_records_sample_matching(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, pedigree=GAPS_PEDIGREE)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    matching = json.loads((inputs["out"] / "run.json").read_text())["sample_matching"]
    assert matching["unmatched_individuals"] == [
        {"fid": "F", "iid": "GM", "sample": "GM"},
        {"fid": "F", "iid": "UN", "sample": "UN"},
        {"fid": "G", "iid": "S1", "sample": "S1"},
    ]
    assert matching["unused_vcf_samples"] == ["C2"]
    assert [i["iid"] for i in matching["untyped_affected"]] == ["GM", "S1"]
    assert matching["families"] == [
        {"family": "F", "members": 5, "typed": 3, "affected": 2, "typed_affected": 1},
        {"family": "G", "members": 1, "typed": 0, "affected": 1, "typed_affected": 0},
    ]


def test_matching_warnings_print_before_a_later_stage_fails(tmp_path: Path) -> None:
    # Arrange: an unknown build stops the run at the X pseudoautosomal stage.
    inputs = make_inputs(tmp_path, build="T2T-CHM13", pedigree=GAPS_PEDIGREE)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "Warning: 2 affected individuals have no VCF sample" in result.stderr


def test_run_without_gaps_prints_no_matching_warnings(inputs: dict[str, Path]) -> None:
    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    assert "Warning" not in result.stderr
    matching = json.loads((inputs["out"] / "run.json").read_text())["sample_matching"]
    assert matching["unmatched_individuals"] == []
    assert matching["unused_vcf_samples"] == []
    assert matching["families"] == [
        {"family": "F", "members": 4, "typed": 4, "affected": 2, "typed_affected": 2},
    ]


def test_run_stops_on_plink_missing_affection_code(tmp_path: Path) -> None:
    # Arrange
    pedigree = PEDIGREE.replace("F P2 0 0 2 1", "F P2 0 0 2 -9")
    inputs = make_inputs(tmp_path, pedigree=pedigree)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "F P2 has affection code -9" in str(result.exception)
    assert "missing must be written as 0" in str(result.exception)


def test_run_writes_the_relatedness_table_and_flags_nothing_on_a_true_pedigree(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    args = run_args(inputs, "--relatedness-check", "fail")

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 0, result.output
    lines = (inputs["out"] / "relatedness.txt").read_text().splitlines()
    assert lines[0].startswith("FID1\tIID1\tFID2\tIID2\t")
    assert len(lines) == 1 + 6
    summary = json.loads((inputs["out"] / "run.json").read_text())["relatedness"]
    assert summary["policy"] == "fail"
    assert summary["pairs"] == 6
    assert summary["flagged"] == []


WRONG_PEDIGREE = "F P1 0 0 1 1\nF P2 0 0 2 1\nF C1 0 0 1 2\nF C2 P1 P2 2 2\n"
"""C1 entered as an unrelated founder, though P1 and P2 are its parents."""


def test_relatedness_check_warns_and_records_flagged_pairs(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, pedigree=WRONG_PEDIGREE)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    lines = [x for x in result.stderr.splitlines() if "F P1 and F C1" in x]
    assert len(lines) == 1
    assert lines[0].startswith("Warning: ")
    pairs = ("F P1 and F C1", "F P2 and F C1", "F C1 and F C2")
    pair_lines = [
        x
        for x in result.stderr.splitlines()
        if x.startswith("Warning: ") and any(pair in x for pair in pairs)
    ]
    assert len(pair_lines) == 3
    assert ".py" not in result.stderr
    assert "warnings.warn" not in result.stderr
    summary = json.loads((inputs["out"] / "run.json").read_text())
    flagged = summary["relatedness"]["flagged"]
    observed = {(row["iid1"], row["iid2"]): row["observed"] for row in flagged}
    assert observed == {
        ("P1", "C1"): "parent-offspring",
        ("P2", "C1"): "parent-offspring",
        ("C1", "C2"): "full siblings",
    }
    assert all(row["expected"] == "unrelated" for row in flagged)


def test_relatedness_check_fail_stops_naming_every_pair_after_the_table(
    tmp_path: Path,
) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, pedigree=WRONG_PEDIGREE)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--relatedness-check", "fail"))

    # Assert
    assert isinstance(result.exception, InputError)
    message = str(result.exception)
    for pair in ("F P1 and F C1", "F P2 and F C1", "F C1 and F C2"):
        assert pair in message
    assert not (inputs["out"] / "run.json").exists()
    table = (inputs["out"] / "relatedness.txt").read_text().splitlines()
    assert len(table) == 1 + 6


def test_relatedness_check_off_writes_no_table(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, pedigree=WRONG_PEDIGREE)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--relatedness-check", "off"))

    # Assert
    assert result.exit_code == 0, result.output
    assert not (inputs["out"] / "relatedness.txt").exists()
    summary = json.loads((inputs["out"] / "run.json").read_text())["relatedness"]
    assert summary["policy"] == summary["status"] == "off"
    assert summary["flagged"] == []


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


UNKNOWN_SEX_PEDIGREE = PEDIGREE.replace("F C1 P1 P2 1 2", "F C1 P1 P2 0 2")
SOLE_CALLER_SITES = 10
"""X sites at the start of chromosome X where only C1 has a call."""


def with_only_c1_called_at_first_x_sites(vcf: Path) -> None:
    """Set P1, P2 and C2 missing at the first X sites, past the PAR site."""
    lines, seen = [], 0
    for line in vcf.read_text().splitlines():
        fields = line.split("\t")
        if not line.startswith("#") and fields[0] == "chrX" and fields[1] != "100000":
            if seen < SOLE_CALLER_SITES:
                for column in (9, 10, 12):
                    fields[column] = "./.:30:99"
            seen += 1
        lines.append("\t".join(fields))
    vcf.write_text("\n".join(lines) + "\n")


def run_unknown_sex(directory: Path, policy: str) -> tuple[dict, Path]:
    """Run with C1 of unknown sex and sole caller at some X sites: run.json and out."""
    directory.mkdir()
    inputs = make_inputs(directory, pedigree=UNKNOWN_SEX_PEDIGREE)
    with_only_c1_called_at_first_x_sites(inputs["vcf"])
    args = run_args(inputs, "--sex-check", policy, "--binsize", "0")
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, result.output
    return json.loads((inputs["out"] / "run.json").read_text()), inputs["out"]


@pytest.mark.divergence(37)
def test_masked_x_calls_leave_no_marker_that_only_the_masked_individual_called(
    tmp_path: Path,
) -> None:
    # Act
    warned, _ = run_unknown_sex(tmp_path / "warn", "warn")
    kept, _ = run_unknown_sex(tmp_path / "off", "off")

    # Assert
    assert warned["x_masked"] == [{"fid": "F", "iid": "C1"}]
    assert kept["x_masked"] == []
    assert kept["markers"]["called"] == AUTOSOMAL + X_SITES
    assert warned["markers"]["called"] == AUTOSOMAL + X_SITES - SOLE_CALLER_SITES
    assert warned["markers"]["selected"] == warned["markers"]["after_mendel"]


@pytest.mark.divergence(37)
def test_masked_x_calls_are_missing_in_the_call_rates(tmp_path: Path) -> None:
    # Act
    _, out = run_unknown_sex(tmp_path / "warn", "warn")

    # Assert: C1 is missing at the 40 X sites that others also called, of 1,040
    rows = (out / "genotypeCallRateHomHetMiss.txt").read_text().splitlines()
    c1 = next(row.split("\t") for row in rows if row.startswith("F\tC1\t"))
    assert c1[5] == f"{(X_SITES - SOLE_CALLER_SITES) / 1040:.4f}"


def sex_unknown_pedigree(*unknown: str) -> str:
    """The test pedigree with the given individuals' sex set to 0."""
    lines = []
    for line in PEDIGREE.splitlines():
        fields = line.split()
        if fields[1] in unknown:
            fields[4] = "0"
        lines.append(" ".join(fields))
    return "\n".join(lines) + "\n"


@pytest.mark.divergence(37)
def test_masking_every_call_stops_naming_the_masked_individuals(
    tmp_path: Path,
) -> None:
    # Arrange
    inputs = make_inputs(
        tmp_path, pedigree="".join(f"F {iid} 0 0 0 1\n" for iid in SAMPLES)
    )
    args = run_args(inputs, "--regions", "chrX", "--binsize", "0")

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert isinstance(result.exception, InputError)
    message = str(result.exception)
    assert "no annotation site" not in message
    for iid in SAMPLES:
        assert f"F {iid}" in message
    assert "--sex-check off" in message


@pytest.mark.divergence(37)
def test_a_masked_individual_left_with_no_calls_is_named_in_a_warning(
    tmp_path: Path,
) -> None:
    # Arrange: on X alone, C1's only calls are the ones masked
    inputs = make_inputs(tmp_path, pedigree=sex_unknown_pedigree("C1"))
    args = run_args(inputs, "--regions", "chrX", "--binsize", "0")

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 0, result.output
    assert "Warning: No calls are left for F C1" in result.stderr
    assert ".py:" not in result.stderr


def split_by_chromosome(vcf: Path) -> list[Path]:
    """Two VCFs that together hold the records of `vcf`."""
    return [
        records_vcf(vcf, vcf.with_name("part1.vcf"), lambda c, p: c == "chr1"),
        records_vcf(vcf, vcf.with_name("part2.vcf"), lambda c, p: c != "chr1"),
    ]


class OpenCounter:
    """Stands in for `VCF`, counting opens and the most open at the same time."""

    def __init__(self) -> None:
        self.real = vcf_io.VCF
        self.paths: list[str] = []
        self.live = 0
        self.peak = 0

    def __call__(self, path: str, *args: object, **kwargs: object) -> object:
        vcf = self.real(path, *args, **kwargs)
        self.paths.append(path)
        self.live += 1
        self.peak = max(self.peak, self.live)
        return CountedVCF(vcf, self)


class CountedVCF:
    """A `VCF` that tells its `OpenCounter` when it is closed."""

    def __init__(self, vcf: vcf_io.VCF, counter: OpenCounter) -> None:
        self.vcf = vcf
        self.counter = counter

    def __getattr__(self, name: str) -> object:
        return getattr(self.vcf, name)

    def __iter__(self) -> Iterator[object]:
        return iter(self.vcf)

    def __call__(self, *args: object, **kwargs: object) -> object:
        return self.vcf(*args, **kwargs)

    def close(self) -> None:
        self.counter.live -= 1
        self.vcf.close()


def test_a_regular_file_is_opened_once_for_its_header_and_once_for_its_records(
    inputs: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    split = split_by_chromosome(inputs["vcf"])
    counter = OpenCounter()
    monkeypatch.setattr(vcf_io, "VCF", counter)

    # Act
    run_with(inputs, "split", split)

    # Assert
    assert sorted(counter.paths) == sorted(str(path) for path in split for _ in "ab")


def test_regular_files_are_not_all_open_at_the_same_time(
    inputs: dict[str, Path], monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    split = split_by_chromosome(inputs["vcf"])
    counter = OpenCounter()
    monkeypatch.setattr(vcf_io, "VCF", counter)

    # Act
    run_with(inputs, "split", split)

    # Assert
    assert counter.peak == 1
    assert counter.live == 0


CHILD = "from pylinkdatagen.cli import app; app()"

# Runs the CLI with `VCF` wrapped to log each open and to fail on a second open of
# the stream, the second argument.
COUNTING_CHILD = """
import sys
from pylinkdatagen.cli import app
from pylinkdatagen.io.genotypes import vcf as vcf_io

log, stream, *args = sys.argv[1:]
real = vcf_io.VCF


def counting(path, *a, **k):
    with open(log, "a") as handle:
        handle.write(path + "\\n")
    if path == stream and open(log).read().splitlines().count(stream) > 1:
        raise RuntimeError("stream reopened")
    return real(path, *a, **k)


vcf_io.VCF = counting
app(args)
"""


def run_cli(
    args: Sequence[str], *, pass_fds: Sequence[int] = ()
) -> subprocess.CompletedProcess[str]:
    """Run the CLI in a child with a timeout, so a blocked open fails the test."""
    return subprocess.run(
        [sys.executable, "-c", CHILD, *args],
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
        pass_fds=pass_fds,
    )


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="needs named pipes (POSIX)")
def test_vcf_read_from_a_pipe_gives_the_outputs_of_the_file(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange
    vcf = inputs["vcf"]
    expected = outputs(run_with(inputs, "file", [vcf]))
    fifo = tmp_path / "stream.vcf"
    os.mkfifo(fifo)
    out = tmp_path / "pipe"
    args = run_args(inputs | {"vcf": fifo, "out": out})

    # A child process feeds the pipe, as a shell's process substitution would.
    writer = subprocess.Popen(["sh", "-c", 'cat "$0" > "$1"', str(vcf), str(fifo)])
    try:
        # Act
        result = run_cli(args)
        assert result.returncode == 0, result.stderr
        writer_status = writer.wait(timeout=30)
    finally:
        writer.kill()

    # Assert
    assert writer_status == 0
    assert outputs(out) == expected


@pytest.mark.skipif(not os.path.isdir("/dev/fd"), reason="needs /dev/fd")
def test_dev_fd_of_a_regular_file_is_read_as_a_stream(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange: a second open of /dev/fd/N can share the first one's offset
    expected = outputs(run_with(inputs, "file", [inputs["vcf"]]))
    out = tmp_path / "fd"
    with inputs["vcf"].open("rb") as handle:
        fd = handle.fileno()
        args = run_args(inputs | {"vcf": Path(f"/dev/fd/{fd}"), "out": out})

        # Act
        result = run_cli(args, pass_fds=[fd])

    # Assert
    assert result.returncode == 0, result.stderr
    assert outputs(out) == expected


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="needs named pipes (POSIX)")
def test_a_stream_is_opened_exactly_once(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange
    vcf = inputs["vcf"]
    fifo = tmp_path / "stream.vcf"
    os.mkfifo(fifo)
    log = tmp_path / "opens.log"
    args = run_args(inputs | {"vcf": fifo, "out": tmp_path / "once"})
    writer = subprocess.Popen(["sh", "-c", 'cat "$0" > "$1"', str(vcf), str(fifo)])

    try:
        # Act: a reopen by any route fails the child or hits the timeout
        result = subprocess.run(
            [sys.executable, "-c", COUNTING_CHILD, str(log), str(fifo), *args],
            capture_output=True,
            text=True,
            timeout=120,
            check=False,
        )
        writer.wait(timeout=30)
    finally:
        writer.kill()

    # Assert
    assert result.returncode == 0, result.stderr
    assert log.read_text().splitlines() == [str(fifo)]


def pipeline_config(inputs: dict[str, Path], **options: Any) -> RunConfig:
    return RunConfig(
        ped=inputs["ped"],
        vcfs=(inputs["vcf"],),
        annotation=inputs["annot"],
        pop="ALL",
        **options,
    )


def test_pipeline_issues_a_relatedness_warning_for_each_flagged_pair(
    tmp_path: Path,
) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, pedigree=WRONG_PEDIGREE)

    # Act
    with pytest.warns(RelatednessWarning) as warned:
        run_pipeline(pipeline_config(inputs))

    # Assert
    assert len(warned) == 3
    assert any("F P1 and F C1" in str(w.message) for w in warned)


def test_pipeline_issues_a_sex_check_warning_for_a_masked_individual(
    tmp_path: Path,
) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, pedigree=sex_unknown_pedigree("C1"))
    config = pipeline_config(inputs, regions=parse_regions("chrX"), binsize=0.0)

    # Act and assert
    with pytest.warns(SexCheckWarning, match="No calls are left for F C1"):
        run_pipeline(config)


def test_a_warning_is_printed_when_a_later_stage_stops_the_run(
    tmp_path: Path,
) -> None:
    # Arrange: C1 has no recorded sex, which warns, then the wrong pedigree stops the run
    pedigree = WRONG_PEDIGREE.replace("F C1 0 0 1 2", "F C1 0 0 0 2")
    inputs = make_inputs(tmp_path, pedigree=pedigree)
    args = run_args(inputs, "--relatedness-check", "fail")

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert isinstance(result.exception, InputError)
    assert "Warning: Individual F C1 " in result.stderr
    assert ".py:" not in result.stderr


def test_other_warnings_keep_their_category_and_origin() -> None:
    # Act
    with pytest.warns(FutureWarning, match="stand-in") as warned, clean_warnings():
        warnings.warn("stand-in", FutureWarning, stacklevel=1)

    # Assert
    assert warned[0].category is FutureWarning
    assert warned[0].filename == __file__


def sample_error_count(out: Path, iid: str) -> str:
    """The ME_Freq field of `MendelErrorsPerSample.txt` for one individual."""
    rows = (out / "MendelErrorsPerSample.txt").read_text().splitlines()
    return next(r.split("\t")[2] for r in rows if r.split("\t")[1] == iid)


@pytest.mark.divergence(38)
def test_masked_x_calls_add_nothing_to_the_individuals_error_count(
    tmp_path: Path,
) -> None:
    # Act
    _, warned = run_unknown_sex(tmp_path / "warn", "warn")
    _, kept = run_unknown_sex(tmp_path / "off", "off")

    # Assert: under warn only C1's one autosomal error counts; under off, r997's
    # rule adds its X heterozygotes
    assert sample_error_count(warned, "C1") == "1"
    assert int(sample_error_count(kept, "C1")) > 1


@pytest.mark.divergence(62)
@pytest.mark.parametrize("name", ["study genome.ped", "a*b.ped", "a;b.ped", "é.ped"])
def test_run_refuses_an_unsafe_pedigree_file_name_before_writing(
    tmp_path: Path, name: str
) -> None:
    # Arrange
    inputs = make_inputs(tmp_path)
    inputs["ped"] = inputs["ped"].rename(tmp_path / name)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code != 0
    assert not inputs["out"].exists()


@pytest.mark.divergence(62)
@pytest.mark.parametrize("name", ["my family.ped", "a*b.ped"])
def test_a_plink_only_run_accepts_any_pedigree_file_name(
    tmp_path: Path, name: str
) -> None:
    # Arrange
    inputs = make_inputs(tmp_path)
    inputs["ped"] = inputs["ped"].rename(tmp_path / name)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--prog", "plink"))

    # Assert
    assert result.exit_code == 0, result.output
    assert (inputs["out"] / "plink" / "plink.ped").exists()
    assert not (inputs["out"] / "merlin").exists()


@pytest.mark.divergence(62)
@pytest.mark.parametrize("name", ["my-fam.v2.ped", "-fam.ped"])
def test_run_accepts_a_pedigree_file_name_with_dots_and_dashes(
    tmp_path: Path, name: str
) -> None:
    # Arrange
    inputs = make_inputs(tmp_path)
    inputs["ped"] = inputs["ped"].rename(tmp_path / name)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    stem = name.removesuffix(".ped")
    assert (inputs["out"] / "merlin" / f"merlin_1_{stem}.ped").exists()


@pytest.mark.parametrize("text", ["", "\n\n"])
def test_run_stops_on_a_pedigree_without_individual(tmp_path: Path, text: str) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, pedigree=text)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert isinstance(result.exception, InputError)
    assert f"{inputs['ped']} holds no individual" in str(result.exception)


def test_run_stops_on_a_vcf_that_is_not_a_vcf(inputs: dict[str, Path]) -> None:
    # Arrange
    inputs["vcf"].write_text("not a vcf\n")

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert isinstance(result.exception, InputError)
    assert f"{inputs['vcf']} is not a readable VCF or BCF file" in str(result.exception)


@pytest.mark.divergence(64)
def test_run_warns_about_a_named_chromosome_without_a_marker(tmp_path: Path) -> None:
    # Arrange: the inputs hold markers on chromosome 1 and X only.
    inputs = make_inputs(tmp_path)
    args = run_args(inputs, "--regions", "chr1,chr5,chrX")

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 0, result.output
    assert (
        "Warning: no marker was selected on chromosome 5, "
        "so its MERLIN files were not written"
    ) in result.stderr
    assert not list((inputs["out"] / "merlin").glob("merlin_5_*"))


@pytest.mark.divergence(64)
def test_run_skips_the_files_of_a_named_chromosome_with_a_slot_and_no_marker(
    tmp_path: Path,
) -> None:
    # Arrange: X is named but the window holds no marker, so X has a slot and none selected.
    inputs = make_inputs(tmp_path)
    args = run_args(inputs, "--regions", "chr1,chrX:1-100")

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 0, result.output
    assert (
        "Warning: no marker was selected on chromosome X, so its MERLIN files were not"
        in result.stderr
    )
    assert not list((inputs["out"] / "merlin").glob("merlin_23_*"))
    assert list((inputs["out"] / "merlin").glob("merlin_1_*"))


def subfolder(parent: Path, name: str) -> Path:
    """A new folder under `parent`."""
    path = parent / name
    path.mkdir()
    return path


def selected_lines(inputs: dict[str, Path], *extra: str) -> list[str]:
    """Lines of `selectedSNPs.txt` after a `run` with the extra options."""
    called_with(inputs, *extra)
    return (inputs["out"] / "selectedSNPs.txt").read_text().splitlines()


def test_random_snp_with_one_seed_gives_one_selection(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange
    other = make_inputs(subfolder(tmp_path, "second"))

    # Act
    first = selected_lines(inputs, "--random-snp", "--seed", "7")
    second = selected_lines(other, "--random-snp", "--seed", "7")

    # Assert
    assert first == second


def test_random_snp_changes_the_selection_with_the_seed(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange
    other = make_inputs(subfolder(tmp_path, "second"))
    third = make_inputs(subfolder(tmp_path, "third"))

    # Act
    best = selected_lines(inputs)
    seed_one = selected_lines(other, "--random-snp", "--seed", "1")
    seed_two = selected_lines(third, "--random-snp", "--seed", "2")

    # Assert
    assert seed_one != seed_two
    assert seed_one != best


def test_random_snp_is_recorded_in_run_json_and_keeps_the_output_files(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange
    plain = make_inputs(subfolder(tmp_path, "plain"))
    called_with(plain)

    # Act
    called_with(inputs, "--random-snp")
    recorded = json.loads((inputs["out"] / "run.json").read_text())
    names = {name for name in outputs(inputs["out"])}

    # Assert
    assert (recorded["random_snp"], recorded["seed"]) == (True, 12345)
    assert names == set(outputs(plain["out"]))
    assert json.loads((plain["out"] / "run.json").read_text())["seed"] is None
    assert (inputs["out"] / "merlin" / "merlin_1_fam.ped").exists()


def test_seed_is_recorded_in_run_json(inputs: dict[str, Path]) -> None:
    # Act
    called_with(inputs, "--random-snp", "--seed", "-3")
    recorded = json.loads((inputs["out"] / "run.json").read_text())

    # Assert
    assert (recorded["random_snp"], recorded["seed"]) == (True, -3)


def test_seed_without_random_snp_is_a_usage_error(inputs: dict[str, Path]) -> None:
    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--seed", "5"))

    # Assert
    assert result.exit_code == 2, result.output
    assert not (inputs["out"] / "run.json").exists()


@pytest.mark.divergence(70)
def test_sex_from_x_option_is_recorded_and_leaves_thin_individuals_unknown(
    tmp_path: Path,
) -> None:
    # Arrange: C1 has unknown sex, and the run has far fewer than 500 X calls
    inputs = make_inputs(tmp_path, pedigree=UNKNOWN_SEX_PEDIGREE)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--sex-from-x"))

    # Assert
    assert result.exit_code == 0, result.output
    record = json.loads((inputs["out"] / "run.json").read_text())
    assert record["sex_from_x"] is True
    assert record["sex_inferred"] == []
    assert record["x_masked"] == [{"fid": "F", "iid": "C1"}]


def test_sex_from_x_is_off_by_default(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, pedigree=UNKNOWN_SEX_PEDIGREE)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    record = json.loads((inputs["out"] / "run.json").read_text())
    assert record["sex_from_x"] is False
    assert record["sex_inferred"] == []


SEX_FROM_X_PEDIGREE = "F P1 0 0 1 1\nF P2 0 0 2 1\nF C1 P1 P2 0 2\nF C2 P1 P2 0 2\n"
"""C1 is a son (one X, no heterozygous X call) and C2 a daughter, both sex 0."""


@pytest.mark.divergence(70)
def test_sex_from_x_sets_unknown_sexes_through_the_whole_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange: the 50 X sites are fewer than 500 calls, so lower the limit for the test
    monkeypatch.setattr(qc, "MIN_X_CALLS", 40)
    (tmp_path / "on").mkdir()
    (tmp_path / "off").mkdir()
    on = make_inputs(tmp_path / "on", pedigree=SEX_FROM_X_PEDIGREE)
    off = make_inputs(tmp_path / "off", pedigree=SEX_FROM_X_PEDIGREE)

    # Act
    result = CliRunner().invoke(app, run_args(on, "--sex-from-x", "--binsize", "0"))
    plain = CliRunner().invoke(app, run_args(off, "--binsize", "0"))

    # Assert
    assert result.exit_code == 0, result.output
    assert plain.exit_code == 0, plain.output
    record = json.loads((on["out"] / "run.json").read_text())
    sexes = {i["iid"]: i["sex"] for i in record["sex_inferred"]}
    assert sexes == {"C1": "male", "C2": "female"}
    assert record["x_masked"] == []
    assert "Note: --sex-from-x set the sex of F C1 to male (X heterozygosity" in (
        result.output
    )
    assert "Note: --sex-from-x set the sex of F C2 to female" in result.output
    merlin = next(on["out"].glob("merlin/merlin_1_*.ped")).read_text().splitlines()
    written = {line.split()[1]: line.split()[4] for line in merlin}
    assert (written["C1"], written["C2"]) == ("1", "2")
    unchanged = json.loads((off["out"] / "run.json").read_text())
    assert unchanged["sex_inferred"] == []
    assert {m["iid"] for m in unchanged["x_masked"]} == {"C1", "C2"}


def test_a_morgan_run_writes_the_morgan_folder_with_option_values(
    tmp_path: Path,
) -> None:
    # Arrange
    inputs = make_inputs(tmp_path)
    args = run_args(
        inputs,
        "--prog",
        "morgan",
        "--morgan-iterations",
        "500",
        "--morgan-burn-in",
        "5",
    )

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 0, result.output
    folder = inputs["out"] / "morgan"
    parameter_files = sorted(folder.glob("morgan_*.par"))
    assert parameter_files
    assert "set MC iterations 500\nset burn-in iterations 5\n" in (
        parameter_files[0].read_text()
    )
    assert (folder / "runmorgan.sh").exists()
    assert not (inputs["out"] / "merlin").exists()


def test_morgan_options_need_morgan_in_prog(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path)

    # Act
    result = CliRunner().invoke(
        app, run_args(inputs, "--prog", "plink", "--morgan-iterations", "10")
    )

    # Assert
    assert result.exit_code == 2
    assert "--prog includes morgan" in result.output


@pytest.mark.divergence(71)
@pytest.mark.parametrize(
    ("pedigree", "message"),
    [
        (PEDIGREE + "G P1 0 0 1 1\n", "individual P1 is in families F and G"),
        (PEDIGREE.replace("C2", "C#2"), "character # in its name"),
        (
            PEDIGREE + "F LONGNAME_NUMBER_ONE 0 0 1 1\nF LONGNAME_NUMBER_TWO 0 0 1 1\n",
            "same first 15 characters",
        ),
    ],
)
def test_a_morgan_run_stops_on_bad_names_before_writing_anything(
    tmp_path: Path, pedigree: str, message: str
) -> None:
    # Arrange
    inputs = make_inputs(tmp_path, pedigree=pedigree)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--prog", "morgan"))

    # Assert
    assert result.exit_code != 0
    assert message in " ".join(result.output.split())
    assert not inputs["out"].exists() or not list(inputs["out"].iterdir())
