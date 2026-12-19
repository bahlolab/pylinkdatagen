"""An array annotation from an Illumina manifest, and `run --finalreport` on a
Global Screening Array style FinalReport.

The fixtures in `tests/data/gsa/` are synthetic. The manifest has the layout of the
public GSA-24 v3.0 CSV (`[Heading]`, `[Assay]`, `[Controls]`), with probe names of
every kind that chip has: `rs123`, `GSA-rs123`, `rs123.1`, `exm123`, `kgp123` and
`1:103380393`. Marker `i` (0 to 23) lies on chromosome 1 at 1 Mb + 100 kb * i, with
Top alleles A/G or A/C, from a TOP or BOT probe.
"""

import json
import shutil
from collections.abc import Callable, Generator
from contextlib import contextmanager
from dataclasses import asdict
from pathlib import Path
from typing import TextIO

import polars as pl
import pytest
from typer.testing import CliRunner, Result

from pylinkdatagen.annot.manifest import (
    ManifestConfig,
    ManifestError,
    ManifestResult,
    build_from_manifest,
    count_manifest,
    read_manifest,
    reduce_shared_positions,
    select_markers,
    top_alleles,
)
from pylinkdatagen.annot.output import (
    ReportWriteError,
    count_lines,
    write_manifest_outputs,
)
from pylinkdatagen.cli import app
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.annotation_v2 import read_annotation_v2

DATA = Path(__file__).parent / "data" / "gsa"
PEDIGREE = "F P1 0 0 1 1\nF P2 0 0 2 1\nF C1 P1 P2 1 2\n"
OPTIONS = ("--sex-check", "off", "--relatedness-check", "off")
USABLE = 24
"""Markers on chromosome 1 with two Top alleles, a site and a frequency."""
ERROR_MARKER = "kgp1035"
"""The marker with a Mendel error in the FinalReport; its name is not an rs name."""


@pytest.fixture(scope="module")
def built() -> ManifestResult:
    config = ManifestConfig(
        manifests=(DATA / "manifest.csv",),
        sites=(DATA / "sites.tsv",),
        genetic_map=DATA / "map.txt",
        build="GRCh38",
        panel="synthetic",
        map_name="synthetic",
        frequencies="synthetic",
    )
    return build_from_manifest(config)


def test_the_reader_stops_at_the_controls_section() -> None:
    # Act
    probes = read_manifest(DATA / "manifest.csv")

    # Assert
    assert probes.height == 34
    assert "Non-Polymorphic" not in probes["Name"].to_list()


@pytest.mark.parametrize(
    ("name", "alleles"),
    [
        ("rs1000", ("A", "G")),  # TOP [A/G]
        ("GSA-rs1007", ("A", "G")),  # BOT [T/C], complemented
        ("rs1014.1", ("A", "C")),  # TOP [A/C]
        ("exm1021", ("A", "C")),  # BOT [T/G], complemented
    ],
)
def test_top_alleles_follow_the_probe_strand(
    name: str, alleles: tuple[str, str]
) -> None:
    # Arrange
    probes = read_manifest(DATA / "manifest.csv").filter(pl.col("Name") == name)

    # Act
    top = top_alleles(probes).row(0, named=True)

    # Assert
    assert (top["first"], top["second"]) == alleles
    assert (top["bracket_first"], top["bracket_second"]) == alleles


def test_probes_are_counted_by_the_kind_of_name(built: ManifestResult) -> None:
    # Act
    counts = built.counts["manifest.csv"]

    # Assert
    assert counts.probes == 34
    assert counts.names == {
        "rs": 11,
        "prefixed_rs": 6,
        "rs_probe": 4,
        "rs_other": 0,
        "exm": 5,
        "kgp": 4,
        "kg_position": 0,
        "position": 4,
        "other": 0,
    }
    assert counts.with_rs == 21
    assert counts.indels == 1
    assert counts.ambiguous == 2
    assert counts.duplicate_names == 0
    assert counts.duplicate_positions == 2
    assert counts.top_mismatch == 0


def test_every_probe_left_out_is_counted_once_with_its_reason(
    built: ManifestResult,
) -> None:
    # Act
    dropped = built.counts["manifest.csv"].dropped
    joined = built.union.dropped

    # Assert
    assert dropped["no_snv_alleles"] == 1
    assert dropped["off_autosomes_and_x_or_unplaced"] == 4  # Y, MT, XY and chr 0
    assert dropped["ambiguous"] == 2
    assert joined["no_site_at_position"] == 1
    assert joined["site_alleles_differ"] == 1
    left_out = (
        sum(dropped.values()) + sum(joined.values()) + built.union.reduced_markers
    )
    assert left_out == 34 - built.annotation.height


def test_a_marker_keeps_the_manifest_name_as_id_and_rs_as_rsid(
    built: ManifestResult,
) -> None:
    # Act
    frame = built.annotation.filter(pl.col("pos") > 1_000_000)

    # Assert
    names = dict(zip(frame["id"], frame["rsid"], strict=True))
    assert names["GSA-rs1007"] == "GSA-rs1007"
    assert names["rs1014.1"] is None
    assert names["exm1021"] is None
    assert names["1:1400000"] is None
    assert names["rs1042"] == "rs1042"


@pytest.mark.parametrize(
    ("name", "freq_b"),
    [
        ("rs1000", 0.1),  # forward ref A, alt G: the alt is allele B
        ("GSA-rs1007", 0.87),  # forward ref G, alt A: 1 minus the alt's
        ("rs1014.1", 0.16),  # forward ref T, alt G: the reverse of A/C
        ("exm1021", 0.81),  # forward ref G, alt T: the reverse of A/C, alt is A
    ],
)
def test_frequencies_are_those_of_top_allele_b_on_either_strand(
    built: ManifestResult, name: str, freq_b: float
) -> None:
    # Act
    row = built.annotation.filter(pl.col("id") == name).row(0, named=True)

    # Assert
    assert row["CEU"] == pytest.approx(freq_b)


def test_genetic_positions_are_interpolated_from_the_map(built: ManifestResult) -> None:
    # Arrange: the map gives 1 cM per Mb from 0 cM at 0.5 Mb.

    # Act
    row = built.annotation.filter(pl.col("id") == "GSA-rs1007").row(0, named=True)

    # Assert
    assert row["cm"] == pytest.approx(0.6)


def test_the_annotation_is_an_array_annotation_with_provenance(
    tmp_path: Path,
) -> None:
    # Arrange
    out = tmp_path / "gsa.tsv.gz"

    # Act
    result = CliRunner().invoke(
        app,
        [
            "annot", "from-manifest", "--manifest", str(DATA / "manifest.csv"),
            str(DATA / "sites.tsv"), "--map", str(DATA / "map.txt"),
            "--out", str(out), "--report", str(tmp_path / "counts.json"),
        ],
    )  # fmt: skip

    # Assert
    assert result.exit_code == 0, result.output
    markers, header = read_annotation_v2(out)
    assert markers.frame["ref"].null_count() == markers.frame.height
    assert markers.frame["alt"].null_count() == markers.frame.height
    assert header.meta["build"] == "GRCh38"
    assert header.meta["manifest"] == "manifest.csv"
    assert len(header.meta["manifest_sha256"]) == 64
    assert header.populations == ("ALL", "EUR", "CEU")
    counts = json.loads((tmp_path / "counts.json").read_text())
    assert counts["manifests"]["manifest.csv"]["with_rs"] == 21
    assert "Wrote 24 markers" in result.output


def test_a_manifest_on_another_build_is_a_stop() -> None:
    # Act and assert
    with pytest.raises(InputError, match="manifest is on build 38, not GRCh37"):
        select_markers(read_manifest(DATA / "manifest.csv"), "GRCh37")


def test_the_output_name_must_end_in_gz(tmp_path: Path) -> None:
    # Act
    result = CliRunner().invoke(
        app,
        [
            "annot", "from-manifest", "--manifest", str(DATA / "manifest.csv"),
            str(DATA / "sites.tsv"), "--map", str(DATA / "map.txt"),
            "--out", str(tmp_path / "gsa.tsv"),
        ],
    )  # fmt: skip

    # Assert
    assert result.exit_code != 0
    assert "must end in .gz" in result.output


@pytest.fixture
def route(tmp_path: Path) -> dict[str, Path]:
    annot = tmp_path / "gsa.tsv.gz"
    built = CliRunner().invoke(
        app,
        [
            "annot", "from-manifest", "--manifest", str(DATA / "manifest.csv"),
            str(DATA / "sites.tsv"), "--map", str(DATA / "map.txt"),
            "--out", str(annot),
        ],
    )  # fmt: skip
    assert built.exit_code == 0, built.output
    reports = tmp_path / "reports"
    reports.mkdir()
    shutil.copy(DATA / "FinalReport.txt", reports / "GSA_FinalReport.txt")
    ped = tmp_path / "fam.ped"
    ped.write_text(PEDIGREE)
    return {"annot": annot, "reports": reports, "ped": ped, "out": tmp_path / "out"}


def run_route(route: dict[str, Path]) -> Result:
    return CliRunner().invoke(
        app,
        [
            "run", "--ped", str(route["ped"]), "--finalreport",
            f"{route['reports']}/", "--annot", str(route["annot"]),
            "--pop", "CEU", "--out", str(route["out"]), *OPTIONS,
        ],
    )  # fmt: skip


def test_the_run_reads_gsa_probes_that_are_not_rs_names(
    route: dict[str, Path],
) -> None:
    # Act
    result = run_route(route)

    # Assert: all 24 usable markers match, and 20 of their names are not `rs123`.
    assert result.exit_code == 0, result.output
    summary = json.loads((route["out"] / "run.json").read_text())
    assert summary["input_type"] == "FinalReport"
    assert summary["finalreport"]["matched"] == USABLE
    assert summary["markers"]["called"] == USABLE
    assert summary["annotation"]["build"] == "GRCh38"


def test_a_mendel_error_at_a_non_rs_marker_is_found(route: dict[str, Path]) -> None:
    # Act
    result = run_route(route)

    # Assert
    assert result.exit_code == 0, result.output
    errors = (route["out"] / "MendelErrors.txt").read_text()
    assert ERROR_MARKER in errors
    summary = json.loads((route["out"] / "run.json").read_text())
    assert summary["mendel_errors"] == 1
    assert summary["markers"]["after_mendel"] == USABLE - 1


def test_reported_snps_the_annotation_lacks_are_counted_or_skipped(
    route: dict[str, Path],
) -> None:
    # Act
    result = run_route(route)

    # Assert: the report names 29 SNPs that are rs-like or in the annotation. Five
    # are not in the annotation: rs5002 (ambiguous), rs5004 and rs5005 (no usable
    # site), and rs5007 and rs5008 (MT and XY). GSA-rs5003 (ambiguous), exm5006 (Y)
    # and the indel rs5001 are not counted, and GSA-rs5010 is in the annotation but
    # not in the report.
    assert result.exit_code == 0, result.output
    report = json.loads((route["out"] / "run.json").read_text())["finalreport"]
    assert report["snps_in_reports"] == 29
    assert report["absent_from_annotation"] == 5
    assert report["absent_from_reports"] == 0


def test_outputs_name_markers_by_the_manifest_name(
    route: dict[str, Path],
) -> None:
    # Act
    result = run_route(route)

    # Assert
    assert result.exit_code == 0, result.output
    rows = [
        line.split("\t")
        for line in (route["out"] / "orderedSNPs.txt").read_text().splitlines()
    ]
    by_name = {row[1]: row for row in rows if len(row) > 8}
    assert by_name["GSA-rs1007"][7] == "GSA-rs1007"
    assert by_name["exm1021"][7] == "NA"
    plink = (route["out"] / "plink" / "plink.map").read_text()
    assert "exm1021" in plink
    assert "1:2600000" in plink


def second_version(tmp_path: Path) -> Path:
    """A second manifest, as a later chip version might be: it lacks `rs1000` and
    `kgp1035`, renames `exm1063` to `GSA-rs6001`, and gives `exm1021` another position."""
    lines = (DATA / "manifest.csv").read_text().splitlines()
    kept = [x for x in lines if not x.startswith(("rs1000-", "kgp1035-", "exm1063-"))]
    kept = [
        x.replace(",1300000,", ",1300001,") if x.startswith("exm1021-") else x
        for x in kept
    ]
    template = next(x for x in lines if x.startswith("exm1063-"))
    new = template.replace("exm1063", "GSA-rs6001")
    kept.insert(kept.index("[Controls]"), new)
    path = tmp_path / "manifest_v2.csv"
    path.write_text("\n".join(kept) + "\n")
    return path


@pytest.fixture
def union(tmp_path: Path) -> ManifestResult:
    config = ManifestConfig(
        manifests=(DATA / "manifest.csv", second_version(tmp_path)),
        sites=(DATA / "sites.tsv",),
        genetic_map=DATA / "map.txt",
        build="GRCh38",
        panel="synthetic",
        map_name="synthetic",
        frequencies="synthetic",
    )
    return build_from_manifest(config)


def test_several_manifests_give_the_union_of_their_markers(
    union: ManifestResult,
) -> None:
    # Act
    ids = set(union.annotation["id"])

    # Assert: markers of one manifest only stay, and so do those in both. `rs1000`
    # is only in the first manifest, so `GSA-rs5010` at its position stays instead.
    assert {"GSA-rs5010", "kgp1035", "GSA-rs6001", "GSA-rs1007"} <= ids
    assert union.union.in_manifests == {1: 4, 2: 23}


def test_a_name_that_changes_place_between_manifests_is_left_out(
    union: ManifestResult,
) -> None:
    # Assert
    assert union.union.conflicting_names == 1
    assert "exm1021" not in set(union.annotation["id"])


def test_the_header_lists_every_manifest_with_its_checksum(
    union: ManifestResult,
) -> None:
    # Act
    meta = union.meta

    # Assert
    assert meta["manifest"] == "manifest.csv,manifest_v2.csv"
    assert len(meta["manifest_sha256"].split(",")) == 2


def test_manifests_with_the_same_file_name_are_a_stop() -> None:
    # Arrange
    config = ManifestConfig(
        manifests=(DATA / "manifest.csv", DATA / "manifest.csv"),
        sites=(DATA / "sites.tsv",),
        genetic_map=DATA / "map.txt",
        build="GRCh38",
        panel="synthetic",
        map_name="synthetic",
        frequencies="synthetic",
    )

    # Act and assert
    with pytest.raises(InputError, match="different file names"):
        build_from_manifest(config)


def edited_manifest(
    tmp_path: Path,
    name: str,
    edits: dict[str, dict[int, str]],
    extra: tuple[str, ...] = (),
) -> Path:
    """A copy of the fixture manifest with fields replaced by probe `Name` and column
    index, and `extra` lines added to the end of the assay rows."""
    out = []
    for line in (DATA / "manifest.csv").read_text().splitlines():
        fields = line.split(",")
        if len(fields) > 10 and fields[1] in edits:
            for index, value in edits[fields[1]].items():
                fields[index] = value
            line = ",".join(fields)
        if line == "[Controls]":
            out.extend(extra)
        out.append(line)
    path = tmp_path / name
    path.write_text("\n".join(out) + "\n")
    return path


def build_with(manifests: tuple[Path, ...]) -> ManifestResult:
    return build_from_manifest(
        ManifestConfig(
            manifests=manifests,
            sites=(DATA / "sites.tsv",),
            genetic_map=DATA / "map.txt",
            build="GRCh38",
            panel="synthetic",
            map_name="synthetic",
            frequencies="synthetic",
        )
    )


def test_a_name_placed_off_the_autosomes_by_another_manifest_is_left_out(
    tmp_path: Path,
) -> None:
    # Arrange: the second manifest puts three names on Y, XY and chromosome 0, where
    # `select_markers` drops them, while the first keeps them on chromosome 1.
    moved = {"rs1000": "Y", "GSA-rs1007": "XY", "rs1014.1": "0"}
    other = edited_manifest(tmp_path, "m2.csv", {n: {9: c} for n, c in moved.items()})

    # Act
    result = build_with((DATA / "manifest.csv", other))

    # Assert
    assert not set(moved) & set(result.annotation["id"])
    assert result.union.conflicting_names == len(moved)
    assert result.union.in_manifests == {2: 24}  # 27 kept by the first, less 3


def test_a_prefixed_name_at_the_position_of_its_rs_name_is_left_out(
    tmp_path: Path,
) -> None:
    # Arrange: `GSA-rs1000` as well as `rs1000`, at the same position.
    lines = (DATA / "manifest.csv").read_text().splitlines()
    template = next(x for x in lines if x.startswith("rs1000-"))
    twin = template.replace("rs1000", "GSA-rs1000")
    path = edited_manifest(tmp_path, "twin.csv", {}, extra=(twin,))

    # Act
    result = build_with((path,))
    text = "\n".join(count_lines(result))

    # Assert: the plain rs name stays, and the left out copy is counted.
    ids = set(result.annotation["id"])
    assert "rs1000" in ids
    assert "GSA-rs1000" not in ids
    assert result.union.reduced_markers == 2  # the fixture has GSA-rs5010 at rs1000
    assert "copies of another marker at the same position and alleles: 2" in text
    assert asdict(result.union)["reduced_markers"] == 2
    rsids = result.annotation["rsid"].drop_nulls()
    assert rsids.n_unique() == rsids.len()


def marker_rows(*rows: tuple[str, int, str, str, int]) -> pl.DataFrame:
    return pl.DataFrame(
        rows,
        schema=["id", "pos", "allele_a", "allele_b", "manifests"],
        orient="row",
    ).with_columns(pl.lit("1").alias("chrom"))


def test_the_kept_name_is_the_most_held_then_a_plain_rs_name_then_the_first() -> None:
    # Arrange: copies of one SNP at four positions.
    markers = marker_rows(
        ("GSA-rs1", 100, "A", "G", 4),  # the most manifests beats a plain rs name
        ("rs1", 100, "A", "G", 1),
        ("b-rs2", 200, "A", "C", 2),
        ("rs2", 200, "A", "C", 2),  # a tie in manifests: the plain rs name
        ("z-rs3", 300, "C", "T", 2),
        ("y-rs3", 300, "C", "T", 2),  # a tie in both: the first by name
        ("kgp4", 400, "A", "G", 1),  # alone
    )

    # Act
    kept, reduced = reduce_shared_positions(markers)

    # Assert: the order of the markers is kept.
    assert kept["id"].to_list() == ["GSA-rs1", "rs2", "y-rs3", "kgp4"]
    assert reduced == 3


def test_markers_at_one_position_with_different_alleles_are_all_kept() -> None:
    # Arrange
    markers = marker_rows(("rs1", 100, "A", "G", 1), ("rs2", 100, "A", "C", 1))

    # Act
    kept, reduced = reduce_shared_positions(markers)

    # Assert
    assert kept["id"].to_list() == ["rs1", "rs2"]
    assert reduced == 0


def test_a_name_held_by_more_manifests_is_kept_over_its_copy(tmp_path: Path) -> None:
    # Arrange: manifest 1 holds `GSA-rs1000` and `A-rs1000` in place of rs1000,
    # and manifest 2 holds `GSA-rs1000` only.
    lines = (DATA / "manifest.csv").read_text().splitlines()
    template = next(x for x in lines if x.startswith("rs1000-"))
    one = edited_manifest(
        tmp_path,
        "m1.csv",
        {"rs1000": {1: "GSA-rs1000"}},
        extra=(template.replace("rs1000", "A-rs1000"),),
    )
    two = edited_manifest(tmp_path, "m2.csv", {"rs1000": {1: "GSA-rs1000"}})

    # Act
    result = build_with((one, two))

    # Assert
    ids = set(result.annotation["id"])
    assert "GSA-rs1000" in ids
    assert "A-rs1000" not in ids


def test_blank_lines_before_the_controls_are_not_probe_rows(tmp_path: Path) -> None:
    # Arrange
    path = edited_manifest(tmp_path, "blank.csv", {}, extra=("", ""))

    # Act
    probes = read_manifest(path)

    # Assert
    assert probes.height == 34
    assert probes["Name"].null_count() == 0


def test_a_snv_on_a_plus_strand_probe_is_counted_under_its_own_reason(
    tmp_path: Path,
) -> None:
    # Arrange
    path = edited_manifest(tmp_path, "plus.csv", {"rs1000": {2: "PLUS"}})
    probes = read_manifest(path)

    # Act
    _, dropped, _ = select_markers(probes, "GRCh38")

    # Assert
    assert dropped["unsupported_strand"] == 1
    assert dropped["no_snv_alleles"] == 1  # the insertion or deletion only


def test_a_build_mismatch_names_the_manifest_file(tmp_path: Path) -> None:
    # Arrange
    manifest = DATA / "manifest.csv"
    args = [
        "annot", "from-manifest", str(DATA / "sites.tsv"), "--manifest", str(manifest),
        "--map", str(DATA / "map.txt"), "--out", str(tmp_path / "a.tsv.gz"),
        "--build", "GRCh37", "--panel", "p", "--map-name", "m", "--frequencies", "f",
    ]  # fmt: skip

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 2
    assert "manifest.csv" in result.output
    assert "not GRCh37" in result.output


@pytest.mark.parametrize("missing", ["--panel", "--map-name", "--frequencies"])
def test_a_grch37_build_needs_its_own_header_descriptions(
    tmp_path: Path, missing: str
) -> None:
    # Arrange
    given = {"--panel": "p", "--map-name": "m", "--frequencies": "f"}
    del given[missing]
    args = [
        "annot", "from-manifest", str(DATA / "sites.tsv"),
        "--manifest", str(DATA / "manifest.csv"), "--map", str(DATA / "map.txt"),
        "--out", str(tmp_path / "a.tsv.gz"), "--build", "GRCh37",
        *(x for pair in given.items() for x in pair),
    ]  # fmt: skip

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 2
    assert f"give {missing}" in result.output


def test_rows_with_a_name_that_is_neither_rs_like_nor_a_marker_are_counted(
    route: dict[str, Path],
) -> None:
    # Arrange: two names that the annotation does not have and that are not rs IDs.
    report = route["reports"] / "GSA_FinalReport.txt"
    lines = report.read_text().splitlines()
    extra = [
        line.replace("rs1000\t", f"{name}\t", 1)
        for name in ("Unknown-1", "Unknown-2")
        for line in lines
        if line.startswith("rs1000\t")
    ]
    report.write_text("\n".join([*lines, *extra]) + "\n")

    # Act
    result = run_route(route)

    # Assert
    assert result.exit_code == 0, result.output
    summary = json.loads((route["out"] / "run.json").read_text())
    assert summary["finalreport"]["skipped_names"] == 4  # 2 in the fixture, 2 added
    assert "neither rs" not in result.output  # recorded, not warned


def split_reports(route: dict[str, Path], without: str, sample: str) -> None:
    """One FinalReport per sample, with the rows of SNP `without` left out of `sample`'s,
    as if that sample was genotyped on a chip version that lacks the SNP."""
    lines = (DATA / "FinalReport.txt").read_text().splitlines()
    start = lines.index("[Data]") + 2
    head, rows = lines[:start], lines[start:]
    for who in ("P1", "P2", "C1"):
        mine = [r for r in rows if r.split("\t")[1] == who]
        if who == sample:
            mine = [r for r in mine if r.split("\t")[0] != without]
        (route["reports"] / f"{who}_FinalReport.txt").write_text(
            "\n".join([*head, *mine]) + "\n"
        )
    (route["reports"] / "GSA_FinalReport.txt").unlink()


def test_samples_from_different_chip_versions_need_common_snps(
    route: dict[str, Path],
) -> None:
    # Arrange: C1 was typed on a version without `kgp1035`.
    split_reports(route, "kgp1035", "C1")

    # Act
    stopped = run_route(route)

    # Assert
    assert isinstance(stopped.exception, InputError)
    assert "Samples have different sets of SNPs" in str(stopped.exception)


def test_common_snps_runs_on_the_markers_every_version_has(
    route: dict[str, Path],
) -> None:
    # Arrange
    split_reports(route, "kgp1035", "C1")

    # Act
    result = CliRunner().invoke(
        app,
        [
            "run", "--ped", str(route["ped"]), "--finalreport",
            f"{route['reports']}/", "--annot", str(route["annot"]),
            "--pop", "CEU", "--out", str(route["out"]), "--common-snps", *OPTIONS,
        ],
    )  # fmt: skip

    # Assert
    assert result.exit_code == 0, result.output
    summary = json.loads((route["out"] / "run.json").read_text())
    assert summary["markers"]["called"] == USABLE - 1
    assert "left out" in result.stderr


def test_blank_lines_inside_the_assay_rows_do_not_cut_off_the_last_probes(
    tmp_path: Path,
) -> None:
    # Arrange: a blank line and a `,,` line before the last probes of the section.
    lines = (DATA / "manifest.csv").read_text().splitlines()
    first = next(i for i, x in enumerate(lines) if x.startswith("rs1000-"))
    lines[first + 2 : first + 2] = ["", ",,"]
    path = tmp_path / "gaps.csv"
    path.write_text("\n".join(lines) + "\n")

    # Act
    probes = read_manifest(path)

    # Assert
    assert probes.height == 34
    assert probes["Name"].null_count() == 0
    assert (
        probes["Name"].to_list()
        == read_manifest(DATA / "manifest.csv")["Name"].to_list()
    )


def test_a_name_repeated_in_one_manifest_is_left_out_of_the_union(
    tmp_path: Path,
) -> None:
    # Arrange: the second manifest holds rs1000 twice, the first once.
    lines = (DATA / "manifest.csv").read_text().splitlines()
    twin = next(x for x in lines if x.startswith("rs1000-"))
    repeated = edited_manifest(tmp_path, "m2.csv", {}, extra=(twin,))

    # Act
    result = build_with((DATA / "manifest.csv", repeated))

    # Assert
    assert "rs1000" not in set(result.annotation["id"])
    assert result.union.repeated_names == 1
    assert result.union.conflicting_names == 0
    assert "repeats them: 1" in "\n".join(count_lines(result))


def test_a_plus_strand_probe_without_top_alleles_does_not_conflict_with_a_top_one(
    tmp_path: Path,
) -> None:
    # Arrange: rs1000 is on a PLUS strand in the second manifest, at the same place.
    plus = edited_manifest(tmp_path, "m2.csv", {"rs1000": {2: "PLUS"}})

    # Act
    result = build_with((DATA / "manifest.csv", plus))

    # Assert: the first manifest's copy is kept, and nothing is a conflict.
    assert "rs1000" in set(result.annotation["id"])
    assert result.union.conflicting_names == 0


def test_a_plus_strand_probe_at_another_position_still_conflicts(
    tmp_path: Path,
) -> None:
    # Arrange
    moved = edited_manifest(tmp_path, "m2.csv", {"rs1000": {2: "PLUS", 10: "1000001"}})

    # Act
    result = build_with((DATA / "manifest.csv", moved))

    # Assert
    assert "rs1000" not in set(result.annotation["id"])
    assert result.union.conflicting_names == 1


def test_a_minus_strand_probe_with_the_complement_bases_does_not_conflict(
    tmp_path: Path,
) -> None:
    # Arrange: rs1000 is TOP [A/G]; on the minus strand the same SNV reads [T/C].
    minus = edited_manifest(tmp_path, "m2.csv", {"rs1000": {2: "MINUS", 3: "[T/C]"}})

    # Act
    result = build_with((DATA / "manifest.csv", minus))

    # Assert
    assert "rs1000" in set(result.annotation["id"])
    assert result.union.conflicting_names == 0


@pytest.mark.parametrize("strand", ["PLUS", "MINUS"])
def test_a_plus_or_minus_probe_with_other_bases_conflicts_with_a_top_one(
    tmp_path: Path, strand: str
) -> None:
    # Arrange: [A/C] and its complement [T/G] are both unlike the Top pair A/G.
    other = edited_manifest(tmp_path, "m2.csv", {"rs1000": {2: strand, 3: "[A/C]"}})

    # Act
    result = build_with((DATA / "manifest.csv", other))

    # Assert
    assert "rs1000" not in set(result.annotation["id"])
    assert result.union.conflicting_names == 1


def test_a_probe_with_an_empty_strand_is_counted_as_having_no_alleles(
    tmp_path: Path,
) -> None:
    # Arrange
    path = edited_manifest(tmp_path, "blank.csv", {"rs1000": {2: ""}})
    probes = read_manifest(path)

    # Act
    _, dropped, _ = select_markers(probes, "GRCh38")

    # Assert
    assert dropped["unsupported_strand"] == 0
    assert dropped["no_snv_alleles"] == 2  # the blank strand and the insertion


def test_a_failure_inside_the_annotation_writer_leaves_no_new_file(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange: the real writer starts its `.part` file, then fails part-way.
    @contextmanager
    def cut_off(path: Path, *, compress: bool) -> Generator[TextIO]:
        path.write_bytes(b"partial")
        raise OSError("disk full")
        yield  # pragma: no cover

    monkeypatch.setattr("pylinkdatagen.io.output.open_text", cut_off)
    out, report = tmp_path / "gsa.tsv.gz", tmp_path / "r.json"

    # Act
    result = CliRunner().invoke(
        app, from_manifest_args(tmp_path, out, "--report", str(report))
    )

    # Assert
    assert result.exit_code == 2
    assert "--out" in result.output
    assert list(tmp_path.iterdir()) == []


def test_a_report_that_cannot_be_written_leaves_an_older_annotation_and_no_part_file(
    tmp_path: Path,
) -> None:
    # Arrange: the report path is a folder, which the write fails on.
    result = build_with((DATA / "manifest.csv",))
    out, report = tmp_path / "gsa.tsv.gz", tmp_path / "r.json"
    out.write_bytes(b"older")
    report.mkdir()

    # Act
    with pytest.raises(ReportWriteError):
        write_manifest_outputs(out, report, result)

    # Assert
    assert out.read_bytes() == b"older"
    assert sorted(p.name for p in tmp_path.iterdir()) == ["gsa.tsv.gz", "r.json"]


def test_the_report_is_written_through_a_symlink(tmp_path: Path) -> None:
    # Arrange
    result = build_with((DATA / "manifest.csv",))
    target = tmp_path / "target.json"
    target.write_text("older")
    link = tmp_path / "link.json"
    link.symlink_to(target)
    out = tmp_path / "gsa.tsv.gz"

    # Act
    write_manifest_outputs(out, link, result)

    # Assert
    assert link.is_symlink()
    assert json.loads(target.read_text())["union"]
    assert out.exists()
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "gsa.tsv.gz",
        "link.json",
        "target.json",
    ]


def test_a_stale_part_file_is_overwritten_and_gone_after_a_run(
    tmp_path: Path,
) -> None:
    # Arrange
    result = build_with((DATA / "manifest.csv",))
    out = tmp_path / "gsa.tsv.gz"
    (tmp_path / "gsa.tsv.gz.part").write_bytes(b"killed run")

    # Act
    write_manifest_outputs(out, None, result)

    # Assert
    assert [p.name for p in tmp_path.iterdir()] == ["gsa.tsv.gz"]


def test_a_top_probe_and_two_plus_probes_with_unequal_bases_conflict(
    tmp_path: Path,
) -> None:
    # Arrange: TOP [A/G], PLUS [A/G] and PLUS [T/C] cannot all be one SNV.
    plus_same = edited_manifest(tmp_path, "m2.csv", {"rs1000": {2: "PLUS"}})
    plus_other = edited_manifest(
        tmp_path, "m3.csv", {"rs1000": {2: "PLUS", 3: "[T/C]"}}
    )

    # Act
    result = build_with((DATA / "manifest.csv", plus_same, plus_other))

    # Assert
    assert "rs1000" not in set(result.annotation["id"])
    assert result.union.conflicting_names == 1


def test_a_plus_probe_and_a_minus_probe_with_complement_bases_are_accepted(
    tmp_path: Path,
) -> None:
    # Arrange: PLUS [A/G] and MINUS [T/C] are the same forward pair.
    plus = edited_manifest(tmp_path, "m2.csv", {"rs1000": {2: "PLUS"}})
    minus = edited_manifest(tmp_path, "m3.csv", {"rs1000": {2: "MINUS", 3: "[T/C]"}})

    # Act
    result = build_with((DATA / "manifest.csv", plus, minus))

    # Assert
    assert "rs1000" in set(result.annotation["id"])
    assert result.union.conflicting_names == 0


def test_a_strand_of_spaces_is_counted_as_having_no_alleles(tmp_path: Path) -> None:
    # Arrange
    path = edited_manifest(tmp_path, "space.csv", {"rs1000": {2: " "}})

    # Act
    _, dropped, _ = select_markers(read_manifest(path), "GRCh38")

    # Assert
    assert dropped["unsupported_strand"] == 0
    assert dropped["no_snv_alleles"] == 2


def test_a_successful_write_leaves_the_report_and_the_annotation_only(
    tmp_path: Path,
) -> None:
    # Arrange
    out, report = tmp_path / "gsa.tsv.gz", tmp_path / "r.json"

    # Act
    result = CliRunner().invoke(
        app, from_manifest_args(tmp_path, out, "--report", str(report))
    )

    # Assert
    assert result.exit_code == 0
    assert out.exists()
    assert report.exists()
    assert sorted(p.name for p in tmp_path.iterdir()) == ["gsa.tsv.gz", "r.json"]


def test_a_probe_without_a_build_is_counted_as_dropped(tmp_path: Path) -> None:
    # Arrange
    path = edited_manifest(tmp_path, "nobuild.csv", {"rs1000": {8: ""}})
    probes = read_manifest(path)

    # Act
    markers, dropped, _ = select_markers(probes, "GRCh38")

    # Assert: the other probes decide the build.
    assert dropped["no_genome_build"] == 1
    assert "rs1000" not in markers["id"].to_list()


def test_a_manifest_with_no_build_at_all_is_a_stop() -> None:
    # Arrange
    probes = read_manifest(DATA / "manifest.csv").with_columns(
        pl.lit("").alias("GenomeBuild")
    )

    # Act and assert
    with pytest.raises(ManifestError, match="no GenomeBuild"):
        select_markers(probes, "GRCh38")


def test_a_manifest_name_with_a_comma_is_refused(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "GSA,v3.csv"
    shutil.copy(DATA / "manifest.csv", path)

    # Act and assert
    with pytest.raises(ManifestError, match="contains a comma"):
        build_with((path,))


def test_a_sites_table_without_frequency_columns_is_a_stop(tmp_path: Path) -> None:
    # Arrange
    sites = tmp_path / "bare.tsv"
    sites.write_text("chrom\tpos\tid\tref\talt\nchr1\t1000000\trs0\tA\tG\n")
    config = ManifestConfig(
        manifests=(DATA / "manifest.csv",),
        sites=(sites,),
        genetic_map=DATA / "map.txt",
        build="GRCh38",
        panel="synthetic",
        map_name="synthetic",
        frequencies="synthetic",
    )

    # Act
    with pytest.raises(ManifestError, match="no frequency columns") as raised:
        build_from_manifest(config)

    # Assert
    assert raised.value.param_hint == "SITES"


def test_a_bad_genetic_map_is_blamed_on_the_map_option(tmp_path: Path) -> None:
    # Arrange
    bad = tmp_path / "bad_map.txt"
    bad.write_text("a b c\n1 2 3\n")
    args = from_manifest_args(tmp_path, tmp_path / "gsa.tsv.gz")
    args[args.index("--map") + 1] = str(bad)

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 2
    assert "--map" in result.output


def test_a_bad_male_map_is_blamed_on_the_male_map_option(tmp_path: Path) -> None:
    # Arrange
    bad = tmp_path / "bad_male.txt"
    bad.write_text("a b c\n1 2 3\n")
    args = from_manifest_args(tmp_path, tmp_path / "gsa.tsv.gz", "--male-map", str(bad))

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 2
    assert "--male-map" in result.output


def test_the_kept_name_counts_manifests_that_hold_it_not_those_that_kept_it(
    tmp_path: Path,
) -> None:
    # Arrange: manifest 1 holds `GSA-rs1000` and `A-rs1000` at one SNP.
    # Manifest 2 holds `GSA-rs1000` as a PLUS probe, which is not kept there.
    lines = (DATA / "manifest.csv").read_text().splitlines()
    template = next(x for x in lines if x.startswith("rs1000-"))
    one = edited_manifest(
        tmp_path,
        "m1.csv",
        {"rs1000": {1: "A-rs1000"}},
        extra=(template.replace("rs1000", "GSA-rs1000"),),
    )
    two = edited_manifest(tmp_path, "m2.csv", {"rs1000": {1: "GSA-rs1000", 2: "PLUS"}})

    # Act
    result = build_with((one, two))

    # Assert: `GSA-rs1000` is held by two manifests though kept by one, and wins.
    ids = set(result.annotation["id"])
    assert "GSA-rs1000" in ids
    assert "A-rs1000" not in ids


def test_ambiguous_probes_are_counted_from_the_snp_bases_on_any_strand(
    tmp_path: Path,
) -> None:
    # Arrange: a PLUS strand probe with an A/T SNP has no Top alleles.
    path = edited_manifest(tmp_path, "plus_at.csv", {"rs1000": {2: "PLUS", 3: "[A/T]"}})
    expected = count_manifest(read_manifest(DATA / "manifest.csv"))["ambiguous"]

    # Act
    counts = count_manifest(read_manifest(path))

    # Assert
    assert counts["ambiguous"] == expected + 1


PANEL_VCF = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=3000000>\n"
    '##INFO=<ID=AF,Number=A,Type=Float,Description="ALT allele frequency">\n'
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Structural variant type">\n'
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
    '##ALT=<ID=DEL,Description="Deletion">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    "chr1\t1000000\t.\tA\tG\t.\t.\tAF=0.1\n"
    "chr1\t1000000\t.\tA\tAT\t.\t.\tAF=0.02\n"
    "chr1\t1150000\t.\tG\t<DEL>\t.\t.\tSVTYPE=DEL;END=1250000;AF=0.2\n"
)
"""An indel at marker rs1000's position, and a common deletion over the markers at
1.2 Mb (1:1200000 is the third marker, `rs1014.1`)."""


CN0_PANEL_VCF = PANEL_VCF.replace(
    "G\t<DEL>\t.\t.\tSVTYPE=DEL;END=1250000;AF=0.2",
    "G\t<CN2>,<CN0>\t.\t.\tSVTYPE=CNV;END=1250000;AF=0.1,0.2",
)
"""PANEL_VCF with the common deletion written as a phase 3 `<CN0>` allele of a
copy-number record."""


def panel_route(
    tmp_path: Path, *extra: str, panel_text: str = PANEL_VCF
) -> tuple[Result, Path]:
    tmp_path.mkdir(exist_ok=True)
    panel = tmp_path / "panel.vcf"
    panel.write_text(panel_text)
    out = tmp_path / "gsa.tsv.gz"
    result = CliRunner().invoke(
        app,
        [
            "annot", "from-manifest", "--manifest", str(DATA / "manifest.csv"),
            str(DATA / "sites.tsv"), "--map", str(DATA / "map.txt"),
            "--out", str(out), "--panel-vcf", str(panel), *extra,
        ],
    )  # fmt: skip
    return result, out


def annotation_ids(path: Path) -> set[str]:
    return set(read_annotation_v2(path)[0].frame["id"])


def test_a_marker_at_a_panel_conflict_gets_no_frequency(tmp_path: Path) -> None:
    # Arrange: rs1000 and GSA-rs5010 share a position (1 Mb) with an indel, and
    # rs1014.1 (1.2 Mb) sits inside a deletion with AF 0.2.

    # Act
    result, out = panel_route(tmp_path)

    # Assert
    assert result.exit_code == 0, result.output
    ids = annotation_ids(out)
    assert "rs1000" not in ids
    assert "GSA-rs5010" not in ids
    assert "rs1014.1" not in ids
    assert "GSA-rs1007" in ids  # 1.1 Mb, before the deletion starts at 1.15 Mb
    assert "Left out, panel_conflict: 2" in result.output


def test_the_header_records_the_panel_filter(tmp_path: Path) -> None:
    # Act
    result, out = panel_route(tmp_path, "--min-span-af", "0.3")

    # Assert: with the deletion's AF below the threshold only the same-position
    # conflict applies, and the header names the threshold.
    assert result.exit_code == 0, result.output
    markers, header = read_annotation_v2(out)
    assert header.meta["panel_filter"] == "conflicts_removed; min_span_af=0.3"
    assert "rs1000" not in set(markers.frame["id"])
    assert "rs1014.1" in set(markers.frame["id"])


def test_without_a_panel_the_header_has_no_panel_filter(built: ManifestResult) -> None:
    # Assert
    assert "panel_filter" not in built.meta


def from_manifest_args(tmp_path: Path, out: Path, *extra: str) -> list[str]:
    return [
        "annot", "from-manifest", "--manifest", str(DATA / "manifest.csv"),
        str(DATA / "sites.tsv"), "--map", str(DATA / "map.txt"),
        "--out", str(out), *extra,
    ]  # fmt: skip


@pytest.mark.parametrize(
    ("make", "message"),
    [
        (lambda t: t / "missing" / "gsa.tsv.gz", "does not exist"),
        (lambda t: t, "it is a folder"),
        (lambda t: DATA / "sites.tsv", "would overwrite an input"),
    ],
)
def test_a_bad_out_path_is_refused_before_building(
    tmp_path: Path, make: Callable[[Path], Path], message: str
) -> None:
    # Act
    result = CliRunner().invoke(app, from_manifest_args(tmp_path, make(tmp_path)))

    # Assert
    assert result.exit_code == 2
    assert message in result.output


def test_a_bad_report_path_is_refused_before_building(tmp_path: Path) -> None:
    # Arrange
    out = tmp_path / "gsa.tsv.gz"

    # Act
    result = CliRunner().invoke(
        app,
        from_manifest_args(tmp_path, out, "--report", str(tmp_path / "no" / "r.json")),
    )

    # Assert
    assert result.exit_code == 2
    assert "does not exist" in result.output
    assert not out.exists()


def test_a_report_that_names_the_output_is_refused_before_building(
    tmp_path: Path,
) -> None:
    # Arrange: the file does not exist yet, so `samefile` cannot compare it.
    out = tmp_path / "gsa.tsv.gz"

    # Act
    result = CliRunner().invoke(
        app, from_manifest_args(tmp_path, out, "--report", str(out))
    )

    # Assert
    assert result.exit_code == 2
    assert "would overwrite an input" in result.output
    assert not out.exists()


def test_a_report_that_names_an_input_by_another_path_is_refused(
    tmp_path: Path,
) -> None:
    # Arrange
    same_map = DATA / ".." / "gsa" / "map.txt"

    # Act
    result = CliRunner().invoke(
        app,
        from_manifest_args(
            tmp_path, tmp_path / "gsa.tsv.gz", "--report", str(same_map)
        ),
    )

    # Assert
    assert result.exit_code == 2
    assert "would overwrite an input" in result.output


def test_a_report_that_cannot_be_written_is_blamed_on_the_report(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    def refuse(path: Path, result: ManifestResult) -> None:
        raise OSError("disk full")

    monkeypatch.setattr("pylinkdatagen.annot.output.write_manifest_report", refuse)
    out = tmp_path / "gsa.tsv.gz"

    # Act
    result = CliRunner().invoke(
        app, from_manifest_args(tmp_path, out, "--report", str(tmp_path / "r.json"))
    )

    # Assert
    assert result.exit_code == 2
    assert "--report" in result.output
    assert "disk full" in result.output
    assert not out.exists()


def test_an_unsupported_build_is_refused_before_the_description_options(
    tmp_path: Path,
) -> None:
    # Act
    result = CliRunner().invoke(
        app,
        from_manifest_args(tmp_path, tmp_path / "gsa.tsv.gz", "--build", "hg18"),
    )

    # Assert
    assert result.exit_code == 2
    assert "unknown build" in result.output
    assert "to describe" not in result.output


def test_unplaced_probes_with_another_build_do_not_stop_the_manifest(
    tmp_path: Path,
) -> None:
    # Arrange: `rs1000` is on chromosome 0 with GenomeBuild 0.
    path = edited_manifest(tmp_path, "unplaced.csv", {"rs1000": {8: "0", 9: "0"}})
    probes = read_manifest(path)

    # Act
    markers, dropped, _ = select_markers(probes, "GRCh38")

    # Assert
    assert dropped["off_autosomes_and_x_or_unplaced"] == 5
    assert dropped["no_genome_build"] == 0
    assert "rs1000" not in markers["id"].to_list()


def test_a_placed_probe_on_another_build_is_still_a_stop(tmp_path: Path) -> None:
    # Arrange
    path = edited_manifest(tmp_path, "other.csv", {"rs1000": {8: "37"}})

    # Act and assert
    with pytest.raises(ManifestError, match="build 37, not GRCh38"):
        select_markers(read_manifest(path), "GRCh38")


def test_a_repeated_name_is_counted_before_the_build_check(tmp_path: Path) -> None:
    # Arrange: a second `rs1000` probe with an empty GenomeBuild.
    lines = (DATA / "manifest.csv").read_text().splitlines()
    template = next(x for x in lines if x.startswith("rs1000-"))
    fields = template.split(",")
    fields[8] = ""
    path = edited_manifest(tmp_path, "twice.csv", {}, extra=(",".join(fields),))

    # Act
    _, dropped, _ = select_markers(read_manifest(path), "GRCh38")

    # Assert: both probes are repeats, so the build filter has nothing to count.
    assert dropped["duplicate_name"] == 2
    assert dropped["no_genome_build"] == 0


def test_a_map_that_lacks_a_chromosome_is_blamed_on_the_map(tmp_path: Path) -> None:
    # Arrange: the sites and the manifest are on chromosome 1.
    short = tmp_path / "chr2.txt"
    short.write_text(
        "chr position COMBINED_rate(cM/Mb) Genetic_Map(cM)\n"
        "2 500000 1.0 0.0\n2 2000000 1.0 1.5\n"
    )
    args = from_manifest_args(tmp_path, tmp_path / "gsa.tsv.gz")
    args[args.index("--map") + 1] = str(short)

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 2
    assert "--map" in result.output
    assert "--manifest" not in result.output


def test_a_manifest_without_usable_markers_is_blamed_on_the_manifest(
    tmp_path: Path,
) -> None:
    # Arrange: every probe is on chromosome Y.
    text = (DATA / "manifest.csv").read_text().replace(",38,1,", ",38,Y,")
    path = tmp_path / "all_y.csv"
    path.write_text(text)

    # Act and assert
    with pytest.raises(ManifestError, match="no manifest probe is a usable") as raised:
        build_with((path,))
    assert raised.value.param_hint == "--manifest"


@pytest.mark.parametrize("text", ["GRCh38", "hg38", "grch38.p14", "38.2", "38"])
def test_a_build_written_as_a_name_or_a_patch_is_read(text: str) -> None:
    # Arrange
    probes = read_manifest(DATA / "manifest.csv").with_columns(
        pl.lit(text).alias("GenomeBuild")
    )

    # Act
    markers, dropped, _ = select_markers(probes, "GRCh38")

    # Assert
    assert dropped["no_genome_build"] == 0
    assert markers.height > 0


def test_a_build_text_for_another_build_is_a_stop_that_quotes_it() -> None:
    # Arrange
    probes = read_manifest(DATA / "manifest.csv").with_columns(
        pl.lit("hg19").alias("GenomeBuild")
    )

    # Act and assert
    with pytest.raises(ManifestError, match="build hg19, not GRCh38"):
        select_markers(probes, "GRCh38")


def sites_with(tmp_path: Path, extra: str) -> Path:
    path = tmp_path / "sites.tsv"
    path.write_text((DATA / "sites.tsv").read_text() + extra)
    return path


def test_positions_with_several_site_records_are_counted_on_their_own(
    tmp_path: Path,
) -> None:
    # Arrange: a second record at 1,100,000, where a marker sits.
    sites = sites_with(tmp_path, "chr1\t1100000\trsX\tG\tC\t0.2\t0.2\t0.2\n")
    config = ManifestConfig(
        manifests=(DATA / "manifest.csv",),
        sites=(sites,),
        genetic_map=DATA / "map.txt",
        build="GRCh38",
        panel="synthetic",
        map_name="synthetic",
        frequencies="synthetic",
    )

    # Act
    result = build_from_manifest(config)

    # Assert
    assert result.union.dropped["multiallelic_site"] == 1
    assert result.union.dropped["no_site_at_position"] == 1  # as in the fixture


def test_a_non_integer_position_in_the_sites_is_blamed_on_the_sites(
    tmp_path: Path,
) -> None:
    # Arrange
    sites = sites_with(tmp_path, "chr1\tabc\trsY\tA\tG\t0.2\t0.2\t0.2\n")

    # Act
    result = CliRunner().invoke(
        app,
        [
            "annot", "from-manifest", "--manifest", str(DATA / "manifest.csv"),
            str(sites), "--map", str(DATA / "map.txt"),
            "--out", str(tmp_path / "gsa.tsv.gz"),
        ],
    )  # fmt: skip

    # Assert
    assert result.exit_code == 2
    assert "SITES" in result.output
    assert result.exception is None or isinstance(result.exception, SystemExit)


def test_a_sites_folder_is_refused_before_building(tmp_path: Path) -> None:
    # Act
    result = CliRunner().invoke(
        app,
        [
            "annot", "from-manifest", "--manifest", str(DATA / "manifest.csv"),
            str(tmp_path), "--map", str(DATA / "map.txt"),
            "--out", str(tmp_path / "gsa.tsv.gz"),
        ],
    )  # fmt: skip

    # Assert
    assert result.exit_code == 2
    assert "directory" in result.output.lower() or "folder" in result.output.lower()


def test_an_unplaced_probe_without_a_build_is_counted_as_unplaced(
    tmp_path: Path,
) -> None:
    # Arrange: `rs1000` is on chromosome 0 with an empty GenomeBuild.
    path = edited_manifest(tmp_path, "unplaced.csv", {"rs1000": {8: "", 9: "0"}})

    # Act
    _, dropped, _ = select_markers(read_manifest(path), "GRCh38")

    # Assert
    assert dropped["no_genome_build"] == 0
    assert dropped["off_autosomes_and_x_or_unplaced"] == 5


def test_a_name_that_is_an_indel_in_one_manifest_and_a_snv_in_another_is_left_out(
    tmp_path: Path,
) -> None:
    # Arrange: `rs1000` is an insertion or deletion in the second manifest.
    other = edited_manifest(tmp_path, "m2.csv", {"rs1000": {3: "[I/D]"}})

    # Act
    result = build_with((DATA / "manifest.csv", other))

    # Assert
    assert "rs1000" not in set(result.annotation["id"])
    assert result.union.conflicting_names == 1


def test_a_truncated_gzip_manifest_is_a_manifest_error(tmp_path: Path) -> None:
    # Arrange
    import gzip

    whole = gzip.compress((DATA / "manifest.csv").read_bytes())
    path = tmp_path / "manifest.csv.gz"
    path.write_bytes(whole[: len(whole) // 2])

    # Act and assert
    with pytest.raises(ManifestError, match="cannot read as a manifest"):
        read_manifest(path)


def test_a_single_manifest_counts_its_repeated_names(tmp_path: Path) -> None:
    # Arrange: `rs1000` appears twice in the one manifest, so no other manifest keeps it.
    lines = (DATA / "manifest.csv").read_text().splitlines()
    twin = next(x for x in lines if x.startswith("rs1000-"))
    path = edited_manifest(tmp_path, "twice.csv", {}, extra=(twin,))

    # Act
    result = build_with((path,))

    # Assert
    assert result.union.repeated_names == 1
    assert result.union.conflicting_names == 0


def test_a_cn0_allele_is_a_conflict_only_with_phase3_deletions(
    tmp_path: Path,
) -> None:
    # Arrange: rs1014.1 (1.2 Mb) sits inside a <CN0> allele of a copy-number record.

    # Act
    default, default_out = panel_route(tmp_path / "a", panel_text=CN0_PANEL_VCF)
    phase3, phase3_out = panel_route(
        tmp_path / "b", "--phase3-deletions", panel_text=CN0_PANEL_VCF
    )

    # Assert
    assert default.exit_code == 0, default.output
    assert phase3.exit_code == 0, phase3.output
    assert "rs1014.1" in annotation_ids(default_out)
    assert "rs1014.1" not in annotation_ids(phase3_out)
    assert "Left out, panel_conflict: 1" in default.output
    assert "Left out, panel_conflict: 2" in phase3.output
    default_meta = read_annotation_v2(default_out)[1].meta
    phase3_meta = read_annotation_v2(phase3_out)[1].meta
    assert default_meta["panel_filter"].endswith("min_span_af=0.01")
    assert phase3_meta["panel_filter"].endswith("min_span_af=0.01; phase3_deletions")


def test_phase3_deletions_without_a_panel_stops(tmp_path: Path) -> None:
    # Arrange
    out = tmp_path / "gsa.tsv.gz"
    args = [
        "annot", "from-manifest", "--manifest", str(DATA / "manifest.csv"),
        str(DATA / "sites.tsv"), "--map", str(DATA / "map.txt"),
        "--out", str(out), "--phase3-deletions",
    ]  # fmt: skip

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code != 0
    assert "--panel-vcf" in result.output
    assert "--phase3-deletions" in result.output
    assert not out.exists()
