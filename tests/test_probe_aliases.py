"""Probe names that two chip versions give to one site are kept as aliases.

Two synthetic manifests share `rs1` and name the other two sites differently: version 1
has `rs2` and `rs3`, version 2 has `GSA-B` and `GSA-C`. The annotation keeps `rs2` and
`rs3` (plain rs names win) and holds the other names in its `aliases` column.
"""

import json
from pathlib import Path

import polars as pl
import pytest
from typer.testing import CliRunner, Result

from pylinkdatagen.cli import app
from pylinkdatagen.io.annotation_v2 import (
    COLUMNS,
    read_annotation_v2,
    write_annotation_v2,
)
from pylinkdatagen.io.genotypes.illumina import parse_final_report
from pylinkdatagen.run.finalreport import alias_map

DATA = Path(__file__).parent / "data" / "gsa"
PEDIGREE = "F P1 0 0 1 1\nF P2 0 0 2 1\nF C1 P1 P2 1 2\n"
OPTIONS = ("--sex-check", "off", "--relatedness-check", "off")
SITES = {
    "A": (1_000_000, "[A/G]"),
    "B": (1_100_000, "[A/G]"),
    "C": (1_200_000, "[A/C]"),
}
HEADER = (
    "IlmnID,Name,IlmnStrand,SNP,AddressA_ID,AlleleA_ProbeSeq,AddressB_ID,"
    "AlleleB_ProbeSeq,GenomeBuild,Chr,MapInfo,Ploidy,Species,Source,SourceVersion,"
    "SourceStrand,SourceSeq,TopGenomicSeq,BeadSetID,Exp_Clusters,Intensity_Only,RefStrand"
)
REPORT_HEAD = "[Data]\nSNP Name\tSample ID\tAllele1 - Top\tAllele2 - Top\n"


def manifest_text(names: dict[str, str]) -> str:
    """A manifest with a TOP probe at each site, named by `names` (site letter to name)."""
    rows = [
        f"{name}-0_T_F_1,{name},TOP,{SITES[site][1]},0001,AAAA,,,38,1,"
        f"{SITES[site][0]},diploid,Homo sapiens,test,0,TOP,ACGTACGTAC{SITES[site][1]}"
        f"GTACGTACGT,ACGTACGTAC{SITES[site][1]}GTACGTACGT,1,3,0,+"
        for site, name in names.items()
    ]
    return "\n".join(
        [
            "Illumina, Inc.",
            "[Heading]",
            "Descriptor File Name,synthetic.bpm",
            f"Loci Count ,{len(rows)}",
            "[Assay]",
            HEADER,
            *rows,
            "[Controls]",
            "",
        ]
    )


def report_text(rows: list[tuple[str, str, str]]) -> str:
    """A FinalReport from (name, sample, Top alleles) rows, in the order given."""
    return REPORT_HEAD + "".join(f"{n}\t{s}\t{a[0]}\t{a[1]}\n" for n, s, a in rows)


@pytest.fixture
def versions(tmp_path: Path) -> dict[str, Path]:
    first = tmp_path / "v1.csv"
    first.write_text(manifest_text({"A": "rs1", "B": "rs2", "C": "rs3"}))
    second = tmp_path / "v2.csv"
    second.write_text(manifest_text({"A": "rs1", "B": "GSA-B", "C": "GSA-C"}))
    return {"v1": first, "v2": second, "dir": tmp_path}


def build(versions: dict[str, Path], out: Path, report: Path | None = None) -> Result:
    args = [
        "annot", "from-manifest", str(DATA / "sites.tsv"),
        "--manifest", str(versions["v1"]), "--manifest", str(versions["v2"]),
        "--map", str(DATA / "map.txt"), "--out", str(out),
    ]  # fmt: skip
    if report is not None:
        args += ["--report", str(report)]
    return CliRunner().invoke(app, args)


def run_with(
    annot: Path, reports: dict[str, str], tmp_path: Path, *extra: str
) -> Result:
    folder = tmp_path / "reports"
    folder.mkdir()
    for name, text in reports.items():
        (folder / f"{name}_FinalReport.txt").write_text(text)
    ped = tmp_path / "fam.ped"
    ped.write_text(PEDIGREE)
    return CliRunner().invoke(
        app,
        [
            "run", "--ped", str(ped), "--finalreport", f"{folder}/",
            "--annot", str(annot), "--pop", "CEU", "--out", str(tmp_path / "out"),
            *OPTIONS, *extra,
        ],
    )  # fmt: skip


def finalreport_summary(tmp_path: Path) -> dict[str, int]:
    return json.loads((tmp_path / "out" / "run.json").read_text())["finalreport"]


def test_the_dropped_names_are_kept_as_aliases_and_counted(
    versions: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange
    out = tmp_path / "a.tsv.gz"

    # Act
    result = build(versions, out, tmp_path / "report.json")

    # Assert
    assert result.exit_code == 0, result.output
    markers, header = read_annotation_v2(out)
    by_id = dict(zip(markers.frame["id"], markers.frame["aliases"], strict=True))
    assert by_id == {"rs1": None, "rs2": "GSA-B", "rs3": "GSA-C"}
    assert header.populations == ("ALL", "EUR", "CEU")
    report = json.loads((tmp_path / "report.json").read_text())
    assert report["union"]["alias_names"] == 2
    assert "aliases of a marker" in result.output


def test_a_sample_that_reports_only_alias_names_is_read(
    versions: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange: P1 and C1 report the kept names, P2 only the names of chip version 2.
    out = tmp_path / "a.tsv.gz"
    assert build(versions, out).exit_code == 0
    kept = [("rs1", "AA"), ("rs2", "AG"), ("rs3", "AA")]
    renamed = [("rs1", "AA"), ("GSA-B", "AG"), ("GSA-C", "AA")]
    reports = {
        "v1": report_text([(n, s, a) for s in ("P1", "C1") for n, a in kept]),
        "v2": report_text([(n, "P2", a) for n, a in renamed]),
    }

    # Act
    result = run_with(out, reports, tmp_path)

    # Assert
    assert result.exit_code == 0, result.output
    summary = finalreport_summary(tmp_path)
    assert summary["matched"] == 3
    assert summary["rows_read_through_alias"] == 2
    assert summary["alias_rows_with_kept_name"] == 0
    assert summary["alias_conflicts"] == 0
    assert summary["skipped_names"] == 0
    assert summary["absent_from_annotation"] == 0


def test_both_names_with_the_same_call_count_once_and_keep_the_call(
    tmp_path: Path,
) -> None:
    # Arrange
    path = tmp_path / "r_FinalReport.txt"
    path.write_text(
        report_text([("rs2", "S", "AG"), ("GSA-B", "S", "GA"), ("rs1", "S", "AA")])
    )

    # Act
    parsed = parse_final_report(
        path, {"S"}, pass_through={"rs1", "rs2", "GSA-B"}, aliases={"GSA-B": "rs2"}
    )

    # Assert
    call = parsed.samples["S"]
    assert call.calls == {"rs2": "AG", "rs1": "AA"}
    assert (call.via_alias, call.alias_with_kept, call.alias_conflicts) == (0, 1, 0)
    assert (call.hom, call.het, call.miss, call.rows) == (1, 1, 0, 2)


def test_a_no_call_under_the_alias_leaves_the_kept_call(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "r_FinalReport.txt"
    path.write_text(report_text([("rs2", "S", "AG"), ("GSA-B", "S", "--")]))

    # Act
    parsed = parse_final_report(
        path, {"S"}, pass_through={"rs2", "GSA-B"}, aliases={"GSA-B": "rs2"}
    )

    # Assert
    call = parsed.samples["S"]
    assert call.calls == {"rs2": "AG"}
    assert (call.via_alias, call.alias_with_kept, call.alias_conflicts) == (0, 1, 0)
    assert (call.hom, call.het, call.miss, call.rows) == (0, 1, 0, 1)


def test_a_real_call_under_the_alias_replaces_a_kept_no_call(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "r_FinalReport.txt"
    path.write_text(report_text([("rs2", "S", "--"), ("GSA-B", "S", "AG")]))

    # Act
    parsed = parse_final_report(
        path, {"S"}, pass_through={"rs2", "GSA-B"}, aliases={"GSA-B": "rs2"}
    )

    # Assert
    call = parsed.samples["S"]
    assert call.calls == {"rs2": "AG"}
    assert (call.via_alias, call.alias_with_kept, call.alias_conflicts) == (1, 1, 0)
    assert (call.hom, call.het, call.miss, call.rows) == (0, 1, 0, 1)


def test_both_names_with_different_calls_give_a_missing_genotype(
    tmp_path: Path,
) -> None:
    # Arrange: the alias row comes first in the file.
    path = tmp_path / "r_FinalReport.txt"
    path.write_text(report_text([("GSA-B", "S", "AA"), ("rs2", "S", "AG")]))

    # Act
    parsed = parse_final_report(
        path, {"S"}, pass_through={"rs2", "GSA-B"}, aliases={"GSA-B": "rs2"}
    )

    # Assert
    call = parsed.samples["S"]
    assert call.calls == {"rs2": "--"}
    assert (call.via_alias, call.alias_with_kept, call.alias_conflicts) == (0, 1, 1)
    assert (call.hom, call.het, call.miss, call.rows) == (0, 0, 1, 1)


def test_the_run_counts_a_conflict_between_the_two_names(
    versions: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange: P2 reports rs2 as AG and its alias as AA.
    out = tmp_path / "a.tsv.gz"
    assert build(versions, out).exit_code == 0
    common = [("rs1", "AA"), ("rs2", "AG"), ("rs3", "AA")]
    rows = [(n, s, a) for s in ("P1", "P2", "C1") for n, a in common]
    rows.append(("GSA-B", "P2", "AA"))

    # Act
    result = run_with(out, {"all": report_text(rows)}, tmp_path)

    # Assert
    assert result.exit_code == 0, result.output
    summary = finalreport_summary(tmp_path)
    assert summary["rows_read_through_alias"] == 0
    assert summary["alias_rows_with_kept_name"] == 1
    assert summary["alias_conflicts"] == 1


def test_an_annotation_without_the_column_reads_as_before(
    versions: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange: the same annotation with the `aliases` column removed.
    full = tmp_path / "full.tsv.gz"
    assert build(versions, full).exit_code == 0
    markers, header = read_annotation_v2(full)
    old = tmp_path / "old.tsv.gz"
    write_annotation_v2(
        old, markers.frame.select(*COLUMNS, *header.populations), header.meta
    )
    common = [("rs1", "AA"), ("rs2", "AG"), ("rs3", "AA")]
    rows = [(n, s, a) for s in ("P1", "P2", "C1") for n, a in common]

    # Act
    result = run_with(old, {"all": report_text(rows)}, tmp_path)

    # Assert
    assert result.exit_code == 0, result.output
    assert "aliases" not in old_columns(old)
    summary = finalreport_summary(tmp_path)
    assert summary["matched"] == 3
    assert summary["rows_read_through_alias"] == 0


def old_columns(path: Path) -> tuple[str, ...]:
    return read_annotation_v2(path)[1].columns


def test_an_alias_of_a_marker_outside_the_regions_counts_with_its_marker(
    versions: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange: rs2 lies outside --regions; P2 reports it only as GSA-B.
    out = tmp_path / "a.tsv.gz"
    assert build(versions, out).exit_code == 0
    kept = [("rs1", "AA"), ("rs2", "AG"), ("rs3", "AA")]
    renamed = [("rs1", "AA"), ("GSA-B", "AG"), ("rs3", "AA")]
    reports = {
        "v1": report_text([(n, s, a) for s in ("P1", "C1") for n, a in kept]),
        "v2": report_text([(n, "P2", a) for n, a in renamed]),
    }

    # Act
    result = run_with(
        out, reports, tmp_path, "--regions", "1:900000-1050000,1:1150000-1300000"
    )

    # Assert
    assert result.exit_code == 0, result.output
    summary = finalreport_summary(tmp_path)
    assert summary["snps_in_reports"] == 3
    assert summary["absent_from_annotation"] == 1
    assert summary["matched"] == 2


@pytest.mark.parametrize(
    ("kept", "alias", "expected", "via", "conflicts"),
    [("AG", "\t", "AG", 0, 0), ("\t", "AG", "AG", 1, 0)],
)
def test_a_blank_call_under_one_name_gives_way_to_the_real_call(
    tmp_path: Path, kept: str, alias: str, expected: str, via: int, conflicts: int
) -> None:
    # Arrange: blank allele fields are a no-call, whichever name carries them.
    def row(name: str, call: str) -> str:
        alleles = call if call == "\t" else "\t".join(call)
        return f"{name}\tS\t{alleles}\n"

    path = tmp_path / "r_FinalReport.txt"
    path.write_text(REPORT_HEAD + row("rs2", kept) + row("GSA-B", alias))

    # Act
    parsed = parse_final_report(
        path, {"S"}, pass_through={"rs2", "GSA-B"}, aliases={"GSA-B": "rs2"}
    )

    # Assert
    call = parsed.samples["S"]
    assert call.calls == {"rs2": expected}
    assert (call.via_alias, call.alias_with_kept, call.alias_conflicts) == (
        via,
        1,
        conflicts,
    )
    assert (call.hom, call.het, call.miss, call.rows) == (0, 1, 0, 1)


TWO_ALIASES = {"GSA-B": "rs2", "seq-B": "rs2"}


@pytest.mark.parametrize(
    ("rows", "expected", "via", "kept", "conflicts"),
    [
        ([("GSA-B", "--"), ("seq-B", "AG")], "AG", 1, 0, 0),
        ([("GSA-B", "AG"), ("seq-B", "GA")], "AG", 1, 0, 0),
        ([("GSA-B", "AA"), ("seq-B", "AG")], "--", 1, 0, 1),
        ([("rs2", "AG"), ("GSA-B", "AG"), ("seq-B", "AG")], "AG", 0, 1, 0),
    ],
    ids=["no-call and call", "equal calls", "different calls", "kept and two aliases"],
)
def test_two_aliases_of_one_marker_count_once(
    tmp_path: Path,
    rows: list[tuple[str, str]],
    expected: str,
    via: int,
    kept: int,
    conflicts: int,
) -> None:
    # Arrange
    path = tmp_path / "r_FinalReport.txt"
    path.write_text(report_text([(name, "S", call) for name, call in rows]))

    # Act
    parsed = parse_final_report(
        path, {"S"}, pass_through={"rs2", *TWO_ALIASES}, aliases=TWO_ALIASES
    )

    # Assert
    call = parsed.samples["S"]
    assert call.calls == {"rs2": expected}
    assert (call.via_alias, call.alias_with_kept, call.alias_conflicts) == (
        via,
        kept,
        conflicts,
    )
    assert call.rows == 1


def annotation_with_aliases(
    versions: dict[str, Path], tmp_path: Path, aliases: dict[str, str]
) -> Path:
    """The built annotation with `aliases` replaced for the markers given."""
    built = tmp_path / "built.tsv.gz"
    assert build(versions, built).exit_code == 0
    markers, header = read_annotation_v2(built)
    frame = markers.frame.with_columns(
        pl.col("id").replace_strict(aliases, default=None).alias("aliases")
    )
    out = tmp_path / "bad.tsv.gz"
    write_annotation_v2(
        out, frame.select(*COLUMNS, "aliases", *header.populations), header.meta
    )
    return out


@pytest.mark.parametrize(
    "aliases",
    [{"rs2": "rs3"}, {"rs2": "seq-X", "rs3": "seq-X"}],
    ids=["alias is a row id", "alias under two markers"],
)
def test_an_ambiguous_alias_stops_the_run(
    versions: dict[str, Path], tmp_path: Path, aliases: dict[str, str]
) -> None:
    # Arrange
    annot = annotation_with_aliases(versions, tmp_path, aliases)
    rows = [(n, s, "AA") for s in ("P1", "P2", "C1") for n in ("rs1", "rs2", "rs3")]

    # Act
    result = run_with(annot, {"all": report_text(rows)}, tmp_path)

    # Assert
    assert result.exit_code != 0
    message = str(result.exception).replace("\n", "")
    assert "alias names are the ID of another row" in message
    assert "bad.tsv.gz" in message


def test_the_aliases_of_from_manifest_pass_the_check(
    versions: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange
    out = tmp_path / "a.tsv.gz"
    assert build(versions, out).exit_code == 0
    markers, _ = read_annotation_v2(out)

    # Act
    mapping = alias_map(markers.frame, out)

    # Assert
    assert mapping == {"GSA-B": "rs2", "GSA-C": "rs3"}
