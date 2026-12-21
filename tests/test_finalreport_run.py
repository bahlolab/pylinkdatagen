"""`linkdatagen run --finalreport` on a synthetic trio of Illumina FinalReports."""

import gzip
import json
import warnings
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from typer.testing import CliRunner

from pylinkdatagen.annot.legacy import convert_legacy
from pylinkdatagen.annot.output import write_legacy_conversion
from pylinkdatagen.cli import app
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.annotation import filter_maf
from pylinkdatagen.io.annotation_v2 import (
    COLUMNS,
    AnnotationHeader,
    write_annotation_v2,
)
from pylinkdatagen.io.genotypes.illumina import name_from_file, parse_final_report
from pylinkdatagen.model import Markers
from pylinkdatagen.run.finalreport import (
    MIN_POSITIONS_COMPARED,
    FinalReportWarning,
    array_annotation,
    read_array_annotation,
    read_files,
    reference_positions,
    warn_of_build,
)

SNPS = 120
"""Annotation SNPs rs1 to rs120 on chromosome 1, every 1 kb and 0.05 cM."""
ALLELES = (("A", "G"), ("A", "G"), ("A", "C"), ("A", "C"))
"""Top-strand allele pair by SNP_type: A/G, T/C, A/C, T/G."""
SNP_TYPES = ("A/G", "T/C", "A/C", "T/G")
ERROR_SNP = 5
"""The child is `BB` at this SNP and both parents are `AA`."""
PEDIGREE = "F P1 0 0 1 1\nF P2 0 0 2 1\nF C1 P1 P2 1 2\n"
OPTIONS = ("--sex-check", "off", "--relatedness-check", "off")
HEADER = "Sample ID\tSNP Name\tAllele1 - Top\tAllele2 - Top"


def flat(text: str) -> str:
    """Terminal text on one line, without the box that wraps usage errors."""
    return " ".join(text.replace("│", " ").split())


def snp_name(i: int) -> str:
    return f"rs{i + 1}"


def write_annotation(
    path: Path, dropped: tuple[int, ...] = (), count: int = SNPS
) -> None:
    """A legacy Illumina annotation, without the SNPs at indices `dropped`."""
    columns = (
        "Probe_set_ID rs_name Chrom Strand HapMapII_genetic_map_position "
        "physical_position_build37 SNP_type allele_frequencies_CEU ASW CHB CHD GIH "
        "JPT LWK MEX MKK TSI YRI"
    )
    rows = [columns]
    for i in range(count):
        if i in dropped:
            continue
        freq = 0.3 + 0.4 * ((i * 7) % 10) / 10
        na = "\t".join(["NA"] * 10)
        rows.append(
            f"{snp_name(i)}\t{snp_name(i)}\t1\t*\t{0.05 * (i + 1):.2f}\t{1000 * (i + 1)}"
            f"\t{SNP_TYPES[i % 4]}\t{freq:.2f}\t{na}"
        )
    path.write_text("\n".join(rows) + "\n")


def trio_genotypes() -> dict[str, list[str]]:
    """Allele-pair calls per sample and SNP, consistent except at `ERROR_SNP`."""
    rng = np.random.default_rng(3)
    calls: dict[str, list[str]] = {"P1": [], "P2": [], "C1": []}
    for i in range(SNPS):
        a, b = ALLELES[i % 4]
        father, mother = rng.integers(0, 2, 2), rng.integers(0, 2, 2)
        child = (father[rng.integers(0, 2)], mother[rng.integers(0, 2)])
        if i == ERROR_SNP:
            father, mother, child = (0, 0), (0, 0), (1, 1)
        for name, pair in (("P1", father), ("P2", mother), ("C1", child)):
            calls[name].append("".join((a, b)[x] for x in sorted(pair)))
    return calls


def write_final_report(
    path: Path,
    sample: str,
    calls: list[str],
    extra: tuple[tuple[str, str], ...] = (),
    sample_ids: list[str] | None = None,
) -> None:
    """A FinalReport of `calls` at rs1.., then `extra` (SNP name, pair) rows."""
    rows = [(snp_name(i), pair) for i, pair in enumerate(calls)] + list(extra)
    ids = sample_ids or [sample] * len(rows)
    body = [
        f"{who}\t{snp}\t{pair[0]}\t{pair[1]}" for who, (snp, pair) in zip(ids, rows)
    ]
    path.write_text(
        f"[Header]\nNum SNPs\t{len(rows)}\n[Data]\n{HEADER}\n" + "\n".join(body) + "\n"
    )


@pytest.fixture
def inputs(tmp_path: Path) -> dict[str, Path]:
    reports = tmp_path / "reports"
    reports.mkdir()
    for sample, calls in trio_genotypes().items():
        write_final_report(reports / f"{sample}.FinalReport.txt", sample, calls)
    annot = tmp_path / "annot.txt"
    write_annotation(annot)
    ped = tmp_path / "fam.ped"
    ped.write_text(PEDIGREE)
    return {"ped": ped, "annot": annot, "reports": reports, "out": tmp_path / "out"}


def run_args(
    inputs: dict[str, Path], *extra: str, source: str | None = None
) -> list[str]:
    return [
        "run",
        "--ped", str(inputs["ped"]),
        "--finalreport", source or f"{inputs['reports']}/",
        "--annot", str(inputs["annot"]),
        "--pop", "CEU",
        "--out", str(inputs["out"]),
        *extra,
    ]  # fmt: skip


def run_json(inputs: dict[str, Path]) -> dict:
    return json.loads((inputs["out"] / "run.json").read_text())


def test_final_reports_map_to_pedigree_individuals_by_sample_id(
    inputs: dict[str, Path],
) -> None:
    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    summary = run_json(inputs)
    assert summary["input_type"] == "FinalReport"
    assert summary["samples"] == ["P1", "P2", "C1"]
    assert sorted(Path(p).name for p in summary["final_reports"]) == [
        "C1.FinalReport.txt",
        "P1.FinalReport.txt",
        "P2.FinalReport.txt",
    ]
    assert summary["vcf"] is None
    assert summary["annotation"]["build"] == "GRCh37"
    assert summary["finalreport"]["matched"] == SNPS
    assert summary["sample_matching"]["unmatched_individuals"] == []


def test_the_rest_of_the_pipeline_runs_on_final_report_genotypes(
    inputs: dict[str, Path],
) -> None:
    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    summary = run_json(inputs)
    assert summary["mendel_errors"] == 1
    assert summary["markers"]["called"] == SNPS
    assert summary["markers"]["after_mendel"] == SNPS - 1
    assert 0 < summary["markers"]["selected"] < SNPS
    assert (inputs["out"] / "merlin").is_dir()
    assert (inputs["out"] / "plink" / "plink.ped").is_file()
    assert (inputs["out"] / "populationFit.txt").is_file()


def test_a_file_name_prefix_selects_the_final_reports(inputs: dict[str, Path]) -> None:
    # Arrange
    prefix = f"{inputs['reports']}/P"

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS, source=prefix))

    # Assert: only P1 and P2 are read, so C1 is untyped.
    assert result.exit_code == 0, result.output
    assert run_json(inputs)["samples"] == ["P1", "P2"]
    assert "Warning: 1 affected individual has no FinalReport sample" in result.stderr


def test_unmatched_samples_get_the_vcf_route_warnings(inputs: dict[str, Path]) -> None:
    # Arrange: C1 has no FinalReport, and X9 has one but is not in the pedigree.
    reports = inputs["reports"]
    (reports / "C1.FinalReport.txt").unlink()
    write_final_report(reports / "X9.FinalReport.txt", "X9", trio_genotypes()["C1"])
    inputs["ped"].write_text(PEDIGREE + "F C2 P1 P2 2 2\n")

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert "Warning: 1 FinalReport sample is not in the pedigree" in result.stderr
    assert "Warning: 2 affected individuals have no FinalReport sample" in result.stderr
    matching = run_json(inputs)["sample_matching"]
    assert matching["unused_vcf_samples"] == ["X9"]
    assert [i["iid"] for i in matching["unmatched_individuals"]] == ["C1", "C2"]


def test_sample_names_rename_a_pedigree_individual_to_a_report_sample(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    names = inputs["ped"].parent / "names.txt"
    names.write_text("C1 P1\nP1 C1\n")

    # Act
    result = CliRunner().invoke(
        app, run_args(inputs, *OPTIONS, "--sample-names", str(names))
    )

    # Assert: the pedigree's C1 reads P1's file and P1 reads C1's.
    assert result.exit_code == 0, result.output
    assert run_json(inputs)["samples"] == ["C1", "P2", "P1"]


def test_no_pedigree_individual_matching_a_sample_is_a_stop(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    inputs["ped"].write_text("F Q1 0 0 1 1\nF Q2 0 0 2 1\n")

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "no pedigree individual matches a FinalReport sample name" in str(
        result.exception
    )
    assert "the FinalReports have C1, P1, P2" in str(result.exception)


def test_a_snp_absent_from_the_annotation_is_counted_and_a_missing_one_is_dropped(
    inputs: dict[str, Path],
) -> None:
    # Arrange: rs999 is in every report but not in the annotation, and rs1 is in
    # the reports but dropped from the annotation.
    write_annotation(inputs["annot"], dropped=(0,))
    reports = inputs["reports"]
    for sample, calls in trio_genotypes().items():
        extra = (("rs999", "AG"),)
        write_final_report(reports / f"{sample}.FinalReport.txt", sample, calls, extra)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    report = run_json(inputs)["finalreport"]
    assert report["snps_in_reports"] == SNPS + 1
    assert report["absent_from_annotation"] == 2
    assert report["absent_from_reports"] == 0
    assert report["matched"] == SNPS - 1


@pytest.mark.divergence(44)
def test_a_snp_missing_in_every_sample_is_not_a_marker(inputs: dict[str, Path]) -> None:
    # Arrange: r997 keeps rs11, and its `--` calls, as a marker.
    reports = inputs["reports"]
    for sample, calls in trio_genotypes().items():
        calls[10] = "--"
        write_final_report(reports / f"{sample}.FinalReport.txt", sample, calls)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS, "--binsize", "0"))

    # Assert
    assert result.exit_code == 0, result.output
    assert run_json(inputs)["markers"]["called"] == SNPS - 1
    ordered = (inputs["out"] / "orderedSNPs.txt").read_text().splitlines()
    names = {line.split("\t")[1] for line in ordered[1:] if "\t" in line}
    assert names and "rs11" not in names


@pytest.mark.divergence(45)
def test_call_rates_count_the_called_annotation_markers(
    inputs: dict[str, Path],
) -> None:
    # Arrange: P1 has a heterozygous call at a SNP that is not in the annotation;
    # r997 counts every rs-named row of the FinalReport.
    reports = inputs["reports"]
    calls = trio_genotypes()["P1"]
    for sample, pair in (("P1", "AG"), ("P2", "AA"), ("C1", "AA")):
        other = trio_genotypes()[sample]
        extra = (("rs999", pair),)
        write_final_report(reports / f"{sample}.FinalReport.txt", sample, other, extra)
    hets = sum(c[0] != c[1] for c in calls)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    table = (inputs["out"] / "genotypeCallRateHomHetMiss.txt").read_text().splitlines()
    first = table[1].split("\t")
    assert first[:2] == ["F", "P1"]
    assert float(first[4]) == pytest.approx(hets / SNPS, abs=1e-4)


def test_calls_that_are_not_the_snps_alleles_warn_and_become_missing(
    inputs: dict[str, Path],
) -> None:
    # Arrange: C at an A/G SNP.
    reports = inputs["reports"]
    calls = trio_genotypes()["P1"]
    calls[0] = "CC"
    write_final_report(reports / "P1.FinalReport.txt", "P1", calls)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert "Warning: 1 FinalReport calls have alleles other than" in result.stderr
    assert run_json(inputs)["finalreport"]["unrecoded_calls"] == 1


def test_vcf_and_finalreport_cannot_be_combined(inputs: dict[str, Path]) -> None:
    # Arrange
    vcf = inputs["ped"].parent / "x.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n")

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--vcf", str(vcf)))

    # Assert
    assert result.exit_code == 2
    assert "give --vcf or --finalreport, not both" in flat(result.output)


def test_a_run_needs_vcf_or_finalreport(inputs: dict[str, Path]) -> None:
    # Arrange
    args = run_args(inputs)
    del args[args.index("--finalreport") : args.index("--finalreport") + 2]

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 2
    assert "give the genotypes: --vcf for VCFs or" in flat(result.output)


def test_vcf_options_are_refused_with_finalreport(inputs: dict[str, Path]) -> None:
    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--min-dp", "5", "--min-gq", "9"))

    # Assert
    assert result.exit_code == 2
    assert "--min-dp, --min-gq only apply to --vcf" in flat(result.output)


def test_no_final_reports_at_the_path_is_a_stop(inputs: dict[str, Path]) -> None:
    # Act
    result = CliRunner().invoke(
        app, run_args(inputs, *OPTIONS, source=f"{inputs['reports']}/nothing_")
    )

    # Assert
    assert isinstance(result.exception, InputError)
    assert "no FinalReport files found at" in str(result.exception)


def test_two_files_for_one_sample_are_a_stop(inputs: dict[str, Path]) -> None:
    # Arrange: a second file whose Sample ID is P1.
    write_final_report(
        inputs["reports"] / "copy.FinalReport.txt", "P1", trio_genotypes()["P1"]
    )

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "are all FinalReports of sample P1" in str(result.exception)


def write_project_report(
    path: Path, samples: dict[str, list[str]], id_last: bool = False
) -> None:
    """One FinalReport holding all `samples`, one after the other, as a GenomeStudio
    project export does, with `Sample ID` first or last."""
    header = "SNP Name\tAllele1 - Top\tAllele2 - Top\tSample ID" if id_last else HEADER
    rows = []
    for sample, calls in samples.items():
        for i, pair in enumerate(calls):
            fields = [snp_name(i), pair[0], pair[1]]
            rows.append("\t".join([*fields, sample] if id_last else [sample, *fields]))
    path.write_text(f"[Header]\n[Data]\n{header}\n" + "\n".join(rows) + "\n")


@pytest.mark.divergence(46)
@pytest.mark.parametrize("id_last", [False, True])
def test_one_file_with_all_the_samples_gives_the_same_run_as_one_file_each(
    inputs: dict[str, Path], tmp_path: Path, id_last: bool
) -> None:
    # Arrange: r997 needs one FinalReport per sample.
    CliRunner().invoke(app, run_args(inputs, *OPTIONS))
    separate = (inputs["out"] / "orderedSNPs.txt").read_text()
    project = tmp_path / "project"
    project.mkdir()
    write_project_report(project / "Project.FinalReport.txt", trio_genotypes(), id_last)
    inputs = {**inputs, "out": tmp_path / "out_project"}

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS, source=f"{project}/"))

    # Assert
    assert result.exit_code == 0, result.output
    assert (inputs["out"] / "orderedSNPs.txt").read_text() == separate
    assert run_json(inputs)["samples"] == ["P1", "P2", "C1"]


def test_a_sample_in_two_files_is_a_stop_only_when_the_pedigree_uses_it(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange: P1 is in a project file and in its own file.
    project = tmp_path / "project"
    project.mkdir()
    write_project_report(project / "Project.FinalReport.txt", trio_genotypes())
    write_project_report(project / "Z.FinalReport.txt", {"Z1": trio_genotypes()["C1"]})
    write_project_report(project / "Z2.FinalReport.txt", {"Z1": trio_genotypes()["C1"]})

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS, source=f"{project}/"))

    # Assert: Z1 is unused and repeated, so the run goes on.
    assert result.exit_code == 0, result.output
    assert "2 FinalReports hold sample Z1" in flat(result.stderr)
    assert run_json(inputs)["finalreport"]["repeated_samples"].keys() == {"Z1"}
    assert "Z1" not in run_json(inputs)["sample_matching"]["unused_vcf_samples"]


def test_samples_with_different_snps_are_a_stop_without_remove_ais_advice(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    calls = trio_genotypes()["P1"]
    write_final_report(inputs["reports"] / "P1.FinalReport.txt", "P1", calls[:-1])

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert isinstance(result.exception, InputError)
    assert str(result.exception) == (
        "Samples have different sets of SNPs. Check before proceeding, or give "
        "--common-snps to keep the SNPs that every sample reports."
    )


def test_a_sample_name_comes_from_the_file_name_without_a_sample_id_column(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    for sample in ("P1", "P2", "C1"):
        path = inputs["reports"] / f"{sample}.FinalReport.txt"
        text = path.read_text().replace("Sample ID\tSNP Name", "SNP Name")
        lines = text.splitlines()
        head = lines.index("[Data]")
        rows = [
            lines[i] if i <= head + 1 else lines[i].split("\t", 1)[1]
            for i in range(len(lines))
        ]
        path.write_text("\n".join(rows) + "\n")

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert run_json(inputs)["samples"] == ["P1", "P2", "C1"]


def positioned(inputs: dict[str, Path], shift: int) -> None:
    """Rewrite the reports with `Chr` and `Position` columns, `shift` bp off."""
    for sample in ("P1", "P2", "C1"):
        path = inputs["reports"] / f"{sample}.FinalReport.txt"
        lines = path.read_text().splitlines()
        head = lines.index("[Data]") + 1
        out = lines[:head] + [lines[head] + "\tChr\tPosition"]
        for i, line in enumerate(lines[head + 1 :]):
            out.append(f"{line}\t1\t{1000 * (i + 1) + shift}")
        path.write_text("\n".join(out) + "\n")


def test_report_positions_that_agree_with_the_annotation_run(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    positioned(inputs, shift=0)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert run_json(inputs)["finalreport"]["positions_compared"] == SNPS


def test_report_positions_on_another_build_warn_and_the_run_goes_on(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    positioned(inputs, shift=250_000)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert "3 FinalReports are probably not on the annotation's build" in flat(
        result.stderr
    )
    assert "where 0% of 120 SNPs agree" in flat(result.stderr)
    report = run_json(inputs)["finalreport"]
    assert report["position_agreement"] == 0.0
    assert report["matched"] == SNPS


def test_the_lowest_position_agreement_over_all_files_is_recorded(
    inputs: dict[str, Path],
) -> None:
    # Arrange: only C1 is on another build.
    positioned(inputs, shift=0)
    path = inputs["reports"] / "C1.FinalReport.txt"
    lines = path.read_text().splitlines()
    head = lines.index("[Data]") + 2
    shifted = [f"{line.rsplit(chr(9), 1)[0]}\t1" for line in lines[head:]]
    shifted = [f"{line}\t{999_999 + i}" for i, line in enumerate(shifted)]
    path.write_text("\n".join(lines[:head] + shifted) + "\n")

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert run_json(inputs)["finalreport"]["position_agreement"] == 0.0


def test_a_finalreport_run_has_no_filters_or_absent_window_in_run_json(
    inputs: dict[str, Path],
) -> None:
    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    summary = run_json(inputs)
    assert summary["filters"] is None
    assert "absent_window" not in summary


@pytest.mark.parametrize(
    ("names", "expected"),
    [
        (("fam_FinalReport1.txt", "fam_FinalReport2.txt", "fam_FinalReport3.txt"),
         ["fam_1", "fam_2", "fam_3"]),
        (("FinalReport_P1.txt", "FinalReport_P2.txt", "FinalReport_C1.txt"),
         ["P1", "P2", "C1"]),
    ],
)  # fmt: skip
def test_names_from_files_without_a_sample_id_keep_what_is_not_the_word(
    inputs: dict[str, Path], names: tuple[str, ...], expected: list[str]
) -> None:
    # Arrange: no Sample ID column, one file per sample.
    for old, new in zip(("P1", "P2", "C1"), names, strict=True):
        path = inputs["reports"] / f"{old}.FinalReport.txt"
        lines = path.read_text().splitlines()
        body = [line.split("\t", 1)[1] if "\t" in line else line for line in lines]
        path.unlink()
        (inputs["reports"] / new).write_text("\n".join(body) + "\n")
    inputs["ped"].write_text("\n".join(f"F {s} 0 0 1 1" for s in expected) + "\n")

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert run_json(inputs)["samples"] == expected


def test_a_blank_line_after_the_data_header_is_skipped(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    path = inputs["reports"] / "P1.FinalReport.txt"
    path.write_text(path.read_text().replace(f"{HEADER}\n", f"{HEADER}\n\n"))

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert run_json(inputs)["samples"] == ["P1", "P2", "C1"]


V2_POPULATIONS = ("CEU", "YRI")


def write_v2_annotation(
    path: Path,
    rows: list[dict],
    panel: bool = False,
    converted: bool = False,
    native: bool = False,
) -> Path:
    """A version-2 annotation of `rows` (chrom, pos, id, alleles, CEU, YRI).

    An array annotation has no `ref` and `alt`; a panel annotation (`panel`) has them.
    A `converted` file has the `source_sha256` line that `annot convert-legacy` writes.
    """
    frame = pl.DataFrame(
        rows, schema_overrides={"ref": pl.String, "alt": pl.String}
    ).with_columns(
        pl.col("allele_a").alias("ref") if panel else pl.col("ref"),
        pl.col("allele_b").alias("alt") if panel else pl.col("alt"),
        pl.coalesce("rsid", "id").alias("rsid"),
        (pl.col("pos") / 1000).alias("cm"),
    )
    meta = {"build": "GRCh37", "populations": ",".join(V2_POPULATIONS)}
    if converted:
        meta["source_sha256"] = "0" * 64
    if native:
        meta["manifest"] = "chip.csv"
    write_annotation_v2(path, frame.select(*COLUMNS, *V2_POPULATIONS), meta)
    return path


def v2_row(
    name: str,
    pos: int,
    alleles: tuple[str | None, str | None],
    ceu: float | None = 0.4,
    chrom: str = "1",
) -> dict:
    return {
        "chrom": chrom,
        "pos": pos,
        "id": name,
        "allele_a": alleles[0],
        "allele_b": alleles[1],
        "CEU": ceu,
        "YRI": 0.5,
        "ref": None,
        "alt": None,
        "rsid": None,
    }


def test_a_converted_annotation_gives_the_same_run_as_the_legacy_one(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    legacy_out = inputs["out"]
    v2_out = inputs["out"].parent / "out_v2"
    v2 = inputs["annot"].parent / "annot.v2.tsv.gz"
    write_legacy_conversion(v2, convert_legacy(inputs["annot"]))
    runner = CliRunner()

    # Act
    legacy = runner.invoke(app, run_args(inputs, *OPTIONS))
    inputs["annot"], inputs["out"] = v2, v2_out
    result = runner.invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert legacy.exit_code == 0, legacy.output
    assert result.exit_code == 0, result.output
    for name in ("MendelErrors.txt", "MendelErrorsPerSample.txt", "pedigree.txt"):
        assert (v2_out / name).read_bytes() == (legacy_out / name).read_bytes()
    theirs = json.loads((legacy_out / "run.json").read_text())["finalreport"]
    assert run_json(inputs)["finalreport"] == theirs
    assert run_json(inputs)["annotation"]["linkdatagen_annotation"] == "2"


@pytest.mark.divergence(58)
def test_a_version_2_array_annotation_keeps_non_rs_names_but_drops_unusable_rows(
    tmp_path: Path,
) -> None:
    # Arrange
    path = write_v2_annotation(
        tmp_path / "chip.tsv.gz",
        [
            v2_row("rs1", 100, ("A", "G"), ceu=0.958),
            v2_row("rs2", 200, ("A", "T")),  # strand-ambiguous
            v2_row("rs3", 300, ("C", "G")),  # strand-ambiguous
            v2_row("rs4", 400, ("A", "C"), ceu=None),  # no frequency for CEU
            v2_row("cnv5", 500, ("A", "C")),  # not an rs name, and kept
            v2_row("rs6", 600, (None, None)),  # an indel in the legacy file
            v2_row("rs7", 700, ("A", "C")),
            v2_row("rs7", 710, ("A", "G"), ceu=0.3),  # a duplicate: the last stays
        ],
        native=True,
    )

    # Act
    markers, header = array_annotation(path, "CEU")

    # Assert
    assert markers.frame["id"].to_list() == ["rs1", "cnv5", "rs7"]
    assert markers.frame["pos"].to_list() == [100, 500, 710]
    assert markers.freq_allele == "A"
    # 1 - 0.958 is 0.04200000000000004 in floats; the text gives the exact 0.042.
    assert markers.frame["CEU"].to_list() == [0.042, 0.6, 0.7]
    assert header.populations == V2_POPULATIONS


def test_a_version_2_array_annotation_with_probe_ids_in_rsid_warns_once(
    tmp_path: Path,
) -> None:
    # Arrange: the layout that `annot convert-legacy` of v0.1.0 wrote
    rows = [
        v2_row("rs1", 100, ("A", "G")) | {"rsid": "P_rs1"},
        v2_row("rs7", 700, ("A", "C")) | {"rsid": "P_rs7"},
        v2_row("rs7", 710, ("A", "C")) | {"rsid": "P_rs7"},  # a duplicate: counted once
    ]
    path = write_v2_annotation(tmp_path / "chip.tsv.gz", rows, converted=True)

    # Act
    with pytest.warns(FinalReportWarning, match="convert-legacy") as caught:
        array_annotation(path, "CEU")

    # Assert
    messages = [str(w.message) for w in caught if "rsid" in str(w.message)]
    assert len(messages) == 1
    assert "id rs1, rsid P_rs1" in messages[0]
    assert "2 markers" in messages[0]


def test_a_version_2_array_annotation_not_from_the_converter_does_not_warn(
    tmp_path: Path,
) -> None:
    # Arrange
    rows = [v2_row("rs1", 100, ("A", "G")) | {"rsid": "P_rs1"}]
    path = write_v2_annotation(tmp_path / "chip.tsv.gz", rows)

    # Act
    with warnings.catch_warnings():
        warnings.simplefilter("error", FinalReportWarning)
        markers, _ = array_annotation(path, "CEU")

    # Assert
    assert markers.frame["id"].to_list() == ["rs1"]


def test_a_version_2_array_annotation_with_matching_rsid_does_not_warn(
    tmp_path: Path,
) -> None:
    # Arrange
    path = write_v2_annotation(
        tmp_path / "chip.tsv.gz", [v2_row("rs1", 100, ("A", "G"))]
    )

    # Act
    with warnings.catch_warnings():
        warnings.simplefilter("error", FinalReportWarning)
        markers, _ = array_annotation(path, "CEU")

    # Assert
    assert markers.frame["id"].to_list() == ["rs1"]


def test_a_version_2_annotation_of_a_panel_is_refused(tmp_path: Path) -> None:
    # Arrange
    path = write_v2_annotation(
        tmp_path / "panel.tsv.gz", [v2_row("rs1", 100, ("A", "G"))], panel=True
    )

    # Act
    with pytest.raises(InputError) as refused:
        array_annotation(path, "CEU")

    # Assert
    assert "annotation of a sequenced panel" in str(refused.value)
    assert "annot convert-legacy" in str(refused.value)


def test_a_version_2_array_annotation_needs_the_population(tmp_path: Path) -> None:
    # Arrange
    path = write_v2_annotation(
        tmp_path / "chip.tsv.gz", [v2_row("rs1", 100, ("A", "G"))]
    )

    # Act
    with pytest.raises(InputError) as refused:
        array_annotation(path, "TSI")

    # Assert
    assert "population TSI is not in the annotation; choose from CEU, YRI" in str(
        refused.value
    )


def test_a_version_2_array_annotation_with_no_usable_marker_stops(
    tmp_path: Path,
) -> None:
    # Arrange
    path = write_v2_annotation(
        tmp_path / "chip.tsv.gz", [v2_row("rs1", 100, ("A", "T"))]
    )

    # Act
    with pytest.raises(InputError) as refused:
        array_annotation(path, "CEU")

    # Assert
    assert "no usable SNPs for the selected population" in str(refused.value)


def test_an_annotation_that_is_not_for_arrays_is_refused(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "universal.txt"
    path.write_text("# Minimum LINKDATAGEN revision 1\nrs1\t1\n")

    # Act
    with pytest.raises(InputError) as refused:
        array_annotation(path, "CEU")

    # Assert
    assert "is not an array annotation for --finalreport" in str(refused.value)


def v2_chip_rows(extra: list[dict]) -> list[dict]:
    """Version-2 rows for the trio's SNPs rs1 to rs120, then `extra` rows."""
    rows = [
        v2_row(snp_name(i), 1000 * (i + 1), ("A", ALLELES[i % 4][1]))
        for i in range(SNPS)
    ]
    return rows + extra


@pytest.mark.parametrize("alleles", [("G", "A"), ("C", "T"), ("G", "T")])
def test_a_version_2_snp_without_a_first_is_a_stop_when_the_run_uses_it(
    inputs: dict[str, Path], alleles: tuple[str, str]
) -> None:
    # Arrange
    rows = v2_chip_rows([])
    rows[ERROR_SNP + 1] = v2_row("rs7", 7000, alleles)
    inputs["annot"] = write_v2_annotation(inputs["annot"].with_suffix(".gz"), rows)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert isinstance(result.exception, InputError)
    assert f"SNP rs7 ({alleles[0]}/{alleles[1]}) does not have A as its first" in str(
        result.exception
    )


def test_a_version_2_snp_without_a_first_that_the_run_does_not_use_is_ignored(
    inputs: dict[str, Path],
) -> None:
    # Arrange: G/A rows on Y, in the X PAR, as a duplicate that the last row
    # replaces, and at a SNP that no FinalReport has.
    extra = [
        v2_row("rs900", 100, ("G", "A"), chrom="Y"),
        v2_row("rs901", 100000, ("G", "A"), chrom="X"),
        v2_row("rs902", 300000, ("G", "A")),
    ]
    rows = v2_chip_rows(extra)
    rows.insert(1, v2_row("rs2", 2000, ("G", "A")))
    inputs["annot"] = write_v2_annotation(inputs["annot"].with_suffix(".gz"), rows)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output


@pytest.mark.parametrize("frequency", [1.2, -0.1])
def test_a_version_2_frequency_out_of_range_is_a_stop(
    tmp_path: Path, frequency: float
) -> None:
    # Arrange
    path = write_v2_annotation(
        tmp_path / "chip.tsv.gz",
        [v2_row("rs1", 100, ("A", "G")), v2_row("rs2", 200, ("A", "C"), ceu=frequency)],
    )

    # Act
    with pytest.raises(InputError) as refused:
        array_annotation(path, "CEU")

    # Assert
    assert f"Allele frequency out of 0 to 1 range: {frequency}." in str(refused.value)


@pytest.mark.divergence(55)
@pytest.mark.parametrize("option", ["min_maf", "max_maf"])
def test_a_version_2_frequency_out_of_range_is_a_stop_with_a_maf_option(
    tmp_path: Path, option: str
) -> None:
    # Arrange: rs2 is out of range and is dropped by the filter, which must not hide it
    path = write_v2_annotation(
        tmp_path / "chip.tsv.gz",
        [v2_row("rs1", 100, ("A", "G")), v2_row("rs2", 200, ("A", "C"), ceu=1.2)],
    )

    # Act
    with pytest.raises(InputError) as refused:
        read_with_maf(path, {option: 0.3})

    # Assert
    assert "Allele frequency out of 0 to 1 range: 1.2." in str(refused.value)


@pytest.mark.parametrize(
    ("extra", "named"),
    [({"min_maf": 0.5}, "--min-maf 0.5"), ({"max_maf": 0.01}, "--max-maf 0.01")],
)
def test_maf_options_that_remove_every_array_marker_are_named_in_the_error(
    tmp_path: Path, extra: dict[str, float], named: str
) -> None:
    # Arrange: one marker at 0.3 that both options drop
    path = write_v2_annotation(
        tmp_path / "chip.tsv.gz", [v2_row("rs1", 100, ("A", "G"), ceu=0.3)]
    )

    # Act
    with pytest.raises(InputError) as refused:
        read_with_maf(path, extra)

    # Assert
    assert named in str(refused.value)
    assert "removed every annotation marker" in str(refused.value)


@pytest.mark.divergence(55)
def test_a_version_2_nan_frequency_is_a_stop_with_a_maf_option(
    tmp_path: Path,
) -> None:
    # Arrange
    path = write_v2_annotation(
        tmp_path / "chip.tsv.gz",
        [v2_row("rs1", 100, ("A", "G")), v2_row("rs2", 200, ("A", "C"), ceu=np.nan)],
    )

    # Act
    with pytest.raises(InputError) as refused:
        array_annotation(path, "CEU", min_maf=0.3)

    # Assert
    assert "Allele frequency out of 0 to 1 range" in str(refused.value)


def test_a_version_2_annotation_without_populations_says_so(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "chip.tsv.gz"
    frame = pl.DataFrame(
        {
            "chrom": ["1"],
            "pos": [100],
            "id": ["rs1"],
            "rsid": ["rs1"],
            "ref": [None],
            "alt": [None],
            "allele_a": ["A"],
            "allele_b": ["G"],
            "cm": [0.1],
        },
        schema_overrides={"ref": pl.String, "alt": pl.String},
    )
    write_annotation_v2(path, frame, {"build": "GRCh37"})

    # Act
    with pytest.raises(InputError) as refused:
        array_annotation(path, "CEU")

    # Assert
    assert str(refused.value) == "the annotation has no population frequencies"


def test_the_build_warning_says_unknown_for_a_file_without_a_build(
    tmp_path: Path,
) -> None:
    # Arrange
    off_build = {tmp_path / "P1.FinalReport.txt": (200, 0.1)}

    # Act
    with pytest.warns(FinalReportWarning) as caught:
        warn_of_build(off_build, "unknown")

    # Assert
    assert "annotation's build (unknown): 10% of 200 SNPs" in str(caught[0].message)


def test_annotation_markers_the_reports_lack_do_not_lower_call_coverage(
    inputs: dict[str, Path],
) -> None:
    # Arrange: the annotation has 25% more markers than the reports.
    write_annotation(inputs["annot"], count=SNPS * 5 // 4)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    status = run_json(inputs)["population_fit"]["status"]
    assert "low call coverage" not in status


@pytest.mark.parametrize("pop", ["EUR", "ceu"])
def test_a_population_outside_the_hapmap_columns_is_a_stop(
    inputs: dict[str, Path], pop: str
) -> None:
    # Arrange
    args = run_args(inputs, *OPTIONS)
    args[args.index("CEU")] = pop

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert isinstance(result.exception, InputError)
    assert f"population {pop} is not in the annotation; choose from CEU" in str(
        result.exception
    )


def test_an_empty_region_stops_with_the_filtering_message(
    inputs: dict[str, Path],
) -> None:
    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS, "--regions", "5"))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "no annotation markers left after filtering" in str(result.exception)


def test_final_reports_are_found_with_any_case_and_separators(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    reports = inputs["reports"]
    (reports / "P1.FinalReport.txt").rename(reports / "P1_Final_Report.TXT")

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert run_json(inputs)["samples"] == ["P1", "P2", "C1"]


def test_absent_window_with_finalreport_names_the_vcf_only_options(
    inputs: dict[str, Path],
) -> None:
    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--absent-window", "5"))

    # Assert
    assert result.exit_code == 2
    assert "only applies to --vcf" in flat(result.output)


def test_an_indel_in_one_sample_is_dropped_for_every_sample(
    inputs: dict[str, Path],
) -> None:
    # Arrange: rs999 is an indel call in P1 and `--` in the others.
    for sample, pair in (("P1", "ID"), ("P2", "--"), ("C1", "--")):
        calls = trio_genotypes()[sample]
        extra = (("rs999", pair),)
        write_final_report(
            inputs["reports"] / f"{sample}.FinalReport.txt", sample, calls, extra
        )

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert run_json(inputs)["finalreport"]["snps_in_reports"] == SNPS


def test_common_snps_keeps_what_every_sample_reports_and_warns(
    inputs: dict[str, Path],
) -> None:
    # Arrange: only P1 reports rs999.
    calls = trio_genotypes()["P1"]
    write_final_report(
        inputs["reports"] / "P1.FinalReport.txt", "P1", calls, (("rs999", "AG"),)
    )

    # Act
    stopped = CliRunner().invoke(app, run_args(inputs, *OPTIONS))
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS, "--common-snps"))

    # Assert
    assert isinstance(stopped.exception, InputError)
    assert result.exit_code == 0, result.output
    assert "1 SNPs are not reported by every sample" in result.stderr
    assert run_json(inputs)["finalreport"]["snps_in_reports"] == SNPS + 1


def test_common_snps_needs_finalreport(inputs: dict[str, Path]) -> None:
    # Arrange
    vcf = inputs["ped"].parent / "x.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n")
    args = run_args(inputs, "--common-snps")
    args[args.index("--finalreport") : args.index("--finalreport") + 2] = [
        "--vcf",
        str(vcf),
    ]

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 2


def test_a_repeated_sample_nobody_uses_is_left_out_with_a_warning(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    for name in ("one", "two"):
        write_final_report(
            inputs["reports"] / f"{name}.FinalReport.txt",
            "X7",
            trio_genotypes()["C1"],
        )

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert "2 FinalReports hold sample X7" in result.stderr
    assert run_json(inputs)["samples"] == ["P1", "P2", "C1"]


def test_compressed_reports_with_upper_case_suffixes_are_found(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    import bz2

    path = inputs["reports"] / "P1.FinalReport.txt"
    packed = inputs["reports"] / "P1.FinalReport.TXT.BZ2"
    packed.write_bytes(bz2.compress(path.read_bytes()))
    path.unlink()

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert run_json(inputs)["samples"] == ["P1", "P2", "C1"]


def test_a_file_that_is_not_a_finalreport_is_a_stop_that_names_it(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    (inputs["reports"] / "notes.FinalReport.txt").write_text("just some notes\n")

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "notes.FinalReport.txt: no [Data] section" in str(result.exception)


def test_an_unreadable_file_that_an_individual_needs_is_a_stop(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    (inputs["reports"] / "P1.FinalReport.txt").write_text("truncated\n")

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "1 FinalReport is not readable" in str(result.exception)
    assert "P1.FinalReport.txt: no [Data] section" in str(result.exception)


def test_a_truncated_project_file_stops_the_run_and_names_the_file(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange: a gzip project file cut in half, holding all three samples.
    import gzip

    project = tmp_path / "project"
    project.mkdir()
    whole = project / "whole.txt"
    write_project_report(whole, trio_genotypes())
    packed = gzip.compress(whole.read_bytes())
    whole.unlink()
    (project / "Project_FinalReport.txt.gz").write_bytes(packed[: len(packed) // 2])

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS, source=f"{project}/"))

    # Assert
    assert isinstance(result.exception, InputError)
    message = str(result.exception)
    assert "Project_FinalReport.txt.gz" in message
    assert "fix or remove these files and run again" in message


def test_a_stray_unreadable_file_stops_the_run_and_says_what_to_do(
    inputs: dict[str, Path],
) -> None:
    # Arrange: a QC export sits next to the reports; a second one is also bad.
    (inputs["reports"] / "QC_FinalReport.txt").write_text("not a report\n")
    (inputs["reports"] / "QC2_FinalReport.txt").write_text("not a report either\n")

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert isinstance(result.exception, InputError)
    message = str(result.exception)
    assert "2 FinalReports are not readable" in message
    assert "QC_FinalReport.txt" in message and "QC2_FinalReport.txt" in message
    assert "fix or remove these files and run again" in message


def test_a_corrupt_gzip_file_is_skipped_not_a_traceback(
    inputs: dict[str, Path],
) -> None:
    # Arrange: valid header, damaged deflate data in the middle.
    import gzip

    packed = bytearray(gzip.compress(("x" * 50000).encode()))
    middle = len(packed) // 2
    packed[middle : middle + 8] = b"\xff" * 8
    (inputs["reports"] / "Bad_FinalReport.txt.gz").write_bytes(bytes(packed))

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "Bad_FinalReport.txt.gz: " in str(result.exception)


def test_a_comma_separated_export_is_named_as_such(inputs: dict[str, Path]) -> None:
    # Arrange
    (inputs["reports"] / "Csv_FinalReport.txt").write_text(
        "[Data]\nSample ID,SNP Name,Allele1 - Top,Allele2 - Top\nA,rs1,A,G\n"
    )

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "the [Data] section is not tab-separated" in str(result.exception)


def test_a_sample_with_no_rs_named_snps_is_a_stop_that_names_the_file(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    path = inputs["reports"] / "P1.FinalReport.txt"
    path.write_text(path.read_text().replace("\trs", "\tGSA-rs"))

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "P1.FinalReport.txt" in str(result.exception)
    assert "sample P1 in " in str(result.exception)
    assert "has no SNP names like rs123" in str(result.exception)
    assert "annotation markers" not in str(result.exception)


def test_an_unreadable_file_next_to_a_good_one_for_the_same_sample_is_a_stop(
    inputs: dict[str, Path],
) -> None:
    # Arrange: P1 has a good .txt and a broken .tsv; the name P1 is the same.
    (inputs["reports"] / "P1.FinalReport.tsv").write_text("truncated\n")

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "P1.FinalReport.tsv: no [Data] section" in str(result.exception)


def test_a_file_with_two_samples_where_only_one_is_in_the_pedigree(
    inputs: dict[str, Path],
) -> None:
    # Arrange: P1 shares a file with Z9, who is not in the pedigree.
    calls = trio_genotypes()
    (inputs["reports"] / "P1.FinalReport.txt").unlink()
    write_project_report(
        inputs["reports"] / "Mixed.FinalReport.txt",
        {"P1": calls["P1"], "Z9": calls["C1"]},
    )

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert run_json(inputs)["samples"] == ["P1", "P2", "C1"]
    assert run_json(inputs)["sample_matching"]["unused_vcf_samples"] == ["Z9"]


def test_samples_nobody_wants_are_named_but_their_calls_are_not_kept(
    tmp_path: Path,
) -> None:
    # Arrange
    path = tmp_path / "Project.FinalReport.txt"
    write_project_report(path, trio_genotypes())

    # Act
    parsed = parse_final_report(path, {"P2"})

    # Assert
    assert parsed.names == ("P1", "P2", "C1")
    assert list(parsed.samples) == ["P2"]


def test_snps_dropped_for_an_indel_in_another_sample_are_counted_and_warned(
    inputs: dict[str, Path],
) -> None:
    # Arrange: rs50 is an indel call in P1 and `--` in the others; rs999 is an indel
    # call in P1 that the annotation does not have, so it is not counted.
    for sample, pair in (("P1", "ID"), ("P2", "--"), ("C1", "--")):
        calls = trio_genotypes()[sample]
        calls[49] = pair
        write_final_report(
            inputs["reports"] / f"{sample}.FinalReport.txt",
            sample,
            calls,
            (("rs999", "ID" if sample == "P1" else "--"),),
        )

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert run_json(inputs)["finalreport"]["indel_snps"] == 1
    assert "1 SNPs have an insertion or deletion call" in flat(result.stderr)


def test_a_repeated_sample_nobody_uses_is_warned_of_once(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    for name in ("one", "two"):
        write_final_report(
            inputs["reports"] / f"{name}.FinalReport.txt",
            "X7",
            trio_genotypes()["C1"],
        )

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert flat(result.stderr).count("X7") == 1


def test_common_snps_with_no_shared_snp_says_so(inputs: dict[str, Path]) -> None:
    # Arrange: each sample reports its own SNP names.
    for sample in ("P1", "P2", "C1"):
        write_final_report(
            inputs["reports"] / f"{sample}.FinalReport.txt",
            sample,
            [],
            ((f"rs90{sample[-1]}", "AG"),),
        )

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS, "--common-snps"))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "no SNP is reported by every sample" in str(result.exception)


@pytest.mark.parametrize(
    "header", ["Sample ID\tSNP Name\tAllele1 - AB\tAllele2 - AB",
               "Sample ID\tSNP Name\tAllele1 - Forward\tAllele2 - Forward"]
)  # fmt: skip
def test_an_export_without_top_alleles_is_unreadable(
    inputs: dict[str, Path], header: str
) -> None:
    # Arrange: the stray file is not a sample the pedigree looks for, and still stops.
    (inputs["reports"] / "Ab_FinalReport.txt").write_text(
        f"[Data]\n{header}\nQ1\trs1\tA\tB\n"
    )

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "missing column(s) Allele1 - Top, Allele2 - Top" in str(result.exception)
    assert "export the Top-strand alleles" in str(result.exception)


def test_an_ab_only_export_of_a_needed_sample_is_a_stop(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    path = inputs["reports"] / "P1.FinalReport.txt"
    path.write_text(path.read_text().replace("Top", "AB"))

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "missing column(s)" in str(result.exception)


def test_a_blank_line_between_data_and_the_header_is_skipped(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    path = inputs["reports"] / "P1.FinalReport.txt"
    path.write_text(path.read_text().replace("[Data]\n", "[Data]\n\n"))

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert run_json(inputs)["samples"] == ["P1", "P2", "C1"]
    assert "P1.FinalReport.txt" not in result.stderr


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("Proj_FinalReport_1.txt", "Proj_1"),
        ("P1_FinalReport.txt", "P1"),
        ("P1.FinalReport.txt.gz", "P1"),
        ("FinalReport_P1.txt", "P1"),
        ("fam_FinalReport1.txt", "fam_1"),
    ],
)
def test_a_sample_name_from_a_file_name_keeps_one_separator(
    name: str, expected: str
) -> None:
    # Arrange
    path = Path(name)

    # Act
    sample = name_from_file(path)

    # Assert
    assert sample == expected


def test_a_project_file_without_sample_ids_named_after_a_sample_is_a_stop(
    inputs: dict[str, Path],
) -> None:
    # Arrange: three samples in P1.FinalReport.txt and no Sample ID column.
    rows = [
        f"{snp_name(i)}\t{pair[0]}\t{pair[1]}"
        for calls in trio_genotypes().values()
        for i, pair in enumerate(calls)
    ]
    (inputs["reports"] / "P1.FinalReport.txt").write_text(
        "[Data]\nSNP Name\tAllele1 - Top\tAllele2 - Top\n" + "\n".join(rows) + "\n"
    )

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert isinstance(result.exception, InputError)
    message = str(result.exception)
    assert "P1.FinalReport.txt: " in message
    assert "appears more than once for sample P1" in message
    assert "without a Sample ID column" in message


def test_a_sample_name_keeps_a_dot_that_is_not_an_extension() -> None:
    # Arrange
    path = Path("NA12878.1_FinalReport.gz")

    # Act
    sample = name_from_file(path)

    # Assert
    assert sample == "NA12878.1"


def test_one_file_on_another_build_gets_a_singular_warning(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    positioned(inputs, shift=250_000)
    for sample in ("P2", "C1"):
        write_final_report(
            inputs["reports"] / f"{sample}.FinalReport.txt",
            sample,
            trio_genotypes()[sample],
        )

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    stderr = flat(result.stderr)
    assert result.exit_code == 0, result.output
    assert "1 FinalReports" not in stderr
    assert "P1.FinalReport.txt is probably not on the annotation's build" in stderr


def test_a_link_to_a_report_is_read_once_and_recorded(inputs: dict[str, Path]) -> None:
    # Arrange
    (inputs["reports"] / "P1_link.FinalReport.txt").symlink_to(
        inputs["reports"] / "P1.FinalReport.txt"
    )

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert "reading it once" in result.stderr
    assert len(run_json(inputs)["finalreport"]["duplicate_files"]) == 1
    assert len(run_json(inputs)["final_reports"]) == 3


def test_a_spec_ending_in_a_slash_that_is_not_a_folder_stops(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange: `reports2/` does not exist, but `reports2` would be read as a prefix.
    (tmp_path / "reports2_FinalReport.txt").write_text("x\n")
    spec = f"{tmp_path}/reports2/"

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS, source=spec))

    # Assert
    assert isinstance(result.exception, InputError)
    assert f"folder {spec} does not exist" in str(result.exception)


def skipped_names_of(annotation: Path, tmp_path: Path) -> int:
    """Distinct names `read_files` skips in a report that has a name the annotation
    filters out (`cnv5`, no CEU frequency) and a name it never had (`cnvi9`)."""
    report = tmp_path / "P1.FinalReport.txt"
    write_final_report(
        report, "P1", ["AG"], extra=(("cnv5", "AC"), ("cnvi9", "AC"), ("rs99", "AC"))
    )
    markers, _ = array_annotation(annotation, "CEU")

    found = read_files([report], {"P1"}, markers)

    return found.skipped_names


def test_a_marker_the_array_annotation_filters_out_is_not_a_skipped_name(
    tmp_path: Path,
) -> None:
    # Arrange
    rows = [
        v2_row("rs1", 100, ("A", "G")),
        v2_row("cnv5", 500, ("A", "C"), ceu=None),  # filtered: no CEU frequency
    ]
    annotation = write_v2_annotation(tmp_path / "chip.tsv.gz", rows, native=True)

    # Act
    skipped = skipped_names_of(annotation, tmp_path)

    # Assert: only `cnvi9` is in neither the annotation nor rs-like.
    assert skipped == 1


def test_an_original_annotation_skips_non_rs_names_without_a_warning(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    path = inputs["reports"] / "P1.FinalReport.txt"
    path.write_text(path.read_text() + "P1\tcnvi0001\tA\tG\n")

    # Act
    with warnings.catch_warnings():
        warnings.simplefilter("error", FinalReportWarning)
        result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output
    assert run_json(inputs)["finalreport"]["skipped_names"] == 1


def gsa_named_report(path: Path) -> Path:
    path.write_text(
        "[Data]\nSample ID\tSNP Name\tAllele1 - Top\tAllele2 - Top\n"
        "S1\trs1\tA\tG\nS1\tGSA-rs2\tA\tA\nS1\tGSA-rs3\tA\tA\n"
    )
    return path


@pytest.mark.parametrize(
    ("kind", "read", "skipped"),
    [
        ("converted", {"rs1"}, {"GSA-rs2", "GSA-rs3"}),  # as r997 reads legacy ones
        ("neither", {"rs1"}, {"GSA-rs2", "GSA-rs3"}),  # no `##manifest`, no source
        ("native", {"rs1", "GSA-rs2"}, {"GSA-rs3"}),
    ],
)
def test_non_rs_names_are_read_only_for_a_from_manifest_annotation(
    tmp_path: Path, kind: str, read: set[str], skipped: set[str]
) -> None:
    # Arrange: three kinds of annotation, each holding GSA-rs2.
    rows = [
        v2_row("rs1", 100, ("A", "G")),
        v2_row("GSA-rs2", 200, ("A", "C")),
    ]
    annotation = write_v2_annotation(
        tmp_path / "chip.tsv.gz",
        rows,
        converted=kind == "converted",
        native=kind == "native",
    )
    markers, _ = array_annotation(annotation, "CEU")
    report = gsa_named_report(tmp_path / "S1.FinalReport.txt")

    # Act
    parsed = parse_final_report(
        report,
        None,
        reference_positions(markers),
        pass_through=markers.unfiltered_ids,
    )

    # Assert
    assert set(parsed.samples["S1"].calls) == read
    assert parsed.skipped == skipped


BOUNDARY_FREQUENCIES = (0.01, 0.07, 0.93, 0.33, 0.67, 0.43, 0.57, 0.5, 0.96)
"""Allele-A frequencies whose `1 - m` differs from the decimal in floats."""


def write_boundary_annotation(path: Path) -> None:
    """A legacy annotation of one A/G SNP per boundary frequency (rs1, rs2, ...)."""
    columns = (
        "Probe_set_ID rs_name Chrom Strand HapMapII_genetic_map_position "
        "physical_position_build37 SNP_type allele_frequencies_CEU ASW CHB CHD GIH "
        "JPT LWK MEX MKK TSI YRI"
    )
    na = "\t".join(["NA"] * 10)
    rows = [columns] + [
        f"rs{i + 1}\trs{i + 1}\t1\t*\t{0.1 * (i + 1):.1f}\t{1000 * (i + 1)}"
        f"\tA/G\t{freq}\t{na}"
        for i, freq in enumerate(BOUNDARY_FREQUENCIES)
    ]
    path.write_text("\n".join(rows) + "\n")


def r997_min_maf_keeps(min_maf: float) -> list[str]:
    """Names r997 keeps for `-minMAF`, from the allele-A text and float arithmetic."""
    return [
        f"rs{i + 1}"
        for i, freq in enumerate(BOUNDARY_FREQUENCIES)
        if not (freq < min_maf or freq > (1 - min_maf))
    ]


def r997_max_maf_keeps(max_maf: float) -> list[str]:
    """Names r997 keeps for `-maxMAF`."""
    return [
        f"rs{i + 1}"
        for i, freq in enumerate(BOUNDARY_FREQUENCIES)
        if not (freq > max_maf and freq < (1 - max_maf))
    ]


@pytest.mark.parametrize("form", ["legacy", "converted"])
@pytest.mark.parametrize("option", ["min_maf", "max_maf"])
@pytest.mark.parametrize("threshold", [0.07, 0.33, 0.43])
def test_maf_option_keeps_the_boundary_markers_r997_keeps(
    tmp_path: Path, threshold: float, option: str, form: str
) -> None:
    # Arrange
    legacy = tmp_path / "legacy.txt"
    write_boundary_annotation(legacy)
    converted = tmp_path / "converted.tsv.gz"
    write_legacy_conversion(converted, convert_legacy(legacy))
    path = {"legacy": legacy, "converted": converted}[form]
    expected = (r997_min_maf_keeps if option == "min_maf" else r997_max_maf_keeps)(
        threshold
    )

    # Act
    kept = read_with_maf(path, {option: threshold})[0].frame["id"]

    # Assert
    assert kept.to_list() == expected


@pytest.mark.divergence(55)
@pytest.mark.parametrize("option", ["min_maf", "max_maf"])
def test_a_legacy_frequency_out_of_range_is_a_stop_with_a_maf_option(
    tmp_path: Path, option: str
) -> None:
    # Arrange: the first row is out of range and the filter would drop it
    path = tmp_path / "legacy.txt"
    write_boundary_annotation(path)
    first = f"A/G\t{BOUNDARY_FREQUENCIES[0]}\t"
    path.write_text(path.read_text().replace(first, "A/G\t1.2\t", 1))

    # Act
    with pytest.raises(InputError) as refused:
        read_with_maf(path, {option: 0.3})

    # Assert
    assert "Allele frequency out of 0 to 1 range: 1.2." in str(refused.value)


@pytest.mark.divergence(55)
def test_max_maf_drops_a_stored_frequency_at_one_minus_the_threshold() -> None:
    # Arrange: 1 - 0.43 is 0.5700000000000001, so r997 drops a stored 0.57
    frame = pl.DataFrame({"CEU": [0.57]})

    # Act
    kept = filter_maf(frame, "CEU", None, 0.43)

    # Assert
    assert 1 - 0.43 > 0.57
    assert kept.is_empty()


def test_a_converted_annotation_drops_duplicates_after_the_maf_filter(
    tmp_path: Path,
) -> None:
    # Arrange: the last rs7 is outside the range, so the earlier one stays, as in r997
    path = write_v2_annotation(
        tmp_path / "chip.tsv.gz",
        [
            v2_row("rs7", 700, ("A", "C"), ceu=0.4),
            v2_row("rs7", 710, ("A", "C"), ceu=0.01),
            v2_row("rs8", 800, ("A", "C"), ceu=0.4),
        ],
    )

    # Act
    markers, _ = array_annotation(path, "CEU", min_maf=0.1)

    # Assert
    assert markers.frame["pos"].to_list() == [700, 800]


def test_the_no_usable_names_message_names_markers_only_for_a_from_manifest_file(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange: reports whose names are in no annotation, and a native annotation.
    for path in inputs["reports"].glob("*.txt"):
        path.write_text(path.read_text().replace("\trs", "\tGSA-rs"))
    rows = [v2_row("GSA-x", 100, ("A", "G"))]
    inputs["annot"] = write_v2_annotation(tmp_path / "chip.tsv.gz", rows, native=True)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "rs123 or names of annotation markers" in str(result.exception)


def test_a_version_2_array_file_without_manifest_keeps_only_rs_names(
    tmp_path: Path,
) -> None:
    # Arrange: neither `##manifest` nor `##source_sha256`.
    rows = [v2_row("rs1", 100, ("A", "G")), v2_row("cnv5", 500, ("A", "C"))]
    path = write_v2_annotation(tmp_path / "chip.tsv.gz", rows)

    # Act
    markers, _ = array_annotation(path, "CEU")

    # Assert
    assert markers.frame["id"].to_list() == ["rs1"]


def test_a_duplicate_across_a_region_edge_keeps_the_last_row_inside_the_regions(
    tmp_path: Path,
) -> None:
    # Arrange: the last rs7 lies outside the region, so r997 stores the earlier one
    path = write_v2_annotation(
        tmp_path / "chip.tsv.gz",
        [
            v2_row("rs7", 700, ("A", "C")),
            v2_row("rs7", 5000, ("A", "C")),
            v2_row("rs8", 800, ("A", "C")),
        ],
    )

    # Act
    markers, _ = array_annotation(path, "CEU", regions={"1": [(1, 1000)]})

    # Assert
    assert markers.frame["pos"].to_list() == [700, 800]


def test_a_legacy_duplicate_across_a_region_edge_keeps_the_last_row_inside(
    tmp_path: Path,
) -> None:
    # Arrange
    columns = (
        "Probe_set_ID rs_name Chrom Strand HapMapII_genetic_map_position "
        "physical_position_build37 SNP_type allele_frequencies_CEU ASW CHB CHD GIH "
        "JPT LWK MEX MKK TSI YRI"
    )
    na = "\t".join(["NA"] * 10)
    rows = [
        columns,
        f"rs7\trs7\t1\t*\t0.1\t700\tA/G\t0.4\t{na}",
        f"rs7\trs7\t1\t*\t0.2\t5000\tA/G\t0.4\t{na}",
    ]
    path = tmp_path / "legacy.txt"
    path.write_text("\n".join(rows) + "\n")

    # Act
    markers, _ = array_annotation(path, "CEU", regions={"1": [(1, 1000)]})

    # Assert
    assert markers.frame["pos"].to_list() == [700]


@pytest.mark.divergence(55)
def test_a_bad_frequency_on_a_row_outside_the_run_does_not_stop_an_array_read(
    tmp_path: Path,
) -> None:
    # Arrange: rs9 is on Y and rs10 is outside the region; both have frequency 1.7
    path = write_v2_annotation(
        tmp_path / "chip.tsv.gz",
        [
            v2_row("rs7", 700, ("A", "C")),
            v2_row("rs9", 900, ("A", "C"), ceu=1.7, chrom="Y"),
            v2_row("rs10", 9000, ("A", "C"), ceu=1.7),
        ],
    )

    # Act
    markers, _ = array_annotation(path, "CEU", min_maf=0.1, regions={"1": [(1, 1000)]})

    # Assert
    assert markers.frame["id"].to_list() == ["rs7"]


def test_run_config_rejects_a_maf_range_that_the_cli_would_refuse() -> None:
    # Arrange
    from pylinkdatagen.run.pipeline import RunConfig

    def build(min_maf: float | None = None, max_maf: float | None = None) -> RunConfig:
        return RunConfig(
            Path("p.ped"), (), Path("a.tsv.gz"), "CEU", min_maf=min_maf, max_maf=max_maf
        )

    # Act and assert
    with pytest.raises(InputError, match="min_maf must be a number from 0 to 0.5"):
        build(min_maf=0.7)
    with pytest.raises(InputError, match="max_maf must be a number from 0 to 0.5"):
        build(max_maf=float("nan"))
    with pytest.raises(InputError, match="min_maf must be at most max_maf"):
        build(min_maf=0.3, max_maf=0.2)


def read_with_maf(
    path: Path, options: dict[str, float]
) -> tuple[Markers, AnnotationHeader]:
    """`array_annotation` for CEU with `min_maf` and `max_maf` given by name."""
    return array_annotation(
        path, "CEU", min_maf=options.get("min_maf"), max_maf=options.get("max_maf")
    )


def test_a_narrow_region_keeps_the_full_position_reference(
    inputs: dict[str, Path],
) -> None:
    # Arrange: 120 markers on chromosome 1, and a region that holds only five
    positioned(inputs, shift=0)
    markers, _, positions = read_array_annotation(
        inputs["annot"], "CEU", regions={"1": [(1, 5000)]}
    )
    report = inputs["reports"] / "P1.FinalReport.txt"

    # Act
    found = read_files([report], {"P1"}, markers, positions=positions)

    # Assert
    assert markers.frame.height == 5
    assert found.positions_compared == SNPS
    assert found.positions_compared > MIN_POSITIONS_COMPARED


def test_a_marker_whose_last_row_is_on_y_is_lost_as_in_r997(tmp_path: Path) -> None:
    # Arrange: rs7 on chromosome 1 and again on Y, without --regions
    path = write_v2_annotation(
        tmp_path / "chip.tsv.gz",
        [
            v2_row("rs7", 700, ("A", "C")),
            v2_row("rs7", 710, ("A", "C"), chrom="Y"),
            v2_row("rs8", 800, ("A", "C")),
        ],
    )

    # Act
    markers, _ = array_annotation(path, "CEU")

    # Assert
    assert markers.frame["id"].to_list() == ["rs8"]


def test_a_marker_whose_last_row_is_on_y_is_lost_in_a_legacy_annotation(
    tmp_path: Path,
) -> None:
    # Arrange
    columns = (
        "Probe_set_ID rs_name Chrom Strand HapMapII_genetic_map_position "
        "physical_position_build37 SNP_type allele_frequencies_CEU ASW CHB CHD GIH "
        "JPT LWK MEX MKK TSI YRI"
    )
    na = "\t".join(["NA"] * 10)
    rows = [
        columns,
        f"rs7\trs7\t1\t*\t0.1\t700\tA/G\t0.4\t{na}",
        f"rs7\trs7\tY\t*\t0.2\t710\tA/G\t0.4\t{na}",
        f"rs8\trs8\t1\t*\t0.3\t800\tA/G\t0.4\t{na}",
    ]
    path = tmp_path / "legacy.txt"
    path.write_text("\n".join(rows) + "\n")

    # Act
    markers, _ = array_annotation(path, "CEU")

    # Assert
    assert markers.frame["id"].to_list() == ["rs8"]


def test_regions_over_rows_with_no_frequency_report_no_usable_snps(
    tmp_path: Path,
) -> None:
    # Arrange: the one row has equal alleles, so no row is usable before the regions
    path = write_v2_annotation(
        tmp_path / "chip.tsv.gz", [v2_row("rs1", 100, ("A", "A"))]
    )

    # Act
    with pytest.raises(InputError) as refused:
        array_annotation(path, "CEU", regions={"1": [(1, 1000)]})

    # Assert
    assert "contains no usable SNPs" in str(refused.value)


def test_the_position_reference_gives_a_kept_marker_its_own_position(
    tmp_path: Path,
) -> None:
    # Arrange: the last rs7 is outside the region, so the first one is kept
    path = write_v2_annotation(
        tmp_path / "chip.tsv.gz",
        [v2_row("rs7", 700, ("A", "C")), v2_row("rs7", 5000, ("A", "C"))],
    )

    # Act
    markers, _, positions = read_array_annotation(
        path, "CEU", regions={"1": [(1, 1000)]}
    )

    # Assert
    assert markers.frame["pos"].to_list() == [700]
    assert positions["rs7"] == ("1", 700)


@pytest.mark.parametrize("form", ["v2", "legacy"])
def test_regions_that_hold_only_unused_chromosomes_stop_the_reader(
    tmp_path: Path, form: str
) -> None:
    # Arrange: rs7 is on Y and the region is on Y
    if form == "v2":
        path = write_v2_annotation(
            tmp_path / "chip.tsv.gz", [v2_row("rs7", 700, ("A", "C"), chrom="Y")]
        )
    else:
        na = "\t".join(["NA"] * 10)
        path = tmp_path / "legacy.txt"
        path.write_text(
            "Probe_set_ID rs_name Chrom Strand HapMapII_genetic_map_position "
            "physical_position_build37 SNP_type allele_frequencies_CEU ASW CHB CHD "
            "GIH JPT LWK MEX MKK TSI YRI\n"
            f"rs7\trs7\tY\t*\t0.1\t700\tA/G\t0.4\t{na}\n"
        )

    # Act
    with pytest.raises(InputError) as refused:
        array_annotation(path, "CEU", regions={"Y": [(1, 1000)]})

    # Assert
    assert "no annotation markers left after filtering" in str(refused.value)


def test_a_run_with_regions_keeps_the_last_row_inside_them_and_the_full_reference(
    inputs: dict[str, Path],
) -> None:
    # Arrange: rs7 is repeated far outside the region, which holds rs1 to rs20
    positioned(inputs, shift=0)
    na = "\t".join(["NA"] * 10)
    with inputs["annot"].open("a") as annot:
        annot.write(f"rs7\trs7\t1\t*\t6.00\t500000\tA/C\t0.38\t{na}\n")

    # Act
    result = CliRunner().invoke(
        app, run_args(inputs, *OPTIONS, "--regions", "1:1-20000")
    )

    # Assert
    assert result.exit_code == 0, result.output
    kept = [
        line.split("\t")
        for line in (inputs["out"] / "orderedSNPs.txt").read_text().splitlines()
    ]
    assert [row[8] for row in kept if row[1:2] == ["rs7"]] == ["7000"]
    assert run_json(inputs)["finalreport"]["positions_compared"] == SNPS


def test_without_regions_the_position_reference_is_that_of_the_kept_markers(
    tmp_path: Path,
) -> None:
    # Arrange: the last rs7 fails --min-maf, so the first one is kept
    path = write_v2_annotation(
        tmp_path / "chip.tsv.gz",
        [
            v2_row("rs7", 700, ("A", "C")),
            v2_row("rs7", 710, ("A", "C"), ceu=0.01),
            v2_row("rs8", 800, ("A", "C")),
        ],
    )

    # Act
    markers, _, positions = read_array_annotation(path, "CEU", min_maf=0.1)

    # Assert
    kept = dict(
        zip(markers.frame["id"], zip(markers.frame["chrom"], markers.frame["pos"]))
    )
    assert positions == kept


def add_topbot_column(path: Path, value: str, only: str | None = None) -> Path:
    """A plain-text copy of the version-2 file `path` with a `topbot` column.

    With `only`, just the marker of that name gets `value`; the others get `T`.
    """
    lines = gzip.decompress(path.read_bytes()).decode().splitlines()
    out = []
    for line in lines:
        if line.startswith("##"):
            out.append(line)
        elif line.startswith("#"):
            out.append(f"{line}\ttopbot")
        else:
            mine = only is None or line.split("\t")[2] == only
            out.append(f"{line}\t{value if mine else 'T'}")
    plain = path.with_name("topbot.annot.tsv")
    plain.write_text("\n".join(out) + "\n")
    return plain


def test_a_version_2_topbot_b_row_that_the_run_uses_is_a_stop(
    inputs: dict[str, Path],
) -> None:
    # Arrange
    v2 = write_v2_annotation(inputs["annot"].with_suffix(".gz"), v2_chip_rows([]))
    inputs["annot"] = add_topbot_column(v2, "B")

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert isinstance(result.exception, InputError)
    message = flat(str(result.exception))
    assert "topbot.annot.tsv" in message
    assert "topbot" in message
    assert "rs1" in message


def test_a_version_2_topbot_b_row_outside_the_regions_is_not_a_stop(
    inputs: dict[str, Path],
) -> None:
    # Arrange: rs120 is at 120 kb, outside the region
    v2 = write_v2_annotation(inputs["annot"].with_suffix(".gz"), v2_chip_rows([]))
    path = add_topbot_column(v2, "B", only="rs120")

    # Act
    markers, _ = array_annotation(path, "CEU", regions={"1": [(1, 50000)]})

    # Assert
    assert "rs120" not in markers.frame["id"].to_list()
    assert markers.frame.height == 50


def test_a_version_2_topbot_t_is_not_a_stop(inputs: dict[str, Path]) -> None:
    # Arrange
    v2 = write_v2_annotation(inputs["annot"].with_suffix(".gz"), v2_chip_rows([]))
    inputs["annot"] = add_topbot_column(v2, "T")

    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS))

    # Assert
    assert result.exit_code == 0, result.output


def test_a_universal_hapmap2u_annotation_is_refused_for_any_population(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    # Arrange
    hapmap2 = tmp_path / "annotHapMap2U.txt"
    hapmap2.write_text("# Minimum LINKDATAGEN revision 1\nrs1\t1\n")
    inputs["annot"] = hapmap2
    args = run_args(inputs, *OPTIONS)
    args[args.index("--pop") + 1] = "TSI"

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert isinstance(result.exception, InputError)
    assert "is not an array annotation for --finalreport" in str(result.exception)


def selected_snps(inputs: dict[str, Path], *extra: str) -> list[str]:
    """Lines of `selectedSNPs.txt` after a FinalReport run with the extra options."""
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS, *extra))
    assert result.exit_code == 0, result.output
    return (inputs["out"] / "selectedSNPs.txt").read_text().splitlines()


def test_random_snp_with_a_seed_repeats_its_selection_on_final_reports(
    inputs: dict[str, Path],
) -> None:
    # Act
    first = selected_snps(inputs, "--random-snp", "--seed", "7")
    second = selected_snps(inputs, "--random-snp", "--seed", "7")
    other = selected_snps(inputs, "--random-snp", "--seed", "8")
    best = selected_snps(inputs)

    # Assert
    assert first == second
    assert first != other
    assert first != best


def test_random_snp_is_recorded_for_final_reports(inputs: dict[str, Path]) -> None:
    # Act
    selected_snps(inputs, "--random-snp")
    summary = run_json(inputs)

    # Assert
    assert (summary["random_snp"], summary["seed"]) == (True, 12345)


def test_seed_without_random_snp_is_a_usage_error_with_final_reports(
    inputs: dict[str, Path],
) -> None:
    # Act
    result = CliRunner().invoke(app, run_args(inputs, *OPTIONS, "--seed", "7"))

    # Assert
    assert result.exit_code == 2, result.output
    assert "--random-snp" in flat(result.output)
