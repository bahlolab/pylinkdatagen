"""A VCF written by plink2 runs through `linkdatagen run --vcf`."""

import json
from pathlib import Path

import test_run
from test_run import app, make_inputs, run_args, vcf_lines, write_lines
from typer.testing import CliRunner

from pylinkdatagen.errors import InputError

FID_IID = {"P1": "F_P1", "P2": "F_P2", "C1": "F_C1", "C2": "F_C2"}


def as_plink2_export(
    path: Path, swap_alleles: bool = False, id_paste_iid: bool = False
) -> None:
    """Rewrite a test VCF as plink2 writes one: GT only and FID_IID sample names."""
    lines = []
    for line in vcf_lines(path):
        if line.startswith(("##FORMAT=<ID=DP", "##FORMAT=<ID=GQ")):
            continue
        if line.startswith("#CHROM"):
            for iid, name in ({} if id_paste_iid else FID_IID).items():
                line = line.replace(iid, name)
        elif not line.startswith("#"):
            fields = line.split("\t")
            fields[8] = "GT"
            fields[9:] = [gt.split(":")[0] for gt in fields[9:]]
            fields[5:8] = [".", ".", "."]
            if swap_alleles:
                fields[3], fields[4] = fields[4], fields[3]
            line = "\t".join(fields)
        lines.append(line)
    write_lines(path, lines)


def plink_inputs(tmp_path: Path, swap_alleles: bool = False) -> dict[str, Path]:
    inputs = make_inputs(tmp_path)
    as_plink2_export(inputs["vcf"], swap_alleles)
    names = tmp_path / "names.txt"
    names.write_text("".join(f"F {iid} {name}\n" for iid, name in FID_IID.items()))
    inputs["names"] = names
    return inputs


def plink_args(inputs: dict[str, Path]) -> list[str]:
    return run_args(inputs, "--sample-names", str(inputs["names"]))


def test_plink2_export_keeps_the_calls(tmp_path: Path) -> None:
    # Arrange
    inputs = plink_inputs(tmp_path)
    records = [x for x in vcf_lines(inputs["vcf"]) if x.startswith("chrX")]
    header = vcf_lines(inputs["vcf"])
    assert any("ID=GT" in x for x in header)
    assert not any("ID=DP" in x or "ID=GQ" in x for x in header)
    assert records[0].split("\t")[9] in {"0", "1"}  # haploid male call

    # Act
    result = CliRunner().invoke(app, plink_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    run = json.loads((inputs["out"] / "run.json").read_text())
    assert run["markers"]["called"] == test_run.AUTOSOMAL + test_run.X_SITES
    assert run["markers"]["selected"] > 0
    assert run["vcf"]["ref_mismatch"] == 0


def test_swapped_ref_and_alt_stop_the_run(tmp_path: Path) -> None:
    # Arrange: PLINK wrote the other allele as REF at every site
    inputs = plink_inputs(tmp_path, swap_alleles=True)

    # Act
    result = CliRunner().invoke(app, plink_args(inputs))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "differing from the annotation" in str(result.exception)
    assert not (inputs["out"] / "run.json").exists()


def test_the_ref_stop_message_points_to_the_plink_page(tmp_path: Path) -> None:
    # Arrange
    inputs = plink_inputs(tmp_path, swap_alleles=True)

    # Act
    result = CliRunner().invoke(app, plink_args(inputs))

    # Assert
    assert "PLINK data" in str(result.exception)

    assert not (inputs["out"] / "run.json").exists()


def test_iid_sample_names_need_no_sample_names_file(tmp_path: Path) -> None:
    # Arrange: plink2 --export vcf id-paste=iid names samples by IID
    inputs = make_inputs(tmp_path)
    as_plink2_export(inputs["vcf"], id_paste_iid=True)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    run = json.loads((inputs["out"] / "run.json").read_text())
    assert run["markers"]["called"] == test_run.AUTOSOMAL + test_run.X_SITES
