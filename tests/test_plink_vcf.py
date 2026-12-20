"""A VCF written by plink2 runs through `linkdatagen run --vcf`."""

import json
import shutil
import subprocess
from pathlib import Path

import pytest
import test_run
import yaml
from test_run import app, make_inputs, run_args, vcf_lines, write_lines
from typer.testing import CliRunner

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.genotypes.vcf import (
    RefMismatchWarning,
    VcfReport,
    check_ref_mismatch,
)

FID_IID = {"P1": "F_P1", "P2": "F_P2", "C1": "F_C1", "C2": "F_C2"}


def strip_contig_lengths(path: Path, only: str = "") -> None:
    """Remove the length from every ##contig line, or only from contig `only`.

    plink2 2.00a5 writes no lengths without `--fa`. With `--ref-from-fa --fa` it
    gives a length only to the contigs it read from the FASTA (such as chr22), and
    none to others (such as chrX and chrXY), so a real header can mix both forms.
    A contig is matched by its exact name, and a line with no length is unchanged.
    """

    def strip(line: str) -> str:
        if not line.startswith("##contig=<ID="):
            return line
        name = line.removeprefix("##contig=<ID=").split(",")[0].rstrip(">")
        if only and name != only:
            return line
        return f"##contig=<ID={name}>"

    write_lines(path, [strip(line) for line in vcf_lines(path)])


def keep_gt_only(path: Path) -> None:
    """Drop the DP and GQ fields and the QUAL, FILTER and INFO values, as plink2 does."""
    lines = []
    for line in vcf_lines(path):
        if line.startswith(("##FORMAT=<ID=DP", "##FORMAT=<ID=GQ")):
            continue
        if not line.startswith("#"):
            fields = line.split("\t")
            fields[8] = "GT"
            fields[9:] = [gt.split(":")[0] for gt in fields[9:]]
            fields[5:8] = [".", ".", "."]
            line = "\t".join(fields)
        lines.append(line)
    write_lines(path, lines)


def rename_samples(path: Path, names: dict[str, str]) -> None:
    """Rename the samples in the #CHROM line."""
    lines = vcf_lines(path)
    for i, line in enumerate(lines):
        if line.startswith("#CHROM"):
            for iid, name in names.items():
                line = line.replace(iid, name)
            lines[i] = line
    write_lines(path, lines)


def swap_ref_and_alt(path: Path) -> None:
    """Write the other allele as REF at every site with an ALT allele, as PLINK does."""
    lines = []
    for line in vcf_lines(path):
        fields = line.split("\t")
        if not line.startswith("#") and fields[4] != ".":
            fields[3], fields[4] = fields[4], fields[3]
            line = "\t".join(fields)
        lines.append(line)
    write_lines(path, lines)


def add_plink_extras(path: Path) -> None:
    """Add what a plink2 export of array data carries besides the usable SNPs.

    These are an unplaced marker on contig 0 at position 0, a pseudoautosomal
    record on chrXY, and a variant with one known allele, whose ALT is `.` (here
    the first site, with every sample homozygous for REF).
    """
    lines = vcf_lines(path)
    first = next(i for i, x in enumerate(lines) if not x.startswith("#"))
    n = len(lines[first].split("\t")) - 9
    calls = "\t".join(["0/0"] * n)
    fields = lines[first].split("\t")
    fields[4] = "."
    lines[first] = "\t".join([*fields[:9], calls])
    unplaced = f"0\t0\t.\tA\tG\t.\t.\t.\tGT\t{calls}"
    pseudoautosomal = f"chrXY\t50000\t.\tA\tG\t.\t.\t.\tGT\t{calls}"
    write_lines(path, [*lines[:first], unplaced, *lines[first:], pseudoautosomal])


def plink_inputs(tmp_path: Path) -> dict[str, Path]:
    """Inputs with a GT-only VCF whose samples are named FID_IID."""
    inputs = make_inputs(tmp_path)
    keep_gt_only(inputs["vcf"])
    strip_contig_lengths(inputs["vcf"])
    rename_samples(inputs["vcf"], FID_IID)
    add_plink_extras(inputs["vcf"])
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
    # Contig 0 and chrXY are ignored; the ALT-less record is a reference block site
    assert run["vcf"]["block_sites"] == 1


def test_swapped_ref_and_alt_stop_the_run_with_a_pointer_to_the_plink_page(
    tmp_path: Path,
) -> None:
    # Arrange: PLINK wrote the other allele as REF at every site
    inputs = plink_inputs(tmp_path)
    swap_ref_and_alt(inputs["vcf"])

    # Act
    result = CliRunner().invoke(app, plink_args(inputs))

    # Assert
    assert isinstance(result.exception, InputError)
    assert "differing from the annotation" in str(result.exception)
    assert "PLINK data" in str(result.exception)
    assert not (inputs["out"] / "run.json").exists()


def test_warning_form_of_the_ref_message_keeps_the_note_next_to_the_limit() -> None:
    # Arrange: 40 of 100 records differ, below MIN_REF_COMPARED, so the check warns
    report = VcfReport(sites_called=60, ref_mismatch=40)

    # Act
    with pytest.warns(RefMismatchWarning, match=r"40 of 100") as caught:
        check_ref_mismatch(report, 0.01)

    # Assert
    message = str(caught[0].message)
    assert "more than 1.0% (not enforced below 1000 records). If the VCF" in message
    assert message.index("not enforced") < message.index("PLINK data")
    assert "never calls a record with a wrong REF, so those sites are lost" in message
    assert "the calls that remain can still be wrong" in message
    assert "no ALT" not in message


def test_header_with_some_contig_lengths_missing_passes_the_build_check(
    tmp_path: Path,
) -> None:
    # Arrange: chrX has no length, as in a plink2 export made with --fa
    inputs = make_inputs(tmp_path)
    keep_gt_only(inputs["vcf"])
    strip_contig_lengths(inputs["vcf"], only="chrX")

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    run = json.loads((inputs["out"] / "run.json").read_text())
    assert run["vcf"]["unknown_build_files"] == []
    assert run["markers"]["called"] == test_run.AUTOSOMAL + test_run.X_SITES


def test_sample_names_equal_to_iids_need_no_sample_names_file(tmp_path: Path) -> None:
    # Arrange: plink2 --export vcf id-paste=iid names samples by IID
    inputs = make_inputs(tmp_path)
    keep_gt_only(inputs["vcf"])

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    run = json.loads((inputs["out"] / "run.json").read_text())
    assert run["markers"]["called"] == test_run.AUTOSOMAL + test_run.X_SITES


def test_mkdocs_enables_fences_inside_list_items() -> None:
    # Arrange: the PLINK page indents its code fences inside numbered steps
    config = yaml.safe_load((Path(__file__).parents[1] / "mkdocs.yml").read_text())

    # Act
    enabled = config["markdown_extensions"]

    # Assert
    assert "pymdownx.superfences" in enabled


def declare_contigs(path: Path, names: list[str]) -> None:
    """Add a ##contig line with no length for each name, as plink2 does."""
    lines = vcf_lines(path)
    first = next(i for i, x in enumerate(lines) if x.startswith("##contig="))
    extra = [f"##contig=<ID={name}>" for name in names]
    write_lines(path, [*lines[:first], *extra, *lines[first:]])


def sort_records(path: Path) -> None:
    """Sort the records by contig and position, as tabix needs."""
    lines = vcf_lines(path)
    header = [x for x in lines if x.startswith("#")]
    records = [x.split("\t") for x in lines if not x.startswith("#")]
    records.sort(key=lambda fields: (fields[0], int(fields[1])))
    write_lines(path, [*header, *("\t".join(fields) for fields in records)])


def bgzip_and_index(path: Path) -> Path:
    """Compress a VCF with bgzip and write its tabix index; returns the new path."""
    sort_records(path)
    subprocess.run(["bgzip", "-f", str(path)], check=True)
    packed = path.with_name(path.name + ".gz")
    subprocess.run(["tabix", "-f", "-p", "vcf", str(packed)], check=True)
    return packed


@pytest.mark.skipif(
    shutil.which("bgzip") is None or shutil.which("tabix") is None,
    reason="bgzip and tabix are needed to index a VCF",
)
def test_indexed_plink2_export_with_contigs_0_and_chrxy_runs(tmp_path: Path) -> None:
    # Arrange: a bgzipped, indexed export that declares the contigs 0 and chrXY
    inputs = plink_inputs(tmp_path)
    declare_contigs(inputs["vcf"], ["0", "chrXY"])
    inputs["vcf"] = bgzip_and_index(inputs["vcf"])

    # Act
    result = CliRunner().invoke(app, plink_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    run = json.loads((inputs["out"] / "run.json").read_text())
    assert run["markers"]["called"] == test_run.AUTOSOMAL + test_run.X_SITES
    assert run["vcf"]["ref_mismatch"] == 0
