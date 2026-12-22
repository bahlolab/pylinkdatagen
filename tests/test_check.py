"""Tests of `linkdatagen check ped|annot|geno`, on small synthetic files."""

from pathlib import Path

from typer.testing import CliRunner

from pylinkdatagen.cli import app

runner = CliRunner()
DATA = Path(__file__).parent / "data"

PED = "f1 1 0 0 1 0\nf1 2 0 0 2 0\nf1 3 1 2 1 2\nf2 1 0 0 2 1\n"
ANNOT_V2 = (
    "##linkdatagen_annotation=2\n"
    "##build=GRCh38\n"
    "##populations=CEU\n"
    "#chrom\tpos\tid\trsid\tref\talt\tallele_a\tallele_b\tcm\tCEU\n"
    "1\t100\trs1\trs1\tA\tG\tA\tG\t0.1\t0.2\n"
    "1\t200\trs2\trs2\tC\tT\tC\tT\t0.2\t0.3\n"
    "2\t300\trs3\trs3\tA\tC\tA\tC\t0.3\t0.4\n"
)
VCF = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=1>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n"
    "1\t100\t.\tA\tG\t.\t.\t.\tGT\t0/1\t0/0\n"
)


def test_check_ped_prints_counts(tmp_path: Path) -> None:
    # Arrange
    ped = tmp_path / "a.ped"
    ped.write_text(PED)

    # Act
    result = runner.invoke(app, ["check", "ped", str(ped)])

    # Assert
    assert result.exit_code == 0, result.output
    assert "Individuals: 4 in 2 families, 3 founders" in result.output
    assert "Sex: 2 male, 2 female, 0 unknown" in result.output
    assert "Affection: 1 affected, 1 unaffected, 2 unknown" in result.output


def test_check_ped_stops_on_unknown_parent(tmp_path: Path) -> None:
    # Arrange
    ped = tmp_path / "bad.ped"
    ped.write_text("f1 1 0 0 1 0\nf1 3 1 9 1 0\n")

    # Act
    result = runner.invoke(app, ["check", "ped", str(ped)])

    # Assert
    assert result.exit_code == 2
    assert "PED" in result.output


def test_check_annot_version_2(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(ANNOT_V2)

    # Act
    result = runner.invoke(app, ["check", "annot", str(annot)])

    # Assert
    assert result.exit_code == 0, result.output
    assert "Markers: 3" in result.output
    assert "Chromosomes: 1, 2" in result.output
    assert "Build: GRCh38" in result.output
    assert "Populations: CEU" in result.output
    assert "sequencing data" in result.output


def test_check_annot_legacy_format() -> None:
    # Act
    result = runner.invoke(app, ["check", "annot", str(DATA / "annot_universal.txt")])

    # Assert
    assert result.exit_code == 0, result.output
    assert "Format: universal" in result.output


def test_check_annot_rejects_unknown_file(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "x.txt"
    annot.write_text("not an annotation\n")

    # Act
    result = runner.invoke(app, ["check", "annot", str(annot)])

    # Assert
    assert result.exit_code == 2
    assert "not recognised" in result.output


def test_check_geno_vcf_lists_samples(tmp_path: Path) -> None:
    # Arrange
    vcf = tmp_path / "a.vcf"
    vcf.write_text(VCF)

    # Act
    result = runner.invoke(app, ["check", "geno", "--vcf", str(vcf)])

    # Assert
    assert result.exit_code == 0, result.output
    assert "2 samples" in result.output
    assert "First record: 1:100 REF A" in result.output
    assert "Index: none" in result.output


def test_check_geno_vcf_rejects_text(tmp_path: Path) -> None:
    # Arrange
    vcf = tmp_path / "a.vcf"
    vcf.write_text("hello\n")

    # Act
    result = runner.invoke(app, ["check", "geno", "--vcf", str(vcf)])

    # Assert
    assert result.exit_code == 2
    assert "not a readable VCF" in result.output


def test_check_geno_finalreport_lists_samples() -> None:
    # Act
    result = runner.invoke(
        app, ["check", "geno", "--finalreport", str(DATA / "S1.FinalReport.txt")]
    )

    # Assert
    assert result.exit_code == 0, result.output
    assert "samples" in result.output


def test_check_geno_needs_one_input() -> None:
    # Act
    result = runner.invoke(app, ["check", "geno"])

    # Assert
    assert result.exit_code == 2
    assert "--vcf" in result.output
