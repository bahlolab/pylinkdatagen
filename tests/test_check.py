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
    assert "for --vcf" in result.output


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


def run_check(*args: str) -> tuple[int, str]:
    result = runner.invoke(app, ["check", *args])
    return result.exit_code, result.output


def test_check_annot_legacy_with_missing_chromosome() -> None:
    # Act
    code, output = run_check("annot", str(DATA / "annot_affy.txt"))

    # Assert
    assert code == 0, output
    assert "Markers without a chromosome: 1" in output
    assert "run cannot read this legacy layout" in output
    assert "annotation is valid" not in output


def test_check_annot_legacy_illumina_points_to_convert_legacy() -> None:
    # Act
    code, output = run_check("annot", str(DATA / "annot_illumina_legacy.txt"))

    # Assert
    assert code == 0, output
    assert "annot convert-legacy" in output


def test_check_annot_truncated_gzip_is_reported(tmp_path: Path) -> None:
    # Arrange
    import gzip

    packed = gzip.compress((ANNOT_V2 * 200).encode())
    path = tmp_path / "a.tsv.gz"
    path.write_bytes(packed[: len(packed) // 2])

    # Act
    code, output = run_check("annot", str(path))

    # Assert
    assert code == 2
    assert "Aborted" not in output


def test_check_annot_binary_file_is_reported(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "a.txt"
    path.write_bytes(b"\xff\xfe\x00bad\n")

    # Act
    code, output = run_check("annot", str(path))

    # Assert
    assert code == 2
    assert "Traceback" not in output


def test_check_annot_mixed_ref_is_a_note_without_pop(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(ANNOT_V2.replace("rs2\trs2\tC\tT", "rs2\trs2\t\t"))

    # Act
    code, output = run_check("annot", str(annot))

    # Assert
    assert code == 0, output
    assert "have no REF allele" in output


def test_check_annot_array_annotation(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(
        ANNOT_V2.replace("\tA\tG\tA\tG", "\t\t\tA\tG")
        .replace("\tC\tT\tC\tT", "\t\t\tC\tT")
        .replace("\tA\tC\tA\tC", "\t\t\tA\tC")
    )

    # Act
    code, output = run_check("annot", str(annot))

    # Assert
    assert code == 0, output
    assert "for --finalreport" in output


def test_check_annot_duplicate_id_stops(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(ANNOT_V2.replace("rs3\trs3", "rs1\trs3"))

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 2
    assert "annotation IDs must be unique" in output


def test_check_annot_empty_legacy_stops(tmp_path: Path) -> None:
    # Arrange
    lines = (DATA / "annot_universal.txt").read_text().splitlines()
    header = [line for line in lines if line.startswith(("#", "Chrom"))]
    annot = tmp_path / "e.txt"
    annot.write_text("\n".join(header) + "\n")

    # Act
    code, _output = run_check("annot", str(annot))

    # Assert
    assert code == 2


def test_check_ped_bad_affection_stops(tmp_path: Path) -> None:
    # Arrange
    ped = tmp_path / "a.ped"
    ped.write_text("f1 1 0 0 1 -9\n")

    # Act
    code, output = run_check("ped", str(ped))

    # Assert
    assert code == 2
    assert "affection code -9" in output


def test_check_ped_notes_unsafe_stem(tmp_path: Path) -> None:
    # Arrange
    ped = tmp_path / "a b.ped"
    ped.write_text(PED)

    # Act
    code, output = run_check("ped", str(ped))

    # Assert
    assert code == 0, output
    assert "Note:" in output


def test_check_finalreport_without_rows_stops(tmp_path: Path) -> None:
    # Arrange
    report = tmp_path / "x_FinalReport.txt"
    report.write_text(
        "[Header]\nNum SNPs\t0\n[Data]\nSNP Name\tSample ID\tAllele1 - Top\tAllele2 - Top\n"
    )

    # Act
    code, output = run_check("geno", "--finalreport", str(report))

    # Assert
    assert code == 2
    assert "no data rows after the [Data] header" in output


def test_check_finalreport_two_samples_without_sample_column_stops(
    tmp_path: Path,
) -> None:
    # Arrange
    report = tmp_path / "x_FinalReport.txt"
    report.write_text(
        "[Header]\nNum SNPs\t2\n[Data]\nSNP Name\tAllele1 - Top\tAllele2 - Top\n"
        "rs1\tA\tA\nrs1\tA\tG\n"
    )

    # Act
    code, _output = run_check("geno", "--finalreport", str(report))

    # Assert
    assert code == 2


def test_check_vcf_unparseable_first_record_stops(tmp_path: Path) -> None:
    # Arrange
    vcf = tmp_path / "a.vcf"
    vcf.write_text(VCF.split("1\t100")[0] + "1\tnotapos\t.\tA\n")

    # Act
    code, output = run_check("geno", "--vcf", str(vcf))

    # Assert
    assert code == 2
    assert "Traceback" not in output


def test_check_vcf_junk_index_is_reported(tmp_path: Path) -> None:
    # Arrange
    vcf = tmp_path / "a.vcf"
    vcf.write_text(VCF)
    Path(f"{vcf}.tbi").write_text("junk")

    # Act
    code, output = run_check("geno", "--vcf", str(vcf))

    # Assert
    assert code == 2
    assert "Traceback" not in output


def v2_text(rows: str, populations: str = "CEU", columns: str | None = None) -> str:
    head = columns or "#chrom\tpos\tid\trsid\tref\talt\tallele_a\tallele_b\tcm\tCEU\n"
    return f"##linkdatagen_annotation=2\n##populations={populations}\n{head}{rows}"


def test_check_annot_legacy_illumina_works_with_finalreport() -> None:
    # Act
    code, output = run_check("annot", str(DATA / "annot_illumina_legacy.txt"))

    # Assert
    assert code == 0, output
    assert "run --finalreport" in output
    assert "run cannot read" not in output


def test_check_annot_row_with_extra_field_is_an_error(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(v2_text("1\t100\trs1\trs1\tA\tG\tA\tG\t0.1\t0.2\textra\n"))

    # Act
    code, output = run_check("annot", str(annot))

    # Assert
    assert code == 2
    assert "Traceback" not in output


def test_check_annot_comment_only_file_is_an_error(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.txt"
    annot.write_text("# Minimum LINKDATAGEN revision: 788\n# nothing else\n")

    # Act
    code, output = run_check("annot", str(annot))

    # Assert
    assert code == 2
    assert "Traceback" not in output


def test_check_annot_notes_markers_without_alt(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(ANNOT_V2.replace("A\tG\tA\tG\t0.1", "A\t\tA\tG\t0.1"))

    # Act
    code, output = run_check("annot", str(annot))

    # Assert
    assert code == 0, output
    assert "REF on every marker, for --vcf" in output
    assert "Note: 1 markers have no ALT allele" in output


def test_check_annot_array_without_populations_stops(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(
        v2_text(
            "1\t100\trs1\trs1\t\t\tA\tG\t0.1\n",
            populations="",
            columns="#chrom\tpos\tid\trsid\tref\talt\tallele_a\tallele_b\tcm\n",
        )
    )

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 2
    assert "no population frequencies" in output


def test_check_annot_array_bottom_strand_stops(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(
        v2_text(
            "1\t100\trs1\trs1\t\t\tA\tG\t0.1\t0.2\tB\n",
            columns="#chrom\tpos\tid\trsid\tref\talt\tallele_a\tallele_b\tcm\tCEU\ttopbot\n",
        )
    )

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 2
    assert "topbot" in output


def test_check_annot_vcf_annotation_without_usable_chromosome_stops(
    tmp_path: Path,
) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(v2_text("Y\t100\trs1\trs1\tA\tG\tA\tG\t0.1\t0.2\n"))

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 2
    assert "no annotation markers left" in output


def test_check_annot_vcf_annotation_with_decreasing_map_stops(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(
        ANNOT_V2.replace("A\tC\tA\tC\t0.3", "A\tC\tA\tC\t0.3").replace(
            "1\t200\trs2\trs2\tC\tT\tC\tT\t0.2", "1\t200\trs2\trs2\tC\tT\tC\tT\t0.05"
        )
    )

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 2
    assert "smaller genetic position" in output


def test_first_sample_keeps_only_the_first_name() -> None:
    # Arrange
    from pylinkdatagen.check.pipeline import FirstSample

    wanted = FirstSample()

    # Act
    results = ["a" in wanted, "b" in wanted, "a" in wanted]

    # Assert
    assert results == [True, False, True]
    assert list(wanted) == ["a"]


def test_check_finalreport_keeps_calls_of_one_sample(tmp_path: Path) -> None:
    # Arrange
    report = tmp_path / "x_FinalReport.txt"
    report.write_text(
        "[Header]\nNum SNPs\t2\n[Data]\n"
        "SNP Name\tSample ID\tAllele1 - Top\tAllele2 - Top\n"
        "rs1\ts1\tA\tA\nrs1\ts2\tA\tG\n"
    )

    # Act
    code, output = run_check("geno", "--finalreport", str(report))

    # Assert
    assert code == 0, output
    assert "2 samples" in output


ARRAY_COLUMNS = "#chrom\tpos\tid\trsid\tref\talt\tallele_a\tallele_b\tcm\tCEU\n"


def array_annot(tmp_path: Path, rows: str) -> Path:
    path = tmp_path / "arr.tsv"
    path.write_text(v2_text(rows, columns=ARRAY_COLUMNS))
    return path


def test_check_array_annot_decreasing_map_stops(tmp_path: Path) -> None:
    # Arrange
    annot = array_annot(
        tmp_path,
        "1\t100\trs1\trs1\t\t\tA\tG\t0.5\t0.2\n1\t200\trs2\trs2\t\t\tA\tG\t0.1\t0.2\n",
    )

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 2
    assert "smaller genetic position" in output


def test_check_array_annot_missing_map_stops(tmp_path: Path) -> None:
    # Arrange
    annot = array_annot(tmp_path, "1\t100\trs1\trs1\t\t\tA\tG\tNA\t0.2\n")

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 2
    assert "no genetic position" in output


def test_check_array_annot_only_chromosome_y_stops(tmp_path: Path) -> None:
    # Arrange
    annot = array_annot(tmp_path, "Y\t100\trs1\trs1\t\t\tA\tG\t0.1\t0.2\n")

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 2
    assert "no annotation markers left" in output


def test_check_array_annot_frequency_out_of_range_stops(tmp_path: Path) -> None:
    # Arrange
    annot = array_annot(tmp_path, "1\t100\trs1\trs1\t\t\tA\tG\t0.1\t1.5\n")

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 2
    assert "out of 0 to 1 range" in output


def test_check_vcf_annot_without_populations_stops(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(
        v2_text(
            "1\t100\trs1\trs1\tA\tG\tA\tG\t0.1\n",
            populations="",
            columns="#chrom\tpos\tid\trsid\tref\talt\tallele_a\tallele_b\tcm\n",
        )
    )

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 2
    assert "not in the annotation" in output


def test_check_annot_without_pop_describes_and_asks_for_pop(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(ANNOT_V2)

    # Act
    code, output = run_check("annot", str(annot))

    # Assert
    assert code == 0, output
    assert "annotation is readable" in output
    assert "Give --pop POP" in output
    assert "valid" not in output


def test_check_annot_with_pop_reports_usable_markers(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(ANNOT_V2)

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 0, output
    assert "annotation is valid for run with --pop CEU" in output
    assert "Markers a run can use: 3" in output


def test_check_annot_unknown_pop_stops(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(ANNOT_V2)

    # Act
    code, output = run_check("annot", str(annot), "--pop", "YRI")

    # Assert
    assert code == 2
    assert "population YRI is not in the annotation" in output


def test_check_annot_vcf_chromosome_y_row_without_ref_passes(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(ANNOT_V2 + "Y\t100\trs9\trs9\tA\tG\tA\tG\t0.1\t0.2\n")

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 0, output
    assert "Markers a run can use: 3" in output


def test_check_array_annot_without_rs_ids_stops_like_run(tmp_path: Path) -> None:
    # Arrange
    annot = array_annot(tmp_path, "1\t100\tprobe1\t\t\t\tA\tG\t0.1\t0.2\n")

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 2
    assert "no usable SNPs" in output


def test_check_array_annot_ambiguous_row_with_bottom_strand_is_dropped(
    tmp_path: Path,
) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(
        v2_text(
            "1\t100\trs1\trs1\t\t\tA\tG\t0.1\t0.2\t\n1\t200\trs2\trs2\t\t\tA\tT\t0.2\t0.2\tB\n",
            columns=ARRAY_COLUMNS.rstrip("\n") + "\ttopbot\n",
        )
    )

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 0, output
    assert "Markers a run can use: 1" in output


def test_check_array_annot_first_allele_not_a_is_a_note(tmp_path: Path) -> None:
    # Arrange
    annot = array_annot(tmp_path, "1\t100\trs1\trs1\t\t\tG\tA\t0.1\t0.2\n")

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 0, output
    assert "Note: 1 markers have a first allele that is not A" in output


def test_check_annot_mixed_ref_stops_with_pop(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(ANNOT_V2.replace("rs2\trs2\tC\tT", "rs2\trs2\t\t"))

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 2
    assert "have no REF allele" in output


def test_check_annot_pop_value_with_space_stops_like_run(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(ANNOT_V2.replace("\t0.2\n1\t200", "\t 0.2\n1\t200"))

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 2
    assert "Traceback" not in output


def test_check_annot_filtered_row_with_repeated_id_does_not_stop(
    tmp_path: Path,
) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(ANNOT_V2 + "MT\t100\trs1\trs1\t\tG\tA\tG\t0.1\t0.2\n")

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 0, output
    assert "Markers a run can use: 3" in output


def test_check_annot_pop_count_leaves_out_par_markers(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(
        ANNOT_V2
        + "X\t100000\trsx1\trsx1\tA\tG\tA\tG\t0.5\t0.2\n"
        + "X\t50000000\trsx2\trsx2\tA\tG\tA\tG\t1.5\t0.2\n"
    )

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 0, output
    assert "Markers a run can use: 4" in output


def test_check_annot_unknown_build_with_x_markers_stops(tmp_path: Path) -> None:
    # Arrange
    annot = tmp_path / "a.tsv"
    annot.write_text(
        ANNOT_V2.replace("GRCh38", "nonsense")
        + "X\t100000\trsx1\trsx1\tA\tG\tA\tG\t0.5\t0.2\n"
    )

    # Act
    code, output = run_check("annot", str(annot), "--pop", "CEU")

    # Assert
    assert code == 2
    assert "pseudoautosomal" in output
