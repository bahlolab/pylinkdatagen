"""Tests for converting legacy LINKDATAGEN Illumina annotations to version 2."""

import hashlib
import os
from pathlib import Path

import polars as pl
import pytest
from oracle_support import ILLUMINA_610
from typer.testing import CliRunner

from pylinkdatagen.annot.legacy import convert_legacy
from pylinkdatagen.annot.output import write_legacy_conversion
from pylinkdatagen.cli import app
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.annotation import read_annotation
from pylinkdatagen.io.annotation_v2 import AnnotationHeader, read_annotation_v2
from pylinkdatagen.io.compressed import file_sha256
from pylinkdatagen.map_order import require_map_order
from pylinkdatagen.model import HAPMAP_POPULATIONS, Markers

ILLUMINA_DIR = ILLUMINA_610.parent
CHIPS = ("annot1m", "annot610", "annotCyto12", "annotOmniEx")

HEADER = (
    "Probe_set_ID\trs_name\tChrom\tStrand\tHapMapII_genetic_map_position\t"
    "physical_position_build37\tSNP_type\tallele_frequencies_CEU\t"
    + "\t".join(HAPMAP_POPULATIONS[1:])
)


def legacy_row(
    name: str, chrom: str, cm: str, pos: str, snp_type: str, ceu: str, yri: str
) -> str:
    """One legacy row; only CEU and YRI have frequencies."""
    freqs = [ceu] + ["NA"] * 9 + [yri]
    return "\t".join([name, name, chrom, "*", cm, pos, snp_type, *freqs])


def write_legacy(path: Path, rows: list[str]) -> Path:
    path.write_text(HEADER + "\n" + "\n".join(rows) + "\n")
    return path


@pytest.fixture
def legacy_file(tmp_path: Path) -> Path:
    return write_legacy(
        tmp_path / "annotTiny.txt",
        [
            legacy_row("rs3", "2", "0.5", "300", "T/G", "0.25", "0.5"),
            legacy_row("rs1", "1", "0.1", "100", "A/G", "0.8", "0.1"),
            legacy_row("rs2", "1", "0.2", "200", "T/C", "0.3", "NA"),
            legacy_row("rs4", "X", "0.9", "400", "T/A", "0.6", "0.6"),
            legacy_row("rs5", "1", "0.3", "250", "D/I", "0.5", "0.5"),
            legacy_row("rs6", "Y", "NA", "600", "A/C", "0.4", "0.4"),
            legacy_row("rs7", "---", "NA", "0", "A/C", "0.4", "0.4"),
        ],
    )


@pytest.fixture
def converted(legacy_file: Path, tmp_path: Path) -> tuple[Markers, AnnotationHeader]:
    out = tmp_path / "v2.tsv.gz"
    write_legacy_conversion(out, convert_legacy(legacy_file, keep_ambiguous=True))
    return read_annotation_v2(out)


def alleles_of(markers: Markers, name: str) -> list[str]:
    row = markers.frame.filter(pl.col("id") == name).row(0, named=True)
    return [row["allele_a"], row["allele_b"]]


def test_top_strand_alleles_are_complemented_when_out_of_order(
    converted: tuple[Markers, AnnotationHeader],
) -> None:
    # Arrange
    markers, _ = converted

    # Act
    found = {name: alleles_of(markers, name) for name in ("rs1", "rs2", "rs3")}

    # Assert
    assert markers.frame["id"].to_list() == ["rs1", "rs2", "rs3", "rs4", "rs6"]
    assert found == {"rs1": ["A", "G"], "rs2": ["A", "G"], "rs3": ["A", "C"]}


def test_frequencies_are_those_of_allele_b_with_missing_kept(
    converted: tuple[Markers, AnnotationHeader],
) -> None:
    # Arrange
    markers, _ = converted

    # Act
    rows = {r["id"]: r for r in markers.frame.iter_rows(named=True)}

    # Assert
    assert rows["rs1"]["CEU"] == pytest.approx(0.2)
    assert rows["rs2"]["CEU"] == pytest.approx(0.7)
    assert rows["rs3"]["YRI"] == pytest.approx(0.5)
    assert rows["rs2"]["YRI"] is None
    assert rows["rs6"]["cm"] is None
    assert rows["rs1"]["rsid"] == "rs1"


def test_a_frequency_with_seven_decimals_is_written_without_rounding(
    tmp_path: Path,
) -> None:
    # Arrange
    source = write_legacy(
        tmp_path / "annotSeven.txt",
        [legacy_row("rs1", "1", "0.1", "100", "A/G", "0.1234567", "0.9999999")],
    )
    out = tmp_path / "seven.tsv.gz"

    # Act
    write_legacy_conversion(out, convert_legacy(source))
    markers, _ = read_annotation_v2(out)

    # Assert
    row = markers.frame.row(0, named=True)
    assert row["CEU_text"] == "0.8765433"
    assert row["CEU"] == 0.8765433
    assert float(row["YRI_text"]) == 1e-7


def test_header_records_build_and_populations(
    converted: tuple[Markers, AnnotationHeader],
) -> None:
    # Arrange
    _, header = converted

    # Act
    meta = header.meta

    # Assert
    assert meta["build"] == "GRCh37"
    assert header.populations == HAPMAP_POPULATIONS


def test_header_records_source_name_and_checksum(
    legacy_file: Path, converted: tuple[Markers, AnnotationHeader]
) -> None:
    # Arrange
    _, header = converted

    # Act
    meta = header.meta

    # Assert
    assert meta["source"] == "annotTiny.txt"
    assert meta["source_sha256"] == hashlib.sha256(legacy_file.read_bytes()).hexdigest()


def test_header_records_that_ambiguous_snps_were_kept(
    converted: tuple[Markers, AnnotationHeader],
) -> None:
    # Arrange
    _, header = converted

    # Act
    value = header.meta["ambiguous"]

    # Assert
    assert value == "kept"


def test_unplaced_rows_with_chromosome_or_position_zero_are_left_out(
    tmp_path: Path,
) -> None:
    # Arrange
    path = write_legacy(
        tmp_path / "annotZero.txt",
        [
            legacy_row("rs1", "1", "0.1", "5", "A/G", "0.5", "0.5"),
            legacy_row("rs2", "0", "0.1", "5", "A/G", "0.5", "0.5"),
            legacy_row("rs3", "2", "0.1", "0", "A/G", "0.5", "0.5"),
        ],
    )

    # Act
    conversion = convert_legacy(path)

    # Assert
    assert conversion.annotation["id"].to_list() == ["rs1"]
    assert conversion.dropped.no_position == 2


def test_a_marker_without_an_id_is_left_out(tmp_path: Path) -> None:
    # Arrange
    path = write_legacy(
        tmp_path / "annotNoId.txt",
        [
            legacy_row("rs1", "1", "0.1", "5", "A/G", "0.5", "0.5"),
            legacy_row("", "1", "0.2", "9", "A/G", "0.5", "0.5"),
        ],
    )

    # Act
    conversion = convert_legacy(path)

    # Assert
    assert conversion.annotation["id"].to_list() == ["rs1"]
    assert conversion.dropped.no_rs_id == 1


def test_a_converted_file_with_tied_positions_passes_the_map_check_of_run(
    tmp_path: Path,
) -> None:
    # Arrange: rs9 comes before rs2 in the source but after it by ID.
    path = write_legacy(
        tmp_path / "annotOrder2.txt",
        [
            legacy_row("rs1", "1", "0.1", "5", "A/G", "0.5", "0.5"),
            legacy_row("rs9", "1", "0.3", "9", "A/G", "0.5", "0.5"),
            legacy_row("rs2", "1", "0.3", "9", "A/C", "0.5", "0.5"),
        ],
    )
    out = tmp_path / "v2.tsv.gz"

    # Act
    write_legacy_conversion(out, convert_legacy(path))
    markers, _ = read_annotation_v2(out)

    # Assert
    require_map_order(markers.frame, str(out))
    assert markers.frame["id"].to_list() == ["rs1", "rs2", "rs9"]


def test_x_pseudoautosomal_rows_are_left_out_of_the_map_check(tmp_path: Path) -> None:
    # Arrange: the PAR1 row has a cM value that breaks order, as run never sees it.
    path = write_legacy(
        tmp_path / "annotPar.txt",
        [
            legacy_row("rs1", "X", "5.0", "100000", "A/G", "0.5", "0.5"),
            legacy_row("rs2", "X", "1.0", "3000000", "A/G", "0.5", "0.5"),
            legacy_row("rs3", "X", "2.0", "4000000", "A/G", "0.5", "0.5"),
        ],
    )

    # Act
    ids = convert_legacy(path).annotation["id"].to_list()

    # Assert
    assert ids == ["rs1", "rs2", "rs3"]


def test_rows_without_position_or_alleles_are_counted(legacy_file: Path) -> None:
    # Act
    conversion = convert_legacy(legacy_file)

    # Assert
    assert (conversion.dropped.no_position, conversion.dropped.no_alleles) == (1, 1)


def test_ambiguous_snps_are_dropped_by_default(legacy_file: Path) -> None:
    # Act
    default = convert_legacy(legacy_file)

    # Assert
    assert "rs4" not in default.annotation["id"].to_list()
    assert default.dropped.ambiguous == 1
    assert default.meta["ambiguous"] == "dropped"


def test_keep_ambiguous_keeps_a_t_and_c_g_snps(legacy_file: Path) -> None:
    # Act
    kept = convert_legacy(legacy_file, keep_ambiguous=True)

    # Assert
    assert "rs4" in kept.annotation["id"].to_list()
    assert kept.dropped.ambiguous == 0


def test_converting_twice_gives_the_same_bytes(
    legacy_file: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "1700000000")
    first, second = tmp_path / "a.tsv.gz", tmp_path / "b.tsv.gz"

    # Act
    write_legacy_conversion(first, convert_legacy(legacy_file))
    write_legacy_conversion(second, convert_legacy(legacy_file))

    # Assert
    assert first.read_bytes() == second.read_bytes()


def test_a_snp_type_with_one_base_twice_is_left_out(tmp_path: Path) -> None:
    # Arrange
    path = write_legacy(
        tmp_path / "annotSame.txt",
        [
            legacy_row("rs1", "1", "0.1", "5", "A/G", "0.5", "0.5"),
            legacy_row("rs2", "1", "0.2", "9", "G/G", "0.5", "0.5"),
        ],
    )

    # Act
    conversion = convert_legacy(path)

    # Assert
    assert conversion.annotation["id"].to_list() == ["rs1"]
    assert conversion.dropped.no_alleles == 1


def test_an_unreadable_file_is_an_input_error(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "annotBinary.txt"
    path.write_bytes(b"\xff\xfe\x00\x80" * 50)

    # Act / Assert
    with pytest.raises(InputError):
        convert_legacy(path)


def test_source_checksum_is_the_sha256_of_the_file(legacy_file: Path) -> None:
    # Act
    digest = file_sha256(legacy_file)

    # Assert
    assert digest == hashlib.sha256(legacy_file.read_bytes()).hexdigest()


def test_chromosomes_stay_in_contiguous_blocks(tmp_path: Path) -> None:
    # Arrange
    path = write_legacy(
        tmp_path / "annotOrder.txt",
        [
            legacy_row("rs1", "MT", "0.1", "5", "A/G", "0.5", "0.5"),
            legacy_row("rs2", "1", "0.1", "5", "A/G", "0.5", "0.5"),
            legacy_row("rs3", "Y", "0.1", "5", "A/G", "0.5", "0.5"),
            legacy_row("rs4", "MT", "0.2", "9", "A/G", "0.5", "0.5"),
            legacy_row("rs5", "Y", "0.2", "9", "A/G", "0.5", "0.5"),
        ],
    )

    # Act
    chroms = convert_legacy(path).annotation["chrom"].to_list()

    # Assert
    assert chroms == ["1", "MT", "MT", "Y", "Y"]


def test_converting_a_version_2_file_says_it_is_already_version_2(
    legacy_file: Path, tmp_path: Path
) -> None:
    # Arrange
    out = tmp_path / "v2.tsv.gz"
    write_legacy_conversion(out, convert_legacy(legacy_file))

    # Act / Assert
    with pytest.raises(InputError, match="already a version-2"):
        convert_legacy(out)


def test_a_malformed_file_is_an_input_error(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "annotBad.txt"
    path.write_text(HEADER + "\nrs1\t1\n")

    # Act / Assert
    with pytest.raises(InputError):
        convert_legacy(path)


def test_cli_reports_what_it_left_out(legacy_file: Path, tmp_path: Path) -> None:
    # Arrange
    out = tmp_path / "v2.tsv.gz"

    # Act
    result = CliRunner().invoke(
        app, ["annot", "convert-legacy", str(legacy_file), "--out", str(out)]
    )

    # Assert
    assert result.exit_code == 0, result.output
    assert "Left out 1 markers without a chromosome or position." in result.output
    assert "Left out 1 markers without two different SNP_type alleles." in result.output
    assert "Left out 1 markers that are strand-ambiguous" in result.output
    assert "Wrote 4 markers" in result.output


def test_cli_writes_the_file(legacy_file: Path, tmp_path: Path) -> None:
    # Arrange
    out = tmp_path / "v2.tsv.gz"

    # Act
    result = CliRunner().invoke(
        app, ["annot", "convert-legacy", str(legacy_file), "--out", str(out)]
    )

    # Assert
    assert result.exit_code == 0, result.output
    assert out.exists()


def test_cli_refuses_a_folder_as_the_output(legacy_file: Path, tmp_path: Path) -> None:
    # Act
    result = CliRunner().invoke(
        app, ["annot", "convert-legacy", str(legacy_file), "--out", str(tmp_path)]
    )

    # Assert
    assert result.exit_code != 0
    assert "folder" in result.output


def test_cli_refuses_to_overwrite_the_source(legacy_file: Path) -> None:
    # Act
    result = CliRunner().invoke(
        app, ["annot", "convert-legacy", str(legacy_file), "--out", str(legacy_file)]
    )

    # Assert
    assert result.exit_code != 0
    assert "overwrite" in result.output


def test_repeated_marker_ids_are_an_input_error(tmp_path: Path) -> None:
    # Arrange
    path = write_legacy(
        tmp_path / "annotDup.txt",
        [
            legacy_row("rs1", "1", "0.1", "5", "A/G", "0.5", "0.5"),
            legacy_row("rs1", "1", "0.2", "9", "A/G", "0.5", "0.5"),
        ],
    )

    # Act / Assert
    with pytest.raises(InputError, match="rs1 repeats"):
        convert_legacy(path)


def test_a_decreasing_genetic_position_is_an_input_error(tmp_path: Path) -> None:
    # Arrange
    path = write_legacy(
        tmp_path / "annotMap.txt",
        [
            legacy_row("rs1", "1", "0.5", "5", "A/G", "0.5", "0.5"),
            legacy_row("rs2", "1", "0.2", "9", "A/G", "0.5", "0.5"),
        ],
    )

    # Act / Assert
    with pytest.raises(InputError, match="must not decrease"):
        convert_legacy(path)


def test_rows_tied_on_position_are_in_id_order(tmp_path: Path) -> None:
    # Arrange
    path = write_legacy(
        tmp_path / "annotTie.txt",
        [
            legacy_row("rs9", "1", "0.1", "5", "A/G", "0.5", "0.5"),
            legacy_row("rs2", "1", "0.1", "5", "A/C", "0.5", "0.5"),
        ],
    )

    # Act
    ids = convert_legacy(path).annotation["id"].to_list()

    # Assert
    assert ids == ["rs2", "rs9"]


def test_cli_names_a_missing_output_folder(legacy_file: Path, tmp_path: Path) -> None:
    # Arrange
    out = tmp_path / "absent" / "v2.tsv.gz"

    # Act
    result = CliRunner().invoke(
        app, ["annot", "convert-legacy", str(legacy_file), "--out", str(out)]
    )

    # Assert
    assert result.exit_code != 0
    assert "does not exist" in result.output


def check_same_as_legacy(source: Path, converted: Path) -> None:
    """The converted file gives the legacy file's markers, maps, alleles and frequencies."""
    legacy, _ = read_annotation(source)
    v2, header = read_annotation_v2(converted)
    wanted = legacy.frame.filter(pl.col("chrom").is_not_null())
    wanted = wanted.sort("id")
    got = v2.frame.sort("id")
    assert got.height == wanted.height
    assert got["id"].to_list() == wanted["id"].to_list()
    assert got["rsid"].to_list() == wanted["id"].to_list()
    assert got["pos"].to_list() == wanted["pos"].to_list()
    assert got["cm"].fill_null(-1).to_list() == pytest.approx(
        wanted["cm"].fill_null(-1).to_list(), abs=1e-6
    )
    # The legacy alleles come from SNP_type, complemented when out of order.
    complement = {"A": "T", "T": "A", "C": "G", "G": "C"}
    for snp_type in wanted["snp_type"].unique().to_list():
        first, second = snp_type.split("/")
        if first > second:
            first, second = complement[first], complement[second]
        same = (wanted["snp_type"] == snp_type).to_list()
        rows = got.filter(pl.Series(same))
        assert set(zip(rows["allele_a"], rows["allele_b"], strict=True)) == {
            (first, second)
        }, snp_type
    for pop in header.populations:
        old, new = wanted[pop], got[pop]
        assert (old.is_null() == new.is_null()).all()
        assert (1 - new).drop_nulls().to_list() == pytest.approx(
            old.drop_nulls().to_list(), abs=1e-6
        )


@pytest.mark.oracle
@pytest.mark.parametrize("chip", CHIPS)
def test_public_illumina_annotation_round_trips(chip: str, tmp_path: Path) -> None:
    # Arrange
    source = ILLUMINA_DIR / f"{chip}.txt"
    if not source.exists():
        pytest.skip(f"{source} is not cached; run scripts/fetch_data.py")
    out = tmp_path / f"{chip}.tsv.gz"

    # Act
    write_legacy_conversion(out, convert_legacy(source, keep_ambiguous=True))

    # Assert
    check_same_as_legacy(source, out)


def test_a_row_without_frequencies_may_have_a_decreasing_cm(tmp_path: Path) -> None:
    # Arrange
    none = "\t".join(["NA"] * 11)
    path = write_legacy(
        tmp_path / "annotNoFreq.txt",
        [
            legacy_row("rs1", "1", "0.5", "5", "A/G", "0.5", "0.5"),
            f"rs2\trs2\t1\t*\t0.1\t9\tA/G\t{none}",
        ],
    )

    # Act
    ids = convert_legacy(path).annotation["id"].to_list()

    # Assert
    assert ids == ["rs1", "rs2"]


def test_an_output_name_without_gz_is_an_input_error(
    legacy_file: Path, tmp_path: Path
) -> None:
    # Arrange
    conversion = convert_legacy(legacy_file)

    # Act / Assert
    with pytest.raises(InputError, match=r"\.gz"):
        write_legacy_conversion(tmp_path / "v2.tsv", conversion)


def test_cli_refuses_an_output_name_without_gz(
    legacy_file: Path, tmp_path: Path
) -> None:
    # Act
    result = CliRunner().invoke(
        app,
        [
            "annot",
            "convert-legacy",
            str(legacy_file),
            "--out",
            str(tmp_path / "v2.tsv"),
        ],
    )

    # Assert
    assert result.exit_code != 0
    assert ".gz" in result.output


def test_a_frequency_outside_zero_to_one_is_an_input_error(tmp_path: Path) -> None:
    # Arrange
    path = write_legacy(
        tmp_path / "annotFreq.txt",
        [legacy_row("rs1", "1", "0.1", "5", "A/G", "1.5", "0.5")],
    )

    # Act / Assert
    with pytest.raises(InputError, match="rs1 in CEU"):
        convert_legacy(path)


def test_rows_with_non_rs_ids_are_left_out_and_counted(tmp_path: Path) -> None:
    # Arrange
    path = write_legacy(
        tmp_path / "annotCnv.txt",
        [
            legacy_row("rs1", "1", "0.1", "5", "A/G", "0.5", "0.5"),
            legacy_row("cnvi0001", "1", "0.2", "9", "A/G", "0.5", "0.5"),
        ],
    )

    # Act
    conversion = convert_legacy(path)

    # Assert
    assert conversion.annotation["id"].to_list() == ["rs1"]
    assert conversion.dropped.no_rs_id == 1
    assert conversion.meta["non_rs_dropped"] == "1"


def test_an_unambiguous_snp_without_a_first_allele_a_stops_the_conversion(
    tmp_path: Path,
) -> None:
    # Arrange: G/A is C/T on the Top strand, which r997 stops on.
    path = write_legacy(
        tmp_path / "annotTop.txt",
        [legacy_row("rs2", "1", "0.2", "200", "G/A", "0.3", "0.5")],
    )

    # Act / Assert
    with pytest.raises(InputError, match=r"rs2 \(G/A\).*first"):
        convert_legacy(path)


@pytest.mark.skipif(os.geteuid() == 0, reason="root can read any file")
def test_an_unreadable_source_is_an_input_error(
    legacy_file: Path,
) -> None:
    # Arrange
    legacy_file.chmod(0)

    # Act / Assert
    try:
        with pytest.raises(InputError, match="cannot read"):
            convert_legacy(legacy_file)
    finally:
        legacy_file.chmod(0o644)


def test_repeated_ids_are_found_whatever_the_ambiguity_option(
    tmp_path: Path,
) -> None:
    # Arrange: the second rs1 is A/T, so it is dropped unless ambiguous SNPs are kept.
    path = write_legacy(
        tmp_path / "annotDupAmb.txt",
        [
            legacy_row("rs1", "1", "0.1", "5", "A/G", "0.5", "0.5"),
            legacy_row("rs1", "1", "0.2", "9", "A/T", "0.5", "0.5"),
        ],
    )

    # Act / Assert
    for keep in (False, True):
        with pytest.raises(InputError, match="rs1 repeats"):
            convert_legacy(path, keep_ambiguous=keep)


def test_non_rs_rows_are_counted_even_without_a_position(tmp_path: Path) -> None:
    # Arrange
    path = write_legacy(
        tmp_path / "annotCnvPos.txt",
        [
            legacy_row("rs1", "1", "0.1", "5", "A/G", "0.5", "0.5"),
            legacy_row("cnvi1", "0", "0.1", "0", "D/I", "0.5", "0.5"),
        ],
    )

    # Act
    dropped = convert_legacy(path).dropped

    # Assert
    assert (dropped.no_rs_id, dropped.no_position, dropped.no_alleles) == (1, 0, 0)


def test_the_first_allele_rule_does_not_apply_off_the_usable_rows(
    tmp_path: Path,
) -> None:
    # Arrange: a G/A SNP on chromosome Y is not a row `run` can use.
    path = write_legacy(
        tmp_path / "annotYTop.txt",
        [
            legacy_row("rs1", "1", "0.1", "5", "A/G", "0.5", "0.5"),
            legacy_row("rs2", "Y", "NA", "9", "G/A", "0.5", "0.5"),
        ],
    )

    # Act
    ids = convert_legacy(path).annotation["id"].to_list()

    # Assert
    assert ids == ["rs1", "rs2"]
