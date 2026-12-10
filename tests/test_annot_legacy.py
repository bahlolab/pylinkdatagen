"""Tests for converting legacy LINKDATAGEN Illumina annotations to version 2."""

import gzip
import hashlib
from pathlib import Path

import polars as pl
import pytest
from oracle_support import DATA
from typer.testing import CliRunner

from pylinkdatagen.annot.legacy import (
    convert_legacy,
    file_sha256,
    write_legacy_conversion,
)
from pylinkdatagen.cli import app
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.annotation import read_annotation
from pylinkdatagen.io.annotation_v2 import read_annotation_v2
from pylinkdatagen.model import HAPMAP_POPULATIONS

ILLUMINA_DIR = DATA / "annot" / "annotIllumina"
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


@pytest.fixture
def legacy_file(tmp_path: Path) -> Path:
    rows = [
        legacy_row("rs3", "2", "0.5", "300", "T/G", "0.25", "0.5"),
        legacy_row("rs1", "1", "0.1", "100", "A/G", "0.8", "0.1"),
        legacy_row("rs2", "1", "0.2", "200", "G/A", "0.3", "NA"),
        legacy_row("rs4", "X", "0.9", "400", "T/A", "0.6", "0.6"),
        legacy_row("rs5", "1", "0.3", "250", "D/I", "0.5", "0.5"),
        legacy_row("rs6", "Y", "NA", "600", "A/C", "0.4", "0.4"),
        legacy_row("rs7", "---", "NA", "0", "A/C", "0.4", "0.4"),
    ]
    path = tmp_path / "annotTiny.txt"
    path.write_text(HEADER + "\n" + "\n".join(rows) + "\n")
    return path


def test_synthetic_conversion_gives_top_strand_alleles_and_allele_b_frequencies(
    legacy_file: Path, tmp_path: Path
) -> None:
    # Arrange
    out = tmp_path / "v2.tsv.gz"

    # Act
    conversion = convert_legacy(legacy_file)
    write_legacy_conversion(out, conversion)
    markers, header = read_annotation_v2(out)

    # Assert
    frame = markers.frame
    assert frame["id"].to_list() == ["rs1", "rs2", "rs3", "rs4", "rs6"]
    by_id = {row["id"]: row for row in frame.iter_rows(named=True)}
    assert [by_id["rs1"][c] for c in ("allele_a", "allele_b")] == ["A", "G"]
    assert by_id["rs1"]["CEU"] == pytest.approx(0.2)
    # G/A is on the other strand from A/G, so its Top alleles are the complements.
    assert [by_id["rs2"][c] for c in ("allele_a", "allele_b")] == ["C", "T"]
    assert by_id["rs2"]["CEU"] == pytest.approx(0.7)
    # T/G is complemented to A/C; the frequency still describes allele A.
    assert [by_id["rs3"][c] for c in ("allele_a", "allele_b")] == ["A", "C"]
    assert by_id["rs3"]["YRI"] == pytest.approx(0.5)
    assert by_id["rs2"]["YRI"] is None
    assert by_id["rs6"]["cm"] is None
    assert by_id["rs1"]["rsid"] == "rs1"
    assert (conversion.no_position, conversion.no_alleles) == (1, 1)
    assert header.meta["build"] == "GRCh37"
    assert header.meta["source"] == "annotTiny.txt"
    assert (
        header.meta["source_sha256"]
        == hashlib.sha256(legacy_file.read_bytes()).hexdigest()
    )
    assert header.populations == HAPMAP_POPULATIONS


def test_drop_ambiguous_leaves_out_a_t_and_c_g_snps(legacy_file: Path) -> None:
    # Arrange
    kept = convert_legacy(legacy_file)

    # Act
    dropped = convert_legacy(legacy_file, drop_ambiguous=True)

    # Assert
    assert "rs4" in kept.annotation["id"].to_list()
    assert "rs4" not in dropped.annotation["id"].to_list()
    assert dropped.ambiguous == 1


def test_conversion_is_deterministic_and_the_source_checksum_matches(
    legacy_file: Path, tmp_path: Path
) -> None:
    # Arrange
    conversion = convert_legacy(legacy_file)
    first, second = tmp_path / "a.tsv.gz", tmp_path / "b.tsv.gz"

    # Act
    write_legacy_conversion(first, conversion)
    write_legacy_conversion(second, conversion)

    # Assert
    assert first.read_bytes() == second.read_bytes()
    with gzip.open(first, "rt") as handle:
        assert file_sha256(legacy_file) in handle.read()


def test_converting_a_version_2_file_is_an_error(
    legacy_file: Path, tmp_path: Path
) -> None:
    # Arrange
    out = tmp_path / "v2.tsv.gz"
    write_legacy_conversion(out, convert_legacy(legacy_file))

    # Act / Assert
    with pytest.raises(InputError, match="use read_annotation_v2"):
        convert_legacy(out)


def test_cli_converts_and_reports_what_it_left_out(
    legacy_file: Path, tmp_path: Path
) -> None:
    # Arrange
    out = tmp_path / "v2.tsv.gz"

    # Act
    result = CliRunner().invoke(
        app, ["annot", "convert-legacy", str(legacy_file), "--out", str(out)]
    )

    # Assert
    assert result.exit_code == 0, result.output
    assert "Left out 1 markers without a chromosome or position." in result.output
    assert "Left out 1 markers without two SNP_type alleles." in result.output
    assert "Wrote 5 markers" in result.output
    assert out.exists()


def check_same_as_legacy(source: Path, converted: Path) -> None:
    """The converted file gives the legacy file's markers, maps, alleles and frequencies."""
    legacy, _ = read_annotation(source)
    v2, header = read_annotation_v2(converted)
    wanted = legacy.frame.filter(pl.col("chrom").is_not_null())
    wanted = wanted.sort("chrom", "pos")
    got = v2.frame.sort("chrom", "pos")
    assert got.height == wanted.height
    assert got["id"].to_list() == wanted["id"].to_list()
    assert got["rsid"].to_list() == wanted["rsid"].to_list()
    assert got["pos"].to_list() == wanted["pos"].to_list()
    assert got["cm"].fill_null(-1).to_list() == pytest.approx(
        wanted["cm"].fill_null(-1).to_list(), abs=1e-6
    )
    # The legacy alleles come from SNP_type, complemented when out of order.
    for flip, pair in (("A/G", "AG"), ("T/G", "AC"), ("G/A", "CT"), ("C/T", "CT")):
        same = wanted["snp_type"] == flip
        assert set(got.filter(same)["allele_a"] + got.filter(same)["allele_b"]) <= {
            pair,
            pair[::-1],
        }
    for pop in header.populations:
        old, new = wanted[pop], got[pop]
        assert (old.is_null() == new.is_null()).all()
        assert (1 - new).drop_nulls().to_list() == pytest.approx(
            old.drop_nulls().to_list(), abs=1e-6
        )


@pytest.mark.parametrize("chip", CHIPS)
def test_public_illumina_annotation_round_trips(chip: str, tmp_path: Path) -> None:
    # Arrange
    source = ILLUMINA_DIR / f"{chip}.txt"
    if not source.exists():
        pytest.skip(f"{source} is not cached; run scripts/fetch_data.py")
    out = tmp_path / f"{chip}.tsv.gz"

    # Act
    write_legacy_conversion(out, convert_legacy(source))

    # Assert
    check_same_as_legacy(source, out)
