from pathlib import Path

import numpy as np
import polars as pl
import pytest

from pylinkdatagen.errors import InputError
from pylinkdatagen.io import annotation
from pylinkdatagen.match import (
    NO_ALLELE,
    allele_b_frequencies,
    allele_codes,
    intersect,
    recode_illumina,
    require_unique_names,
)
from pylinkdatagen.model import AlleleCalls, Genotypes

DATA = Path(__file__).parent / "data"
IDS = (("F", "1"),)


def markers_from(name: str):
    markers, _ = annotation.read_annotation(DATA / name)
    return annotation.dedupe_last(annotation.filter_annotation(markers, "CEU"))


def test_intersect_keeps_annotation_order_and_counts():
    # Arrange
    markers = markers_from("annot_affy.txt")
    genotypes = Genotypes(
        marker_ids=pl.Series(["SNP_A-5", "SNP_A-9", "SNP_A-4"]),
        sample_ids=IDS,
        calls=np.array([[2], [1], [0]], dtype=np.int8),
    )

    # Act
    matched, matched_genotypes, report = intersect(markers, genotypes)

    # Assert
    assert matched.frame["id"].to_list() == ["SNP_A-4", "SNP_A-5"]
    assert matched_genotypes.calls.tolist() == [[0], [2]]
    assert (report.absent_from_annotation, report.absent_from_genotypes) == (1, 1)


def test_intersect_rejects_duplicate_annotation_ids():
    # Arrange
    markers, _ = annotation.read_annotation(DATA / "annot_affy.txt")
    duplicated = annotation.filter_annotation(markers, "CEU")
    genotypes = Genotypes(
        marker_ids=pl.Series(["SNP_A-1"]),
        sample_ids=IDS,
        calls=np.array([[0]], dtype=np.int8),
    )

    # Act and assert
    with pytest.raises(ValueError, match="dedupe_last"):
        intersect(duplicated, genotypes)


def test_recode_legacy_illumina_uses_complemented_snp_type():
    # Arrange: rs10 is T/G, so Top-strand calls are on A/C.
    markers = markers_from("annot_illumina_legacy.txt")
    calls = AlleleCalls(
        marker_ids=pl.Series(["rs10", "rs11", "rs15", "rs16"]),
        sample_ids=IDS,
        calls=np.array([["AC"], ["GG"], ["--"], ["AT"]]),
    )
    matched, calls, _ = intersect(markers, calls)

    # Act
    _, genotypes, unrecoded = recode_illumina(matched, calls)

    # Assert
    assert genotypes.calls.ravel().tolist() == [1, 2, -1, -1]
    assert unrecoded == 1


@pytest.mark.divergence(32)
def test_recode_legacy_illumina_misses_unparsed_snp_type(tmp_path):
    # Arrange: r997 would recode rs11 with rs10's alleles.
    path = tmp_path / "annot.txt"
    path.write_text(
        (DATA / "annot_illumina_legacy.txt")
        .read_text()
        .replace("\tA/G\t0.3", "\t?\t0.3")
    )
    markers, _ = annotation.read_annotation(path)
    calls = AlleleCalls(
        marker_ids=pl.Series(["rs10", "rs11"]),
        sample_ids=IDS,
        calls=np.array([["AC"], ["AC"]]),
    )
    filtered = annotation.dedupe_last(annotation.filter_annotation(markers, "CEU"))
    matched, calls, _ = intersect(filtered, calls)

    # Act
    _, genotypes, unrecoded = recode_illumina(matched, calls)

    # Assert
    assert genotypes.calls.ravel().tolist() == [1, -1]
    assert unrecoded == 1


def test_recode_legacy_illumina_rejects_kept_cg_snps(tmp_path):
    # Arrange: r997 stops on C/G SNPs, whose Top alleles do not start with A.
    path = tmp_path / "annot.txt"
    path.write_text(
        (DATA / "annot_illumina_legacy.txt")
        .read_text()
        .replace("\tA/G\t0.3", "\tC/G\t0.3")
    )
    markers, _ = annotation.read_annotation(path)
    filtered = annotation.filter_annotation(markers, "CEU", keep_ambiguous=True)
    calls = AlleleCalls(
        marker_ids=pl.Series(["rs11", "rs12"]),
        sample_ids=IDS,
        calls=np.array([["CG"], ["AT"]]),
    )
    matched, calls, _ = intersect(annotation.dedupe_last(filtered), calls)

    # Act and assert
    with pytest.raises(InputError, match=r"rs11 \(C/G\) is strand-ambiguous"):
        recode_illumina(matched, calls)


def test_recode_universal_complements_bottom_strand_and_flips_frequency():
    # Arrange: rs21 is C/T on the B strand, so Top calls are on A/G.
    markers = markers_from("annot_universal.txt")
    calls = AlleleCalls(
        marker_ids=pl.Series(["rs20", "rs21"]),
        sample_ids=IDS,
        calls=np.array([["AA"], ["AG"]]),
    )
    matched, calls, _ = intersect(markers, calls)

    # Act
    recoded, genotypes, unrecoded = recode_illumina(matched, calls)

    # Assert
    assert genotypes.calls.ravel().tolist() == [0, 1]
    assert recoded.frame["CEU"].to_list() == [0.2, 0.7]
    assert unrecoded == 0


def test_recode_rejects_identical_alleles(tmp_path):
    # Arrange
    path = tmp_path / "annot.txt"
    path.write_text(
        (DATA / "annot_universal.txt").read_text().replace("\tA\tG\t0.2", "\tA\tA\t0.2")
    )
    markers, _ = annotation.read_annotation(path)
    calls = AlleleCalls(pl.Series(["rs20"]), IDS, np.array([["AA"]]))
    filtered = annotation.dedupe_last(annotation.filter_annotation(markers, "CEU"))
    matched, calls, _ = intersect(filtered, calls)

    # Act and assert
    with pytest.raises(InputError, match="same allele twice"):
        recode_illumina(matched, calls)


def test_allele_codes_give_no_code_to_alleles_longer_than_one_character() -> None:
    # Arrange
    alleles = pl.Series(["A", "AT", "?"])

    # Act
    codes = allele_codes(alleles)

    # Assert
    assert codes[:, 0].tolist() == [ord("A"), int(NO_ALLELE), ord("?")]


def test_recode_with_no_matched_markers_gives_empty_genotypes() -> None:
    # Arrange
    markers = markers_from("annot_universal.txt")
    calls = AlleleCalls(pl.Series(["rs_absent"]), IDS, np.array([["AA"]]))
    matched, calls, _ = intersect(markers, calls)

    # Act
    recoded, genotypes, unrecoded = recode_illumina(matched, calls)

    # Assert
    assert recoded.frame.height == 0
    assert genotypes.calls.shape == (0, 1)
    assert unrecoded == 0


def test_allele_b_frequencies_flips_allele_a_frequencies() -> None:
    # Arrange
    markers = markers_from("annot_illumina_legacy.txt")

    # Act
    flipped = allele_b_frequencies(markers, ("CEU",))

    # Assert
    assert flipped.freq_allele == "B"
    assert flipped.frame["CEU"].to_list() == pytest.approx(
        [1 - p for p in markers.frame["CEU"].to_list()]
    )
    assert allele_b_frequencies(flipped, ("CEU",)) is flipped


def test_allele_b_frequencies_drops_the_text_of_the_flipped_columns() -> None:
    # Arrange
    markers = markers_from("annot_illumina_legacy.txt")
    assert "CEU_text" in markers.frame.columns

    # Act
    flipped = allele_b_frequencies(markers, ("CEU",))

    # Assert
    assert "CEU_text" not in flipped.frame.columns


def test_require_unique_names_accepts_the_shipped_legacy_layout() -> None:
    # Arrange
    markers = markers_from("annot_illumina_legacy.txt")

    # Act
    require_unique_names(markers)

    # Assert
    assert markers.name_column == "rsid"


def test_require_unique_names_stops_on_a_repeated_probe_id() -> None:
    # Arrange
    markers = markers_from("annot_illumina_legacy.txt")
    frame = markers.frame.with_columns(
        rsid=pl.when(pl.col("id") == "rs11").then(pl.lit("rs10")).otherwise("rsid")
    )

    # Act and assert
    with pytest.raises(InputError, match="rs10"):
        require_unique_names(markers.with_frame(frame))
