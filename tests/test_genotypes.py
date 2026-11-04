import bz2
from pathlib import Path

import numpy as np
import pytest
from hypothesis import given
from hypothesis import strategies as st

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.genotypes import brlmm, illumina
from pylinkdatagen.model import SampleMap

DATA = Path(__file__).parent / "data"
IDS = (("F", "1"), ("F", "2"))


def test_read_brlmm_keeps_affymetrix_markers_and_last_duplicate():
    # Act
    genotypes, tallies = brlmm.read_brlmm(
        DATA / "calls_affy.txt", [3, 1], IDS, affy_only=True
    )

    # Assert
    assert genotypes.marker_ids.tolist() == ["SNP_A-5", "SNP_A-7", "SNP_A-1"]
    assert genotypes.calls.tolist() == [[2, -1], [1, 1], [-1, 2]]
    assert tallies.total.tolist() == [4, 4]
    assert tallies.hom.tolist() == [2, 2]
    assert tallies.het.tolist() == [1, 1]
    assert tallies.miss.tolist() == [1, 1]


@pytest.mark.divergence(33)
def test_read_brlmm_shifts_crlmm_codes(tmp_path):
    # Arrange
    path = tmp_path / "calls.txt"
    path.write_text("rs1\t0\t3\n\nrs2\t2\t1\n")

    # Act
    genotypes, _ = brlmm.read_brlmm(path, [1, 2], IDS, crlmm=True)

    # Assert
    assert genotypes.calls.tolist() == [[-1, 2], [1, 0]]


@pytest.mark.divergence(29)
@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("rs1 0\n", "has 1 calls"),
        ("rs1 0 3\n", "Genotype call 3"),
        ("rs1 0 AA\n", "Non-integer"),
    ],
)
def test_read_brlmm_rejects_malformed_calls(tmp_path, text, message):
    # Arrange
    path = tmp_path / "calls.txt"
    path.write_text(text)

    # Act and assert
    with pytest.raises(InputError, match=message):
        brlmm.read_brlmm(path, [1, 2], IDS)


@given(
    st.lists(
        st.lists(st.sampled_from([-1, 0, 1, 2]), min_size=2, max_size=2), min_size=1
    )
)
def test_read_brlmm_round_trips_calls(tmp_path_factory, rows):
    # Arrange
    path = tmp_path_factory.mktemp("brlmm") / "calls.txt"
    path.write_text("".join(f"rs{i} {a} {b}\n" for i, (a, b) in enumerate(rows)))

    # Act
    genotypes, _ = brlmm.read_brlmm(path, [1, 2], IDS)

    # Assert
    assert genotypes.calls.tolist() == rows


def test_read_final_report_keeps_rs_snps_without_indels():
    # Act
    report = illumina.read_final_report(DATA / "S1.FinalReport.txt")

    # Assert
    assert report.calls == {"rs10": "AC", "rs11": "GG", "rs15": "--", "rs20": "AG"}
    assert (report.rows, report.hom, report.het, report.miss) == (4, 1, 2, 1)


def test_read_final_report_reads_bzip2(tmp_path):
    # Arrange
    path = tmp_path / "S1.FinalReport.txt.bz2"
    path.write_bytes(bz2.compress((DATA / "S1.FinalReport.txt").read_bytes()))

    # Act
    report = illumina.read_final_report(path)

    # Assert
    assert report == illumina.read_final_report(DATA / "S1.FinalReport.txt")


def test_read_final_report_falls_back_to_fixed_columns(tmp_path):
    # Arrange
    path = tmp_path / "S.txt"
    path.write_text("[Data]\nID\tName\tX\tA1\tA2\nS\trs1\tz\tC\tT\n")

    # Act
    report = illumina.read_final_report(path)

    # Assert
    assert report.calls == {"rs1": "CT"}


@pytest.mark.divergence(30)
def test_combine_final_reports_requires_same_snps():
    # Arrange
    a = illumina.FinalReport({"rs1": "AA", "rs2": "AG"}, 2, 1, 1, 0)
    b = illumina.FinalReport({"rs1": "GG"}, 1, 1, 0, 0)

    # Act and assert
    with pytest.raises(InputError, match="-removeAIS"):
        illumina.combine_final_reports([a, b], IDS)


@pytest.mark.divergence(30)
def test_combine_final_reports_keeps_common_snps_with_remove_ais():
    # Arrange
    a = illumina.FinalReport({"rs1": "AA", "rs2": "AG"}, 2, 1, 1, 0)
    b = illumina.FinalReport({"rs1": "GG"}, 1, 1, 0, 0)

    # Act
    calls, tallies = illumina.combine_final_reports([a, b], IDS, remove_ais=True)

    # Assert
    assert calls.marker_ids.tolist() == ["rs1"]
    assert calls.calls.tolist() == [["AA", "GG"]]
    assert tallies.total.tolist() == [2, 1]


@pytest.mark.divergence(18)
def test_final_report_paths(tmp_path):
    # Arrange
    listed = SampleMap(columns=(0, 1), files=("0", "S1.txt"))
    numbered = SampleMap(columns=(0, 3))

    # Act
    from_dir = illumina.final_report_paths(str(tmp_path), listed)
    from_prefix = illumina.final_report_paths("run/batch", numbered)

    # Assert
    assert from_dir == [tmp_path / "S1.txt"]
    assert from_prefix == [Path("run/batch_FinalReport3.txt")]


def test_genotype_matrix_is_int8():
    # Act
    genotypes, _ = brlmm.read_brlmm(
        DATA / "calls_affy.txt", [1, 2], IDS, affy_only=True
    )

    # Assert
    assert genotypes.calls.dtype == np.int8
