"""`tests/oracle/exact_annot.pl` on a tiny annotation and FinalReports.

The script decides which markers the port bins (divergences 44 and 17), so the exact
FinalReport scenarios depend on it. It is plain Perl with core modules only, so it
runs here with the `perl` on the PATH, without the oracle container.
"""

import bz2
import gzip
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parent / "oracle" / "exact_annot.pl"
HEADER = "Probe_set_ID\trs_name\tChrom\tStrand\tcM\tposition\tSNP_type\tfreq"
DATA_HEADER = "Sample ID\tSNP Name\tAllele1 - Top\tAllele2 - Top\tSNP Name"
"""The SNP Name column is repeated; the first one counts."""

ANNOTATION = [
    # name, chromosome, position, SNP_type
    ("rs1", "1", 1000, "A/G"),  # AG: a call
    ("rs2", "1", 2000, "A/G"),  # "A-": a half call, missing once recoded
    ("rs3", "1", 3000, "T/G"),  # on the Top strand A/C: AC is a call
    ("rs4", "1", 4000, "T/G"),  # TG is not the SNP's Top alleles
    ("rs5", "1", 5000, "A/G"),  # GA: the higher allele first is not recoded
    ("rs6", "1", 6000, "A/G"),  # an insertion row in one sample
    ("rs7", "1", 7000, "A/G"),  # called only by a sample outside the pedigree
    ("rs8", "X", 100_000, "A/G"),  # inside PAR1
    ("rs9", "X", 5_000_000, "A/G"),  # on X outside the PARs
    ("rs10", "1", 10_000, "A/G"),  # no row at all
    ("rs11", "1", 11_000, "A/G"),  # one base only
    ("rs12", "1", 12_000, "A/G"),  # called only in the gzipped file
    ("rs13", "1", 13_000, "A/G"),  # called only in the bzip2 file
    ("rs14", "1", 14_000, "A/G"),  # "--" in every sample
    ("rs15", "1", 15_000, "A/G"),  # SNP_type that cannot be parsed
]
PLAIN = [
    ("S1", "rs1", "A", "G"),
    ("S1", "rs2", "A", "-"),
    ("S1", "rs3", "A", "C"),
    ("S1", "rs4", "T", "G"),
    ("S1", "rs5", "G", "A"),
    ("S1", "rs6", "A", "A"),
    ("OTHER", "rs7", "A", "A"),
    ("S1", "rs8", "A", "G"),
    ("S1", "rs9", "A", "G"),
    ("S1", "rs11", "A", ""),
    ("S1", "rs14", "-", "-"),
    ("S1", "rs15", "A", "G"),
    ("S1", "200003", "A", "G"),
]
GZIPPED = [("S2", "rs6", "I", "D"), ("S2", "rs12", "A", "A"), ("S2", "rs14", "-", "-")]
BZIPPED = [("S3", "rs13", "G", "G")]
KEPT = ["rs1", "rs3", "rs9", "rs12", "rs13"]


def final_report(rows: list[tuple[str, str, str, str]]) -> bytes:
    lines = ["[Header]", "GSGT Version\t1", "[Data]", DATA_HEADER]
    lines += [f"{s}\t{snp}\t{a}\t{b}\tzz" for s, snp, a, b in rows]
    return ("\n".join(lines) + "\n").encode()


def run_script(directory: Path, *arguments: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["perl", str(SCRIPT), *arguments],
        cwd=directory,
        capture_output=True,
        text=True,
        check=False,
    )


@pytest.fixture
def inputs(tmp_path: Path) -> Path:
    rows = [HEADER]
    for name, chrom, position, kind in ANNOTATION:
        shown = "unknown" if name == "rs15" else kind
        rows.append(f"{name}\t{name}\t{chrom}\t*\t1.0\t{position}\t{shown}\t0.5")
    (tmp_path / "annot.txt").write_text("\n".join(rows) + "\n")
    (tmp_path / "plain.FinalReport.txt").write_bytes(final_report(PLAIN))
    (tmp_path / "zipped.FinalReport.txt.gz").write_bytes(
        gzip.compress(final_report(GZIPPED))
    )
    # A compressed file is told by its first bytes, whatever its name.
    (tmp_path / "bzipped.FinalReport.txt").write_bytes(
        bz2.compress(final_report(BZIPPED))
    )
    names = (
        "plain.FinalReport.txt\nzipped.FinalReport.txt.gz\nbzipped.FinalReport.txt\n"
    )
    (tmp_path / "x.wsl").write_text(names)
    # Leading white space is ignored, as Python's split() ignores it.
    (tmp_path / "x.ped").write_text(
        "  F\tS1\t0\t0\t1\t0\n F S2 0 0 2 0\nF\tS3\t0\t0\t1\t0\n"
    )
    return tmp_path


def test_exact_annot_keeps_only_the_markers_the_port_bins(inputs: Path) -> None:
    # Arrange
    arguments = ("annot.txt", f"{inputs}/", "x.wsl", "x.ped")

    # Act
    result = run_script(inputs, *arguments)

    # Assert
    assert result.returncode == 0, result.stderr
    lines = result.stdout.splitlines()
    assert lines[0] == HEADER
    assert [line.split("\t")[1] for line in lines[1:]] == KEPT


def test_exact_annot_stops_when_the_list_names_no_report(inputs: Path) -> None:
    # Arrange
    (inputs / "empty.wsl").write_text("0\n0\n")

    # Act
    result = run_script(inputs, "annot.txt", f"{inputs}/", "empty.wsl", "x.ped")

    # Assert
    assert result.returncode != 0
    assert "names no FinalReport" in result.stderr


def test_exact_annot_stops_when_a_column_is_missing(inputs: Path) -> None:
    # Arrange
    (inputs / "bad.FinalReport.txt").write_text(
        "[Data]\nSample ID\tSNP Name\tAllele1 - Top\nS1\trs1\tA\n"
    )
    (inputs / "bad.wsl").write_text("bad.FinalReport.txt\n")

    # Act
    result = run_script(inputs, "annot.txt", f"{inputs}/", "bad.wsl", "x.ped")

    # Assert
    assert result.returncode != 0
    assert "no Allele2 - Top column" in result.stderr
