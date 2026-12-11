"""`tests/oracle/exact_annot.pl` on a tiny annotation and FinalReports.

The script decides which markers the port bins (divergences 44 and 17), so the exact
FinalReport scenarios depend on it. It is plain Perl with core modules only (it needs
`perl` with IO::Compress, which the oracle container and macOS have), so it runs here
without the container. The same files are read with the port's own reader, and the
markers the port keeps must be the ones the script keeps, so the two cannot drift
apart.
"""

import bz2
import gzip
import subprocess
from pathlib import Path

import pytest
from oracle_support import called_markers

from pylinkdatagen.run.finalreport import array_annotation
from pylinkdatagen.run.pipeline import drop_pseudoautosomal, filter_chromosomes

SCRIPT = Path(__file__).parent / "oracle" / "exact_annot.pl"
POPULATIONS = "ASW\tCHB\tCHD\tGIH\tJPT\tLWK\tMEX\tMKK\tTSI\tYRI"
HEADER = (
    "Probe_set_ID\trs_name\tChrom\tStrand\tHapMapII_genetic_map_position\t"
    f"physical_position_build37\tSNP_type\tallele_frequencies_CEU\t{POPULATIONS}"
)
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
    ("rs12", "1", 12_000, "A/G"),  # called only in the two-member gzip file
    ("rs13", "1", 13_000, "A/G"),  # called only in the bzip2 file
    ("rs14", "1", 14_000, "A/G"),  # "--" in every sample
    ("rs15", "1", 15_000, "A/G"),  # SNP_type that cannot be parsed
    ("rs16", "1", 16_000, "A/G"),  # called only in the file with CR line ends
]
SAMPLES = ["S1", "S2", "S3", "S4"]
CALLS = {
    "S1": {
        "rs1": ("A", "G"),
        "rs2": ("A", "-"),
        "rs3": ("A", "C"),
        "rs4": ("T", "G"),
        "rs5": ("G", "A"),
        "rs6": ("A", "A"),
        "rs8": ("A", "G"),
        "rs9": ("A", "G"),
        "rs11": ("A", ""),
        "rs15": ("A", "G"),
    },
    "S2": {"rs6": ("I", "D"), "rs12": ("A", "A")},
    "S3": {"rs13": ("G", "G")},
    "S4": {"rs16": ("A", "A")},
}
KEPT = ["rs1", "rs3", "rs9", "rs12", "rs13", "rs16"]


def final_report(sample: str, extra: list[str] | None = None) -> list[str]:
    """Lines of a FinalReport in which `sample` reports every SNP but rs10 and calls
    those in `CALLS`, and `extra` rows follow."""
    lines = ["[Header]", "GSGT Version\t1", "", "[Data]", DATA_HEADER]
    for name, *_ in ANNOTATION:
        if name != "rs10":
            first, second = CALLS[sample].get(name, ("-", "-"))
            lines.append(f"{sample}\t{name}\t{first}\t{second}\tzz")
    return lines + (extra or [])


def as_bytes(lines: list[str], ending: str = "\n") -> bytes:
    return (ending.join(lines) + ending).encode()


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
        cm = position / 100_000
        rows.append(
            f"{name}\t{name}\t{chrom}\t*\t{cm}\t{position}\t{shown}\t0.5\t"
            + "\t".join(["NA"] * 10)
        )
    (tmp_path / "annot.txt").write_text("\n".join(rows) + "\n")
    # A sample outside the pedigree, and a row that is not an rs name, in the first file.
    outsider = ["OTHER\trs7\tA\tA\tzz", "S1\t200003\tA\tG\tzz"]
    (tmp_path / "plain.FinalReport.txt").write_bytes(
        as_bytes(final_report("S1", outsider))
    )
    # Two gzip members, as bgzip writes: a reader must go on after the first.
    lines = final_report("S2")
    members = [as_bytes(lines[:12]), as_bytes(lines[12:])]
    (tmp_path / "zipped.FinalReport.txt.gz").write_bytes(
        b"".join(gzip.compress(m) for m in members)
    )
    # A compressed file is told by its first bytes, whatever its name.
    (tmp_path / "bzipped.FinalReport.txt").write_bytes(
        bz2.compress(as_bytes(final_report("S3")))
    )
    (tmp_path / "cr.FinalReport.txt").write_bytes(as_bytes(final_report("S4"), "\r"))
    names = [
        "plain.FinalReport.txt",
        "zipped.FinalReport.txt.gz",
        "bzipped.FinalReport.txt",
        "cr.FinalReport.txt",
    ]
    (tmp_path / "x.wsl").write_text("\n".join(names) + "\n")
    # Leading white space is ignored, as Python's split() ignores it.
    (tmp_path / "x.ped").write_text(
        "  F\tS1\t0\t0\t1\t0\n F S2 0 0 2 0\nF\tS3\t0\t0\t1\t0\nF S4 0 0 2 0\n"
    )
    return tmp_path


def script_kept(directory: Path) -> list[str]:
    result = run_script(directory, "annot.txt", f"{directory}/", "x.wsl", "x.ped")
    assert result.returncode == 0, result.stderr
    lines = result.stdout.splitlines()
    assert lines[0] == HEADER
    return [line.split("\t")[1] for line in lines[1:]]


def port_kept(directory: Path) -> list[str]:
    """The markers `linkdatagen run --finalreport` bins from the same files: the
    annotation's autosomal and X markers outside the PARs that a sample has a call at."""
    markers, _ = array_annotation(directory / "annot.txt", "CEU")
    usable = filter_chromosomes(markers, "CEU", None)
    binned, _ = drop_pseudoautosomal(usable, "GRCh37")
    reports = [directory / name for name in (directory / "x.wsl").read_text().split()]
    called = called_markers(binned, reports, SAMPLES)
    return [m for m in binned.frame["id"].to_list() if m in called]


def test_exact_annot_keeps_only_the_markers_the_port_bins(inputs: Path) -> None:
    # Act
    kept = script_kept(inputs)

    # Assert
    assert kept == KEPT


def test_the_port_bins_the_markers_exact_annot_keeps(inputs: Path) -> None:
    # Act
    from_the_port = port_kept(inputs)

    # Assert
    assert from_the_port == script_kept(inputs) == KEPT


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
