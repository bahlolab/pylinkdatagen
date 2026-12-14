"""Founder allele frequencies (`--freq`, `alleleFreqs.txt`) and `plink.frq`."""

import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from test_run import AUTOSOMAL, X_SITES, make_inputs, run_args
from typer.testing import CliRunner

from pylinkdatagen.cli import app
from pylinkdatagen.founder_freqs import HEADER, FounderCounts, founder_counts
from pylinkdatagen.io import pedigree as ped_io
from pylinkdatagen.model import Genotypes, SampleMap

PEDIGREE = pl.DataFrame(
    {
        "fid": ["F"] * 3,
        "iid": ["P1", "P2", "C1"],
        "pid": ["0", "0", "P1"],
        "mid": ["0", "0", "P2"],
        "sex": ["1", "2", "1"],
        "affection": ["1", "1", "2"],
    }
)


def counts_for(calls: list[list[int]], on_x: list[bool]) -> FounderCounts:
    """Founder counts for P1 (male), P2 (female) and their son C1, one row per marker."""
    array = np.array(calls, dtype=np.int8)
    genotypes = Genotypes(
        marker_ids=pl.Series("id", [f"m{i}" for i in range(len(calls))]),
        sample_ids=(("F", "P1"), ("F", "P2"), ("F", "C1")),
        calls=array,
    )
    return founder_counts(
        genotypes,
        ped_io.build_pedigree(PEDIGREE),
        SampleMap(columns=(1, 2, 3)),
        np.array(on_x),
    )


def test_autosomal_founders_add_two_alleles_each_and_children_none() -> None:
    # Arrange
    calls = [[0, 1, 1], [-1, 2, 0]]

    # Act
    counts = counts_for(calls, [False, False])

    # Assert
    assert counts.allele1.tolist() == [3, 0]
    assert counts.hets.tolist() == [1, 0]
    assert counts.allele2.tolist() == [1, 2]
    assert counts.missing.tolist() == [0, 2]
    assert counts.frequency()[0] == pytest.approx(0.75)


def test_a_male_adds_one_allele_on_x_and_a_het_male_call_is_ignored() -> None:
    # Arrange: P1 is the male founder
    calls = [[0, 1, 0], [1, 2, 0], [-1, -1, 0]]

    # Act
    counts = counts_for(calls, [True, True, True])

    # Assert
    assert counts.allele1.tolist() == [2, 0, 0]
    assert counts.hets.tolist() == [1, 0, 0]
    assert counts.allele2.tolist() == [1, 2, 0]
    assert counts.missing.tolist() == [0, 0, 3]


def test_no_observed_allele_gives_no_frequency() -> None:
    # Arrange
    calls = [[-1, -1, 1]]

    # Act
    counts = counts_for(calls, [False])

    # Assert
    assert np.isnan(counts.frequency()[0])


def rows_of(path: Path) -> list[list[str]]:
    return [line.split("\t") for line in path.read_text().splitlines()[1:]]


def test_run_writes_allele_freqs_only_when_asked(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path)

    # Act
    plain = CliRunner().invoke(app, run_args(inputs))
    written = (inputs["out"] / "alleleFreqs.txt").exists()

    # Assert
    assert plain.exit_code == 0, plain.output
    assert not written


def test_run_freq_counts_the_founders_at_every_marker_before_selection(
    tmp_path: Path,
) -> None:
    # Arrange
    inputs = make_inputs(tmp_path)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--freq"))

    # Assert
    assert result.exit_code == 0, result.output
    table = inputs["out"] / "alleleFreqs.txt"
    assert table.read_text().splitlines()[0] == HEADER
    rows = rows_of(table)
    record = json.loads((inputs["out"] / "run.json").read_text())
    assert len(rows) == record["markers"]["after_wfhbs"]
    autosomal = [r for r in rows if r[0] == "1"]
    x = [r for r in rows if r[0] == "23"]
    assert len(autosomal) == AUTOSOMAL - 1
    assert len(x) == X_SITES
    # Two founders: two alleles each on autosomes; the father has one on X.
    assert {int(r[6]) + int(r[8]) + int(r[9]) for r in autosomal} == {4}
    assert {int(r[6]) + int(r[8]) + int(r[9]) for r in x} == {3}
    for row in rows:
        assert row[5] == f"{int(row[6]) / (int(row[6]) + int(row[8])):1.4f}"


def test_run_freq_prints_the_panel_frequency_of_allele_1(tmp_path: Path) -> None:
    # Arrange: the annotation's frequency is of allele B and the first site's is 0.2
    inputs = make_inputs(tmp_path)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--freq"))

    # Assert
    assert result.exit_code == 0, result.output
    first = rows_of(inputs["out"] / "alleleFreqs.txt")[0]
    assert first[2] == "1000"
    assert first[4] == "0.800"
    assert first[10] == f"{2 * 0.2 * 0.8:f}"


def test_run_writes_plink_frequencies_beside_the_plink_files(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    plink = inputs["out"] / "plink"
    frq = (plink / "plink.frq").read_text().splitlines()
    markers = [line.split() for line in (plink / "plink.map").read_text().splitlines()]
    assert frq[0] == "CHR SNP A1 A2 MAF NCHROBS"
    rows = [line.split() for line in frq[1:]]
    assert [(r[0], r[1]) for r in rows] == [(m[0], m[1]) for m in markers]
    assert {(r[2], r[3]) for r in rows} == {("1", "2")}
    assert all(0 <= float(r[4]) <= 1 for r in rows)


def test_plink_frequency_is_one_minus_the_annotation_frequency_of_b(
    tmp_path: Path,
) -> None:
    # Arrange: the first site (chr1:1000) has a frequency of 0.2 for allele B
    inputs = make_inputs(tmp_path)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--binsize", "0"))

    # Assert
    assert result.exit_code == 0, result.output
    first = (inputs["out"] / "plink" / "plink.frq").read_text().splitlines()[1]
    assert float(first.split()[4]) == pytest.approx(0.8)


def test_merlin_only_run_writes_no_plink_frequencies(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path)

    # Act
    result = CliRunner().invoke(app, run_args(inputs, "--prog", "merlin"))

    # Assert
    assert result.exit_code == 0, result.output
    assert not (inputs["out"] / "plink").exists()


needs_plink = pytest.mark.skipif(
    shutil.which("plink") is None or shutil.which("plink2") is None,
    reason="needs plink (1.9) and plink2 on PATH",
)


def first_polymorphic_marker(plink: Path) -> tuple[str, float]:
    """The first autosomal marker with both allele codes in `plink.ped`, and its MAF.

    PLINK names the alleles of a score file by their codes, so a marker needs both.
    """
    lines = (plink / "plink.map").read_text().splitlines()
    markers = [line.split()[1] for line in lines]
    calls = [
        line.split()[6:] for line in (plink / "plink.ped").read_text().splitlines()
    ]
    frq = (plink / "plink.frq").read_text().splitlines()[1:]
    frequencies = {row[1]: float(row[4]) for row in map(str.split, frq)}
    for j, marker in enumerate(markers[:AUTOSOMAL]):
        alleles = {a for person in calls for a in person[2 * j : 2 * j + 2]}
        if {"1", "2"} <= alleles:
            return marker, frequencies[marker]
    raise AssertionError("no polymorphic autosomal marker")


def with_unobserved_person(plink: Path, work: Path) -> Path:
    """Copies of the PLINK files plus one person whose calls are all missing."""
    work.mkdir()
    for name in ("plink.map", "plink.frq"):
        (work / name).write_text((plink / name).read_text())
    lines = (plink / "plink.ped").read_text().splitlines()
    missing = "0 " * (len(lines[0].split()) - 6)
    (work / "plink.ped").write_text("\n".join([*lines, f"F UNSEEN 0 0 2 1 {missing}"]))
    return work


def run_plink(
    tool: str, work: Path, args: list[str]
) -> subprocess.CompletedProcess[str]:
    """Run PLINK in `work`, writing `<tool>.*` outputs there."""
    return subprocess.run(
        [str(shutil.which(tool)), *args, "--out", tool],
        cwd=work,
        capture_output=True,
        text=True,
        check=False,
    )


def last_field(path: Path, person: str) -> float:
    """The last column of the line naming `person`."""
    line = next(row for row in path.read_text().splitlines() if person in row)
    return float(line.split()[-1])


@needs_plink
def test_plink_1_and_2_read_the_frequencies_as_allele_1_frequencies(
    tmp_path: Path,
) -> None:
    # Arrange: a score on allele 2 gives a person with no calls 2 * (1 - MAF)
    inputs = make_inputs(tmp_path)
    ran = CliRunner().invoke(app, run_args(inputs, "--binsize", "0"))
    plink = inputs["out"] / "plink"
    work = with_unobserved_person(plink, tmp_path / "check")
    marker, maf = first_polymorphic_marker(plink)
    (work / "score.txt").write_text(f"{marker} 2 1\n")

    # Act
    one = run_plink(
        "plink",
        work,
        ["--file", "plink", "--read-freq", "plink.frq", "--score", "score.txt", "sum"],
    )
    two = run_plink(
        "plink2",
        work,
        [
            "--pedmap", "plink", "--read-freq", "plink.frq",
            "--score", "score.txt", "cols=+scoresums",
        ],
    )  # fmt: skip

    # Assert
    assert ran.exit_code == 0, ran.output
    assert one.returncode == 0, one.stdout
    assert two.returncode == 0, two.stdout
    assert "Warning" not in one.stdout + two.stdout
    assert last_field(work / "plink.profile", "UNSEEN") == pytest.approx(
        2 * (1 - maf), abs=1e-4
    )
    assert last_field(work / "plink2.sscore", "UNSEEN") == pytest.approx(
        2 * (1 - maf), abs=1e-4
    )
