"""Founder allele frequencies (`--freq`, `alleleFreqs.txt`) and `plink.frq`."""

import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from builders import markers_from
from test_run import AUTOSOMAL, X_SITES, make_inputs, run_args
from typer.testing import CliRunner

from pylinkdatagen import founder_freqs
from pylinkdatagen.cli import app
from pylinkdatagen.founder_freqs import (
    HEADER,
    FounderCounts,
    founder_counts,
    write_allele_freqs,
)
from pylinkdatagen.io import pedigree as ped_io
from pylinkdatagen.model import AnnotationFormat, Genotypes, SampleMap
from pylinkdatagen.selection import OrderedMarkers, sort_markers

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


def test_autosomal_founders_add_two_alleles_each() -> None:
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


def test_children_add_no_alleles() -> None:
    # Arrange: both founders are 2 and the child is 0
    calls = [[2, 2, 0]]

    # Act
    counts = counts_for(calls, [False])

    # Assert
    assert counts.allele1.tolist() == [0]
    assert counts.allele2.tolist() == [4]


def test_a_male_adds_one_allele_on_x() -> None:
    # Arrange: P1 is the male founder, P2 the female founder
    calls = [[0, 2, 0], [2, 2, 0]]

    # Act
    counts = counts_for(calls, [True, True])

    # Assert
    assert counts.allele1.tolist() == [1, 0]
    assert counts.allele2.tolist() == [2, 3]


def test_a_het_male_call_on_x_is_ignored() -> None:
    # Arrange: P1 is a het male, P2 is 2
    calls = [[1, 2, 0]]

    # Act
    counts = counts_for(calls, [True])

    # Assert
    assert counts.allele1.tolist() == [0]
    assert counts.hets.tolist() == [0]
    assert counts.allele2.tolist() == [2]


def test_a_missing_male_call_on_x_adds_one_missing_observation() -> None:
    # Arrange: P1 is a male with no call, P2 is a female with no call
    calls = [[-1, -1, 0]]

    # Act
    counts = counts_for(calls, [True])

    # Assert
    assert counts.missing.tolist() == [3]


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


def with_unobserved_person(plink: Path, work: Path) -> Path:
    """Copies of the PLINK files plus one person whose calls are all missing."""
    work.mkdir()
    for name in ("plink.map", "plink.frq"):
        (work / name).write_text((plink / name).read_text())
    lines = (plink / "plink.ped").read_text().splitlines()
    missing = "0 " * (len(lines[0].split()) - 6)
    (work / "plink.ped").write_text("\n".join([*lines, f"F UNSEEN 0 0 2 1 {missing}"]))
    return work


def autosomal_markers(plink: Path) -> list[str]:
    """The markers of `plink.map` that are not on X."""
    rows = [line.split() for line in (plink / "plink.map").read_text().splitlines()]
    return [row[1] for row in rows if row[0] != "23"]


def monomorphic_markers(plink: Path) -> int:
    """How many markers of `plink.ped` show fewer than two alleles in the family."""
    rows = [line.split()[6:] for line in (plink / "plink.ped").read_text().splitlines()]
    sites = np.array(rows).reshape(len(rows), -1, 2).transpose(1, 0, 2)
    return sum(len({a for a in site.ravel() if a != "0"}) < 2 for site in sites)


def expected_unobserved_score(plink: Path) -> float:
    """The sum over autosomal markers of 2 * (1 - MAF), a no-call person's score."""
    frq = (plink / "plink.frq").read_text().splitlines()[1:]
    maf = {row[1]: float(row[4]) for row in map(str.split, frq)}
    return sum(2 * (1 - maf[marker]) for marker in autosomal_markers(plink))


class Plink:
    """A PLINK program run in one directory, with everything each run said."""

    def __init__(self, tool: str, work: Path) -> None:
        self.tool = str(shutil.which(tool))
        self.work = work
        self.said: dict[str, str] = {}

    def run(self, out: str, *args: str) -> int:
        """Run with `--out out`; return the exit code and keep the messages."""
        done = subprocess.run(
            [self.tool, *args, "--out", out],
            cwd=self.work,
            capture_output=True,
            text=True,
            check=False,
        )
        log = self.work / f"{out}.log"
        written = log.read_text() if log.exists() else ""
        self.said[out] = done.stdout + done.stderr + written
        return done.returncode


def last_field(path: Path, person: str) -> float:
    """The last column of the line naming `person`."""
    line = next(row for row in path.read_text().splitlines() if person in row)
    return float(line.split()[-1])


@pytest.fixture
def unobserved(tmp_path: Path) -> Path:
    """PLINK files of a run whose family has monomorphic markers, plus a no-call person.

    The score file asks for allele 2 at every autosomal marker.
    """
    inputs = make_inputs(tmp_path)
    ran = CliRunner().invoke(app, run_args(inputs, "--binsize", "0"))
    assert ran.exit_code == 0, ran.output
    plink = inputs["out"] / "plink"
    work = with_unobserved_person(plink, tmp_path / "check")
    markers = autosomal_markers(plink)
    (work / "score.txt").write_text("".join(f"{m} 2 1\n" for m in markers))
    return work


def test_the_plink_files_have_markers_with_one_allele(unobserved: Path) -> None:
    # Arrange: plink2 sets the missing allele code of such markers when it reads .ped

    # Act
    count = monomorphic_markers(unobserved)

    # Assert
    assert count > 0


@needs_plink
def test_plink_1_reads_the_frequency_of_every_marker(unobserved: Path) -> None:
    # Arrange: a score on allele 2 gives a person with no calls 2 * (1 - MAF)
    plink = Plink("plink", unobserved)

    # Act
    code = plink.run(
        "one",
        *("--file", "plink", "--read-freq", "plink.frq"),
        *("--score", "score.txt", "sum"),
    )

    # Assert
    assert code == 0, plink.said["one"]
    assert "Warning" not in plink.said["one"]
    assert last_field(unobserved / "one.profile", "UNSEEN") == pytest.approx(
        expected_unobserved_score(unobserved), abs=1e-2
    )


@needs_plink
def test_plink_2_reads_the_frequency_of_every_marker_after_setting_the_alleles(
    unobserved: Path,
) -> None:
    # Arrange: the documented recipe. Step 1 gives every marker both allele codes,
    # which plink2 leaves unset where the family shows one allele.
    plink = Plink("plink2", unobserved)
    step_1 = plink.run(
        "alleles",
        *("--pedmap", "plink", "--make-pgen"),
        *("--ref-allele", "force", "plink.frq", "3", "2"),
        *("--alt1-allele", "force", "plink.frq", "4", "2"),
    )

    # Act
    step_2 = plink.run(
        "two",
        *("--pfile", "alleles", "--read-freq", "plink.frq"),
        *("--score", "score.txt", "cols=+scoresums"),
    )

    # Assert
    assert step_1 == 0, plink.said["alleles"]
    assert step_2 == 0, plink.said["two"]
    assert "skipped" not in plink.said["two"]
    assert "mismatch" not in plink.said["two"]
    assert "Warning" not in plink.said["two"]
    assert last_field(unobserved / "two.sscore", "UNSEEN") == pytest.approx(
        expected_unobserved_score(unobserved), abs=1e-2
    )


@needs_plink
def test_plink_2_skips_markers_with_one_allele_when_reading_the_ped_directly(
    unobserved: Path,
) -> None:
    # Arrange: why the recipe has two steps; reading .ped sets the allele codes
    # only where the family shows both alleles.
    plink = Plink("plink2", unobserved)

    # Act
    code = plink.run(
        "direct",
        *("--pedmap", "plink", "--read-freq", "plink.frq"),
        *("--score", "score.txt", "cols=+scoresums"),
    )
    # Assert
    assert code == 0, plink.said["direct"]
    assert "mismatching allele" in plink.said["direct"]


def legacy_ordered() -> OrderedMarkers:
    """Three legacy Illumina markers whose probe IDs differ from their rs names."""
    pos = [1000, 2000, 3000]
    columns = {
        "id": ["rs1", "rs2", "rs3"],
        "rsid": ["probe1", "probe2", "probe3"],
        "chrom": ["1", "1", "X"],
        "pos": pos,
        "cm": [0.5, 1.0, 2.0],
        "pos_text": [str(p) for p in pos],
        "cm_text": ["0.5", "1", "2"],
        "snp_type": ["[A/G]"] * 3,
        "ALL": [0.25, 0.5, 0.75],
        "ALL_text": ["0.25", "0.5", "0.75"],
    }
    markers = markers_from(columns, AnnotationFormat.ILLUMINA_LEGACY, "A")
    return sort_markers(markers)


@pytest.mark.divergence(48)
def test_allele_freqs_name_legacy_markers_by_rs_name_with_founder_counts(
    tmp_path: Path,
) -> None:
    # Arrange: r997 prints the probe ID and finds no counts; the port prints the rs
    # name and the counts of the two genotyped founders (P1 male, P2 female)
    ordered = legacy_ordered()
    counts = counts_for([[0, 1, 1], [2, 2, 0], [0, 2, 0]], [False, False, True])

    # Act
    write_allele_freqs(tmp_path / "a.txt", ordered, counts, "ALL")

    # Assert
    rows = rows_of(tmp_path / "a.txt")
    assert [r[1] for r in rows] == ["rs1", "rs2", "rs3"]
    assert [r[6:10] for r in rows] == [
        ["3", "1", "1", "0"],
        ["0", "0", "4", "0"],
        ["1", "0", "2", "0"],
    ]
    assert [r[5] for r in rows] == ["0.7500", "0.0000", "0.3333"]


def test_allele_freqs_lines_do_not_depend_on_the_chunk_size(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    ordered = legacy_ordered()
    counts = counts_for([[0, 1, 1], [2, 2, 0], [0, 2, 0]], [False, False, True])
    write_allele_freqs(tmp_path / "whole.txt", ordered, counts, "ALL")

    # Act
    monkeypatch.setattr(founder_freqs, "CHUNK", 1)
    write_allele_freqs(tmp_path / "chunks.txt", ordered, counts, "ALL")

    # Assert
    assert (tmp_path / "chunks.txt").read_bytes() == (
        tmp_path / "whole.txt"
    ).read_bytes()


def test_run_json_records_whether_freq_was_given(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path)

    # Act
    first = CliRunner().invoke(app, run_args(inputs))
    plain = json.loads((inputs["out"] / "run.json").read_text())
    second = CliRunner().invoke(app, run_args(inputs, "--freq"))
    asked = json.loads((inputs["out"] / "run.json").read_text())

    # Assert
    assert first.exit_code == 0, first.output
    assert second.exit_code == 0, second.output
    assert plain["founder_frequencies"] is False
    assert asked["founder_frequencies"] is True
