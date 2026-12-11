"""`linkdatagen run --finalreport` compared with r997-tiebreak `-data i`.

The oracle scenarios are the Smith et al. (2011) families A and T on the Illumina 610
chip (`annotIllumina/annot610.txt`). Each has one typed individual, whose FinalReport
`run` finds by a file-name prefix (the public M-3 file holds the sample ID A-7, so
the whole folder would stop the run on two files for one sample).

Two documented divergences change what r997 selects: markers missing in every sample
are dropped (entry 44) and X pseudoautosomal markers are dropped (entry 17). The
test removes them from r997's ordered table and expects the rest to match exactly.
It then checks that `run` selected nearly the same markers, and that every marker
both programs selected has the same position, frequency and genotype.
"""

from dataclasses import dataclass
from pathlib import Path

import pytest
from oracle_support import ILLUMINA_610, SMITH, oracle_run_dir
from typer.testing import CliRunner

from pylinkdatagen.annot.legacy import convert_legacy
from pylinkdatagen.annot.output import write_legacy_conversion
from pylinkdatagen.chromosomes import pseudoautosomal_regions
from pylinkdatagen.cli import app
from pylinkdatagen.io.genotypes.illumina import read_final_report

pytestmark = pytest.mark.oracle

MIN_SELECTED_OVERLAP = 0.98
"""Share of r997's selected markers that `run` selects too (0.989 in both families)."""
SAME_TABLES = (
    "pedigree.txt",
    "MendelErrors.txt",
    "MendelErrorsPerChromosome.txt",
    "MendelErrorsPerSample.txt",
)
"""r997 tables that `run` writes unchanged."""


@dataclass(frozen=True)
class Family:
    name: str
    scenario: str
    typed: str
    """File-name prefix of the typed individual's FinalReport."""


FAMILIES = [
    Family("A", "illumina_famA_610", "A-7"),
    Family("T", "illumina_famT_610", "T-1"),
]


@pytest.fixture(scope="module", params=FAMILIES, ids=lambda f: f.name)
def compared(
    request: pytest.FixtureRequest, tmp_path_factory: pytest.TempPathFactory
) -> tuple[Family, Path, Path]:
    family: Family = request.param
    run = oracle_run_dir(family.scenario)
    out = tmp_path_factory.mktemp(family.scenario)

    result = CliRunner().invoke(
        app,
        [
            "run",
            "--ped", str(run / f"fam{family.name}.ped"),
            "--finalreport", f"{SMITH}/{family.typed}",
            "--annot", str(ILLUMINA_610),
            "--pop", "CEU",
            "--out", str(out),
            "--sex-check", "off",
        ],
    )  # fmt: skip

    assert result.exit_code == 0, result.output
    return family, run, out


def missing_everywhere(family: Family) -> set[str]:
    """SNPs the family's FinalReport gives only `--` calls."""
    report = read_final_report(Path(f"{SMITH}/{family.typed}.FinalReport.txt"))
    return {snp for snp, pair in report.calls.items() if pair == "--"}


def pseudoautosomal(row: list[str]) -> bool:
    """Whether an `orderedSNPs.txt` row is on X inside a build 37 PAR."""
    chrom, position = row[2], int(row[8])
    return chrom == "X" and any(
        start <= position <= end for start, end in pseudoautosomal_regions("GRCh37")
    )


def table_rows(path: Path) -> list[list[str]]:
    lines = path.read_text().splitlines()[1:]
    return [line.split("\t") for line in lines if "\t" in line]


def test_tables_without_divergent_markers_match(
    compared: tuple[Family, Path, Path],
) -> None:
    # Arrange
    _, run, out = compared

    # Act
    identical = [
        name
        for name in SAME_TABLES
        if (run / "out_tables" / name).read_bytes() == (out / name).read_bytes()
    ]

    # Assert
    assert identical == list(SAME_TABLES)


@pytest.mark.divergence(44)
def test_ordered_markers_match_after_the_documented_divergences(
    compared: tuple[Family, Path, Path],
) -> None:
    # Arrange
    family, run, out = compared
    absent = missing_everywhere(family)
    expected = [
        row
        for row in table_rows(run / "out_tables" / "orderedSNPs.txt")
        if row[1] not in absent and not pseudoautosomal(row)
    ]

    # Act
    actual = table_rows(out / "orderedSNPs.txt")

    # Assert
    assert len(actual) > 500_000
    assert actual == expected


def test_selected_markers_nearly_match(compared: tuple[Family, Path, Path]) -> None:
    # Arrange
    _, run, out = compared
    r997 = set((run / "out_tables" / "selectedSNPs.txt").read_text().split())

    # Act
    ours = set((out / "selectedSNPs.txt").read_text().split())

    # Assert
    assert len(r997 & ours) / len(r997) >= MIN_SELECTED_OVERLAP


def plink_calls(directory: Path) -> dict[str, tuple[str, str]]:
    """Each marker's `plink.map` line and the one individual's alleles there."""
    maps = (directory / "plink.map").read_text().splitlines()
    fields = (directory / "plink.ped").read_text().splitlines()[0].split()[6:]
    pairs = [" ".join(pair) for pair in zip(fields[::2], fields[1::2], strict=True)]
    return {m.split()[1]: (m, p) for m, p in zip(maps, pairs, strict=True)}


def merlin_frequencies(directory: Path) -> dict[str, str]:
    """Each marker's `F` line from the per-chromosome `.freq` files."""
    found: dict[str, str] = {}
    for path in sorted(directory.glob("merlin_[0-9X]*_fam?.freq")):
        lines = path.read_text().splitlines()
        found |= {
            m.removeprefix("M "): f
            for m, f in zip(lines[::2], lines[1::2], strict=True)
        }
    return found


def test_shared_markers_have_the_same_positions_genotypes_and_frequencies(
    compared: tuple[Family, Path, Path],
) -> None:
    # Arrange
    _, run, out = compared
    theirs, ours = plink_calls(run / "out_plink"), plink_calls(out / "plink")
    shared = theirs.keys() & ours.keys()
    their_freq = merlin_frequencies(run / "out_merlin")
    our_freq = merlin_frequencies(out / "merlin")

    # Act
    plink_differs = [m for m in shared if ours[m] != theirs[m]]
    freq_differs = [
        m for m in their_freq.keys() & our_freq.keys() if their_freq[m] != our_freq[m]
    ]

    # Assert
    assert len(shared) > 0.95 * len(theirs)
    assert plink_differs == []
    assert freq_differs == []


SELECTION_DEPENDENT = (
    "orderedSNPs.txt",
    "selectedSNPs.txt",
    "missingMarkers.txt",
    "SNP_SelectedCountPerChromosome.txt",
    "run.json",
)
"""Outputs that may differ between the legacy annotation and its conversion, and why.

- `orderedSNPs.txt` names each SNP's alleles and frequency in the annotation's own
  terms: `T/G` and the frequency of its first allele for the legacy file, the
  Top-strand allele A and the frequency of allele B for the converted one. The cM
  is printed as read, so `70` becomes `70.0`. The other fields match.
- `selectedSNPs.txt`, the average heterozygosity in `SNP_SelectedCountPerChromosome.txt`
  and the last line of `missingMarkers.txt` follow the selection. The converted file
  stores 1 minus the legacy frequency, so a marker's heterozygosity can differ from its
  mirror image's in the last bit. Two markers at the same cM with the same or mirrored
  frequency tie in exact arithmetic, and the last bit then decides which one the greedy
  selection takes (rs12127091 or rs4494114 on family A, chromosome 1). Later bins on
  that chromosome can then differ.
- `run.json` holds the annotation's path and header lines, and floats printed at 17
  digits that differ in the last digit.
"""
SELECTION_FOLDERS = ("merlin", "plink")
"""Folders of the selected markers' files."""


@pytest.fixture(scope="module")
def converted_610(tmp_path_factory: pytest.TempPathFactory) -> Path:
    path = tmp_path_factory.mktemp("annot610") / "annot610.v2.tsv.gz"
    write_legacy_conversion(path, convert_legacy(ILLUMINA_610))
    return path


@pytest.fixture(scope="module")
def converted(
    compared: tuple[Family, Path, Path],
    converted_610: Path,
    tmp_path_factory: pytest.TempPathFactory,
) -> Path:
    family, run, _ = compared
    out = tmp_path_factory.mktemp(f"{family.scenario}_v2")

    result = CliRunner().invoke(
        app,
        [
            "run",
            "--ped", str(run / f"fam{family.name}.ped"),
            "--finalreport", f"{SMITH}/{family.typed}",
            "--annot", str(converted_610),
            "--pop", "CEU",
            "--out", str(out),
            "--sex-check", "off",
        ],
    )  # fmt: skip

    assert result.exit_code == 0, result.output
    return out


def output_files(directory: Path) -> dict[str, Path]:
    return {
        str(p.relative_to(directory)): p
        for p in sorted(directory.rglob("*"))
        if p.is_file()
    }


def test_converted_annotation_gives_the_same_unselected_outputs(
    compared: tuple[Family, Path, Path], converted: Path
) -> None:
    # Arrange
    _, _, legacy_out = compared
    legacy, new = output_files(legacy_out), output_files(converted)
    independent = [
        name
        for name in legacy
        if name not in SELECTION_DEPENDENT
        and name.split("/")[0] not in SELECTION_FOLDERS
    ]

    # Act
    differing = [
        name
        for name in independent
        if legacy[name].read_bytes() != new[name].read_bytes()
    ]

    # Assert
    assert new.keys() == legacy.keys()
    assert "MendelErrors.txt" in independent
    assert differing == []


def test_converted_annotation_gives_the_same_ordered_markers(
    compared: tuple[Family, Path, Path], converted: Path
) -> None:
    # Arrange
    _, _, legacy_out = compared
    same_fields = (0, 1, 2, 7, 8)
    numeric = (4, 6)

    # Act
    theirs = table_rows(legacy_out / "orderedSNPs.txt")
    ours = table_rows(converted / "orderedSNPs.txt")

    # Assert
    assert len(ours) == len(theirs) > 500_000
    assert [[r[i] for i in same_fields] for r in ours] == [
        [r[i] for i in same_fields] for r in theirs
    ]
    assert all(
        all(abs(float(a[i]) - float(b[i])) < 1e-12 for i in numeric)
        for a, b in zip(ours, theirs, strict=True)
    )


def test_converted_annotation_selects_nearly_the_same_markers(
    compared: tuple[Family, Path, Path], converted: Path
) -> None:
    # Arrange
    _, _, legacy_out = compared
    theirs = set((legacy_out / "selectedSNPs.txt").read_text().split())
    counts = "SNP_SelectedCountPerChromosome.txt"

    # Act
    ours = set((converted / "selectedSNPs.txt").read_text().split())

    # Assert
    assert len(theirs & ours) / len(theirs) >= MIN_SELECTED_OVERLAP
    assert [r[:2] for r in table_rows(converted / counts)] == [
        r[:2] for r in table_rows(legacy_out / counts)
    ]


def test_converted_annotation_gives_the_same_calls_and_frequencies(
    compared: tuple[Family, Path, Path], converted: Path
) -> None:
    # Arrange
    _, _, legacy_out = compared
    theirs, ours = plink_calls(legacy_out / "plink"), plink_calls(converted / "plink")
    shared = theirs.keys() & ours.keys()
    their_freq = merlin_frequencies(legacy_out / "merlin")
    our_freq = merlin_frequencies(converted / "merlin")

    # Act
    plink_differs = [m for m in shared if ours[m] != theirs[m]]
    freq_differs = [
        m for m in their_freq.keys() & our_freq.keys() if their_freq[m] != our_freq[m]
    ]

    # Assert
    assert len(shared) > 0.95 * len(theirs)
    assert plink_differs == []
    assert freq_differs == []
