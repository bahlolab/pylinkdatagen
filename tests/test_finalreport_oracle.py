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
from oracle_support import (
    ILLUMINA_610,
    PROBE_ID_ANNOT,
    SMITH,
    build_probe_id_annotation,
    oracle_run_dir,
    probe_id,
)
from typer.testing import CliRunner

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
    ped: str
    annot: Path = ILLUMINA_610
    """Annotation to read."""
    probe_ids: bool = False
    """Whether the probe IDs differ from the rs names, so r997 prints probe IDs."""
    genotypes_lost: bool = False
    """Whether r997 writes every PLINK genotype as AA (divergence 47)."""


FAMILIES = [
    Family("A", "illumina_famA_610", "A-7", "famA.ped"),
    Family("T", "illumina_famT_610", "T-1", "famT.ped"),
    Family(
        "T_probe_ids",
        "illumina_famT_probe_ids",
        "T-1",
        "famT.ped",
        PROBE_ID_ANNOT,
        probe_ids=True,
        genotypes_lost=True,
    ),
]


@pytest.fixture(scope="module", params=FAMILIES, ids=lambda f: f.name)
def compared(
    request: pytest.FixtureRequest, tmp_path_factory: pytest.TempPathFactory
) -> tuple[Family, Path, Path]:
    family: Family = request.param
    run = oracle_run_dir(family.scenario)
    if family.probe_ids:
        build_probe_id_annotation()
    out = tmp_path_factory.mktemp(family.scenario)

    result = CliRunner().invoke(
        app,
        [
            "run",
            "--ped", str(run / family.ped),
            "--finalreport", f"{SMITH}/{family.typed}",
            "--annot", str(family.annot),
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
    rename = probe_id if family.probe_ids else str
    return {rename(snp) for snp, pair in report.calls.items() if pair == "--"}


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
    family, run, out = compared
    theirs, ours = plink_calls(run / "out_plink"), plink_calls(out / "plink")
    shared = theirs.keys() & ours.keys()
    their_freq = merlin_frequencies(run / "out_merlin")
    our_freq = merlin_frequencies(out / "merlin")

    # Act
    # r997 loses the genotypes when probe IDs differ from rs names (divergence 47).
    index = 0 if family.genotypes_lost else slice(None)
    plink_differs = [m for m in shared if ours[m][index] != theirs[m][index]]
    freq_differs = [
        m for m in their_freq.keys() & our_freq.keys() if their_freq[m] != our_freq[m]
    ]

    # Assert
    assert len(shared) > 0.95 * len(theirs)
    assert plink_differs == []
    assert freq_differs == []
