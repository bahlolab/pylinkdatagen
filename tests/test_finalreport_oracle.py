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

import json
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import pytest
from oracle_support import (
    ILLUMINA_610,
    PROBE_ID_ANNOT,
    SMITH,
    oracle_run_dir,
    r997_bytes,
    r997_text,
)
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


READ_RS_NAMES = "illumina_famT_610"
"""The run that reads the same FinalReports with annotation names equal to rs names."""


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
    return {snp for snp, pair in report.calls.items() if pair == "--"}


def pseudoautosomal(row: list[str]) -> bool:
    """Whether an `orderedSNPs.txt` row is on X inside a build 37 PAR."""
    chrom, position = row[2], int(row[8])
    return chrom == "X" and any(
        start <= position <= end for start, end in pseudoautosomal_regions("GRCh37")
    )


def port_text(path: Path) -> str:
    """A port output's text, with line endings kept."""
    return path.read_bytes().decode()


def table_rows(path: Path, read: Callable[[Path], str]) -> list[list[str]]:
    lines = read(path).splitlines()[1:]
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
        if r997_bytes(run / "out_tables" / name) == (out / name).read_bytes()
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
        for row in table_rows(run / "out_tables" / "orderedSNPs.txt", r997_text)
        if row[1] not in absent and not pseudoautosomal(row)
    ]

    # Act
    actual = table_rows(out / "orderedSNPs.txt", port_text)

    # Assert
    assert len(actual) > 500_000
    assert actual == expected


def test_selected_markers_nearly_match(compared: tuple[Family, Path, Path]) -> None:
    # Arrange
    _, run, out = compared
    r997 = set(r997_text(run / "out_tables" / "selectedSNPs.txt").split())

    # Act
    ours = set(port_text(out / "selectedSNPs.txt").split())

    # Assert
    assert len(r997 & ours) / len(r997) >= MIN_SELECTED_OVERLAP


def plink_calls(
    directory: Path, read: Callable[[Path], str]
) -> dict[str, tuple[str, str]]:
    """Each marker's `plink.map` line and the one individual's alleles there."""
    maps = read(directory / "plink.map").splitlines()
    fields = port_text(directory / "plink.ped").splitlines()[0].split()[6:]
    pairs = [" ".join(pair) for pair in zip(fields[::2], fields[1::2], strict=True)]
    return {m.split()[1]: (m, p) for m, p in zip(maps, pairs, strict=True)}


def merlin_frequencies(directory: Path, read: Callable[[Path], str]) -> dict[str, str]:
    """Each marker's `F` line from the per-chromosome `.freq` files."""
    found: dict[str, str] = {}
    for path in sorted(directory.glob("merlin_[0-9X]*_fam?.freq")):
        lines = read(path).splitlines()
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
    theirs = plink_calls(run / "out_plink", r997_text)
    ours = plink_calls(out / "plink", port_text)
    shared = theirs.keys() & ours.keys()
    their_freq = merlin_frequencies(run / "out_merlin", r997_text)
    our_freq = merlin_frequencies(out / "merlin", port_text)

    # Act
    # r997 loses the genotypes when probe IDs differ from rs names (divergence 47), so
    # the port's genotypes are compared with those of the run that reads the rs names.
    if family.genotypes_lost:
        reference = plink_calls(oracle_run_dir(READ_RS_NAMES) / "out_plink", r997_text)
        shared_with_reference = ours.keys() & reference.keys()
        genotypes_differ = [
            m for m in shared_with_reference if ours[m][1] != reference[m][1]
        ]
    else:
        shared_with_reference, genotypes_differ = shared, []
    index = 0 if family.genotypes_lost else slice(None)
    plink_differs = [m for m in shared if ours[m][index] != theirs[m][index]]
    freq_differs = [
        m for m in their_freq.keys() & our_freq.keys() if their_freq[m] != our_freq[m]
    ]

    # Assert
    assert len(shared) > 0.95 * len(theirs)
    assert len(shared_with_reference) > 0.9 * len(ours)
    assert genotypes_differ == []
    assert plink_differs == []
    assert freq_differs == []


DIFFERING_FILES = ("orderedSNPs.txt", "run.json")
"""The only outputs that may differ between the legacy annotation and its conversion.

- `orderedSNPs.txt` differs in three columns. The allele column holds `T/G`, the source
  SNP_type, for the legacy file, and the Top-strand allele A for the converted one,
  which does not keep SNP_type. The cM and frequency texts are printed as stored: `70`
  becomes `70.0`, and `0.960` becomes `0.96` because the conversion does not keep
  trailing zeros. Their values must be equal. Its other columns must match.
- `run.json` records the annotation's path and header lines (`annotation`). Every
  other key must match.

All other files, among them `selectedSNPs.txt`, the MERLIN and PLINK files,
`SNP_SelectedCountPerChromosome.txt` and `missingMarkers.txt`, must be byte for byte
the same. The converted file stores the complement of each frequency as text, and the
run takes it back exactly from that text, so heterozygosity has the same last bit and
the selection breaks ties as it does for the legacy file.
"""


@pytest.fixture(scope="module")
def converted_annot(
    compared: tuple[Family, Path, Path], tmp_path_factory: pytest.TempPathFactory
) -> Path:
    """The family's legacy annotation, converted (the probe ID one for its family)."""
    family, _, _ = compared
    path = tmp_path_factory.mktemp("annot610") / "annot610.v2.tsv.gz"
    write_legacy_conversion(path, convert_legacy(family.annot))
    return path


@pytest.fixture(scope="module")
def converted(
    compared: tuple[Family, Path, Path],
    converted_annot: Path,
    tmp_path_factory: pytest.TempPathFactory,
) -> Path:
    family, run, _ = compared
    out = tmp_path_factory.mktemp(f"{family.scenario}_v2")

    result = CliRunner().invoke(
        app,
        [
            "run",
            "--ped", str(run / family.ped),
            "--finalreport", f"{SMITH}/{family.typed}",
            "--annot", str(converted_annot),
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


def test_converted_annotation_gives_the_same_outputs(
    compared: tuple[Family, Path, Path], converted: Path
) -> None:
    # Arrange
    _, _, legacy_out = compared
    legacy, new = output_files(legacy_out), output_files(converted)
    independent = [name for name in legacy if name not in DIFFERING_FILES]

    # Act
    differing = [
        name
        for name in independent
        if legacy[name].read_bytes() != new[name].read_bytes()
    ]

    # Assert
    assert new.keys() == legacy.keys()
    assert "selectedSNPs.txt" in independent
    assert any(name.startswith("merlin/") for name in independent)
    assert any(name.startswith("plink/") for name in independent)
    assert differing == []


def test_converted_annotation_gives_the_same_run_json_but_for_the_annotation(
    compared: tuple[Family, Path, Path], converted: Path
) -> None:
    # Arrange
    _, _, legacy_out = compared

    # Act
    theirs = json.loads((legacy_out / "run.json").read_text())
    ours = json.loads((converted / "run.json").read_text())

    # Assert
    assert theirs.pop("annotation")["build"] == ours.pop("annotation")["build"]
    assert ours == theirs


def test_converted_annotation_gives_the_same_ordered_markers(
    compared: tuple[Family, Path, Path], converted: Path
) -> None:
    # Arrange
    _, _, legacy_out = compared
    same_fields = (0, 1, 2, 6, 7, 8)
    numbers = (4, 5)

    # Act
    theirs = table_rows(legacy_out / "orderedSNPs.txt", port_text)
    ours = table_rows(converted / "orderedSNPs.txt", port_text)

    # Assert
    assert len(ours) == len(theirs) > 500_000
    assert [[r[i] for i in same_fields] for r in ours] == [
        [r[i] for i in same_fields] for r in theirs
    ]
    assert all(
        all(float(a[i]) == float(b[i]) for i in numbers)
        for a, b in zip(ours, theirs, strict=True)
    )
