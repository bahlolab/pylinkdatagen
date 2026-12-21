"""`linkdatagen run --finalreport` compared with r997-tiebreak `-data i`.

The oracle scenarios are the Smith et al. (2011) families A and T on the Illumina 610
chip (`annotIllumina/annot610.txt`). Each has one typed individual, whose FinalReport
`run` finds by a file-name prefix (the public M-3 file holds the sample ID A-7, so
the whole folder would stop the run on two files for one sample).

Two documented divergences change which markers are binned: markers missing in every
sample are dropped (entry 44) and X pseudoautosomal markers are dropped (entry 17).
Two kinds of scenario deal with them.

- The first kind gives r997 the whole annotation. The test removes the two groups of
  markers from r997's ordered table and expects the rest to match line by line, and
  that every marker both programs selected has the same position, frequency and
  genotype.
- The `_exact` scenarios give r997 an annotation from which `exact_annot.pl` has
  removed those markers, so both programs bin the same markers. Every output file is
  then compared byte for byte, apart from the differences of entries 4, 45, 47 and 49.
"""

import json
from bisect import bisect_right
from collections.abc import Callable
from dataclasses import dataclass
from functools import partial
from pathlib import Path

import pytest
from oracle_support import (
    ILLUMINA_610,
    PROBE_ID_ANNOT,
    RUNS,
    SMITH,
    called_markers,
    oracle_run_dir,
    r997_bytes,
    r997_text,
)
from typer.testing import CliRunner

from pylinkdatagen.annot.legacy import convert_legacy
from pylinkdatagen.annot.output import write_legacy_conversion
from pylinkdatagen.cli import app
from pylinkdatagen.io.annotation import dedupe_last, filter_annotation, read_annotation
from pylinkdatagen.run import pipeline
from pylinkdatagen.selection import select_markers
from pylinkdatagen.writers.merlin import (
    dat_halves,
    is_genome_script,
    r997_readme,
    script_difference,
    script_stem,
)

pytestmark = pytest.mark.oracle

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
    exact: str = ""
    """The `_exact` scenario whose annotation has the markers `run` bins (the whole
    annotation minus those of entries 44 and 17), as `exact_annot.pl` derives them."""
    min_maf: float | None = None
    """The `--min-maf` that `args` give, which `run.json` records."""
    max_maf: float | None = None
    """The `--max-maf` that `args` give, which `run.json` records."""
    args: tuple[str, ...] = ()
    """Further options of `linkdatagen run`, such as the r997 options of the scenario."""
    calls: str = ""
    """Folder of the oracle run that holds the FinalReports, instead of the public data."""


FAMILIES = [
    Family(
        "A", "illumina_famA_610", "A-7", "famA.ped", exact="illumina_famA_610_exact"
    ),
    Family(
        "T", "illumina_famT_610", "T-1", "famT.ped", exact="illumina_famT_610_exact"
    ),
    Family(
        "T_probe_ids",
        "illumina_famT_probe_ids",
        "T-1",
        "famT.ped",
        PROBE_ID_ANNOT,
        probe_ids=True,
        genotypes_lost=True,
        exact="illumina_famT_probe_ids_exact",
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


def only_r997_bins(family: Family) -> set[str]:
    """The `rs_name` of each marker in the whole annotation that r997 bins and `run`
    does not: those that no pedigree sample has a recodable call at, those with an
    insertion or deletion row, and the X pseudoautosomal ones (entries 44 and 17).

    `exact_annot.pl` derives them in the `_exact` scenario, so this is what the
    oracle container computed from the FinalReports, not what the port computes.
    """
    whole = {line.split("\t")[1] for line in family.annot.read_text().splitlines()[1:]}
    kept = {
        line.split("\t")[1]
        for line in checked_exact_annotation(family.exact).read_text().splitlines()[1:]
    }
    return whole - kept


def checked_exact_annotation(scenario: str) -> Path:
    """The annotation of an `_exact` run, once its manifest says the scenario worked
    and the annotation has markers."""
    manifest = json.loads((oracle_run_dir(scenario) / "manifest.json").read_text())
    assert manifest["ok"], f"oracle scenario {scenario} failed; rerun scripts/oracle.py"
    path = exact_annotation(scenario)
    markers = path.read_text().splitlines()[1:] if path.exists() else []
    assert markers, f"the annotation of oracle scenario {scenario} has no markers"
    return path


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
    removed = only_r997_bins(family)
    expected = [
        row
        for row in table_rows(run / "out_tables" / "orderedSNPs.txt", r997_text)
        if row[1] not in removed
    ]

    # Act
    actual = table_rows(out / "orderedSNPs.txt", port_text)

    # Assert
    assert len(actual) > 500_000
    assert actual == expected


MIN_SELECTED_OVERLAP = 0.98
"""Share of r997's selected markers that `run` selects too on the whole annotation
(0.989 in both families)."""
MIN_EXACT_SHARE = 0.75
"""Share of r997's selected markers in bins that must agree exactly (0.80 in family A,
0.90 in family T and in T with probe IDs)."""


def bin_edges(top: float, binsize: float) -> list[float]:
    """Upper edges of a chromosome's bins up to `top` cM, summed as the walk sums them."""
    edges, upper = [], binsize
    while not edges or edges[-1] <= top:
        edges.append(upper)
        upper += binsize
    return edges


def choices_by_bin(
    selected: set[str],
    chrom_of: dict[str, str],
    cm_of: dict[str, float],
    edges_of: dict[str, list[float]],
) -> dict[str, dict[int, str]]:
    """Each chromosome's selected marker by bin (a bin holds markers below its edge)."""
    found: dict[str, dict[int, str]] = {}
    for marker in selected:
        chrom = chrom_of[marker]
        found.setdefault(chrom, {})[bisect_right(edges_of[chrom], cm_of[marker])] = (
            marker
        )
    return found


@pytest.mark.divergence(4)
@pytest.mark.divergence(44)
def test_selected_markers_differ_only_where_the_documented_divergences_reach(
    compared: tuple[Family, Path, Path],
) -> None:
    """A bin's choice depends only on its markers and the last marker chosen before it.

    Both programs fix the bin edges at multiples of the bin size from 0 cM, so a marker
    that only r997 bins changes the choice in its own bin alone. A later bin can then
    differ only if the previous choice differs, which moves the minimum distance
    from it. So walking each chromosome's bins in order, a bin must agree unless it
    holds a removed marker, or the last marker chosen before it differs between the
    programs, or it is within two bins of the chromosome's last marker (entry 4).
    """
    # Arrange
    family, run, out = compared
    rows = table_rows(run / "out_tables" / "orderedSNPs.txt", r997_text)
    removed = only_r997_bins(family)
    binsize = json.loads((out / "run.json").read_text())["binsize"]
    chrom_of = {row[1]: row[0] for row in rows}
    cm_of = {row[1]: float(row[4]) for row in rows}
    top: dict[str, float] = {}
    for marker, chrom in chrom_of.items():
        top[chrom] = max(top.get(chrom, 0.0), cm_of[marker])
    edges_of = {chrom: bin_edges(cm, binsize) for chrom, cm in top.items()}
    removed_bins: dict[str, set[int]] = {chrom: set() for chrom in top}
    for row in rows:
        if row[1] in removed:
            edges = edges_of[row[0]]
            removed_bins[row[0]].add(bisect_right(edges, float(row[4])))
    theirs = set(r997_text(run / "out_tables" / "selectedSNPs.txt").split())
    ours = set(port_text(out / "selectedSNPs.txt").split())

    # Act
    r997_choice = choices_by_bin(theirs, chrom_of, cm_of, edges_of)
    port_choice = choices_by_bin(ours, chrom_of, cm_of, edges_of)
    unexplained: list[str] = []
    agreeing: set[str] = set()
    for chrom, edges in edges_of.items():
        end = bisect_right(edges, top[chrom] - 2 * binsize)
        before_theirs = before_ours = None
        for index in range(len(edges)):
            t, o = (
                r997_choice.get(chrom, {}).get(index),
                port_choice.get(chrom, {}).get(index),
            )
            reachable = (
                index in removed_bins[chrom]
                or before_theirs != before_ours
                or index >= end
            )
            if not reachable and t != o:
                unexplained += [m for m in (t, o) if m is not None]
            elif not reachable and t is not None:
                agreeing.add(t)
            before_theirs, before_ours = t or before_theirs, o or before_ours

    # Assert
    assert len(theirs & ours) / len(theirs) >= MIN_SELECTED_OVERLAP
    assert unexplained == []
    assert len(agreeing) >= MIN_EXACT_SHARE * len(theirs)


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


# --- Exact parity on annotations without the markers of entries 44 and 17 -----------


def exact_annotation(scenario: str) -> Path:
    """The annotation r997 read in an `_exact` scenario, from the cached oracle run."""
    return RUNS / scenario / "annot" / "annot610.txt"


EXACT_FAMILIES = [
    Family(
        "A_exact",
        "illumina_famA_610_exact",
        "A-7",
        "famA.ped",
        exact_annotation("illumina_famA_610_exact"),
    ),
    Family(
        "T_exact",
        "illumina_famT_610_exact",
        "T-1",
        "famT.ped",
        exact_annotation("illumina_famT_610_exact"),
    ),
    Family(
        "T_probe_ids_exact",
        "illumina_famT_probe_ids_exact",
        "T-1",
        "famT.ped",
        exact_annotation("illumina_famT_probe_ids_exact"),
        probe_ids=True,
        genotypes_lost=True,
    ),
]
RANDOM_SNP_FAMILIES = [
    Family(
        "T_randomsnp_exact",
        "illumina_famT_610_randomsnp_exact",
        "T-1",
        "famT.ped",
        exact_annotation("illumina_famT_610_randomsnp_exact"),
        args=("--random-snp", "--seed", "7"),
    ),
]
"""A run with `-randomSNP -seed 7`, replayed with `--random-snp --seed 7`."""
PROBE_ID_EXACT = [f for f in EXACT_FAMILIES if f.genotypes_lost]
MAF_FAMILIES = [
    Family(
        "T_minmaf_exact",
        "illumina_famT_610_minmaf_exact",
        "T-1",
        "famT.ped",
        exact_annotation("illumina_famT_610_minmaf_exact"),
        min_maf=0.25,
        args=("--min-maf", "0.25"),
    ),
    Family(
        "T_maf_range_exact",
        "illumina_famT_610_maf_range_exact",
        "T-1",
        "famT.ped",
        exact_annotation("illumina_famT_610_maf_range_exact"),
        min_maf=0.1,
        max_maf=0.4,
        args=("--min-maf", "0.1", "--max-maf", "0.4"),
    ),
    Family(
        "T_maf_boundary_exact",
        "illumina_famT_610_maf_boundary_exact",
        "T-1",
        "famT.ped",
        exact_annotation("illumina_famT_610_maf_boundary_exact"),
        min_maf=0.07,
        max_maf=0.33,
        args=("--min-maf", "0.07", "--max-maf", "0.33"),
    ),
]
"""Runs with `-minMAF` and `-maxMAF`, each on the annotation its own scenario wrote."""
COMMON_SNPS_FAMILIES = [
    Family(
        "T_removeais_exact",
        "illumina_famT_610_removeais_exact",
        "T-1",
        "famT.ped",
        exact_annotation("illumina_famT_610_removeais_exact"),
        args=("--common-snps",),
        calls="calls",
    ),
]
"""Two FinalReports with different SNPs, read with `-removeAIS` and `--common-snps`.

The scenario writes the report of individual 9 as a copy of T-1's, and trims T-1's to
98% of its SNPs. r997 reads 9 first and T-1 last and removes only the SNPs absent from the last report
it read (entry 30), so both programs keep the SNPs of T-1, which are 98% of the markers.
"""
READ_RS_NAMES_EXACT = "illumina_famT_610_exact"
"""The `_exact` run that reads annotation names equal to rs names."""
R997_ONLY = ("chrMT_SNPs.txt", "chrX_SNPs.txt", "chrY_SNPs.txt")
"""Tables r997 writes and `run` does not (entry 49)."""
PORT_ONLY = (
    "chrX_HetRatioPerSample.txt",
    "plink/plink.frq",
    "populationFit.txt",
    "relatedness.txt",
    "run.json",
)
"""Outputs of `run` that r997 has no counterpart of."""
ENTRY_49_FILES = ("MendelErrorsPerSNP.txt", "chrY_CallRatePerSample.txt")
"""Tables that count or list Y markers, which `run` leaves out."""
ENTRY_45_FILES = ("genotypeCallRateHomHetMiss.txt",)
ENTRY_50_FILES = ("selectedSNPs.txt",)
SELECTION_FREE = (
    "pedigree.txt",
    "MendelErrors.txt",
    "MendelErrorsPerChromosome.txt",
    "MendelErrorsPerSample.txt",
    "orderedSNPs.txt",
    "SNP_TotalCountPerChromosome.txt",
    "chrX_HetRatePerSample.txt",
)
"""Tables that do not depend on which marker a bin selects."""


@dataclass(frozen=True)
class ExactRuns:
    """The port's outputs on an `_exact` scenario's annotation."""

    run: Path
    """The cached r997-tiebreak run."""
    default: Path
    """The port as it is."""
    r997_bins: Path
    """The port with r997's rule for the last marker of a chromosome (entry 4)."""


def invoke_run(family: Family, run: Path, out: Path) -> None:
    reports = f"{run / family.calls}/" if family.calls else f"{SMITH}/{family.typed}"
    result = CliRunner().invoke(
        app,
        [
            "run",
            "--ped", str(run / family.ped),
            "--finalreport", reports,
            "--annot", str(family.annot),
            "--pop", "CEU",
            "--out", str(out),
            "--sex-check", "off",
            *family.args,
        ],
    )  # fmt: skip
    assert result.exit_code == 0, result.output


@pytest.fixture(scope="module")
def exact_runs(
    tmp_path_factory: pytest.TempPathFactory,
) -> Callable[[Family], ExactRuns]:
    """Run the port on each `_exact` family once, as it is and with r997's last bin."""
    cache: dict[str, ExactRuns] = {}

    def runs(family: Family) -> ExactRuns:
        if family.name not in cache:
            checked_exact_annotation(family.scenario)
            run = oracle_run_dir(family.scenario)
            default = tmp_path_factory.mktemp(f"{family.name}_default")
            invoke_run(family, run, default)
            r997_bins = tmp_path_factory.mktemp(f"{family.name}_r997_bins")
            with pytest.MonkeyPatch.context() as patch:
                patch.setattr(
                    pipeline,
                    "select_markers",
                    partial(select_markers, last_marker_alone=True),
                )
                invoke_run(family, run, r997_bins)
            cache[family.name] = ExactRuns(run, default, r997_bins)
        return cache[family.name]

    return runs


def r997_outputs(run: Path) -> dict[str, Path]:
    """Every r997 output of a run, named by the port's path to the same output."""
    found: dict[str, Path] = {}
    for folder, prefix in (
        ("out_tables", ""),
        ("out_plink", "plink/"),
        ("out_merlin", "merlin/"),
    ):
        base = run / folder
        for path in sorted(base.rglob("*")):
            if path.is_file():
                found[prefix + path.relative_to(base).as_posix()] = path
    return found


def scripted_names(theirs: dict[str, Path], ours: dict[str, Path]) -> list[str]:
    """The MERLIN scripts and READMEs both programs wrote (divergence 61)."""
    return [n for n in theirs if n in ours and n.endswith((".in", "README.txt"))]


def differing_scripts(
    names: list[str], theirs: dict[str, Path], ours: dict[str, Path]
) -> list[str]:
    """Scripts whose check or analysis lines, or READMEs, differ from r997's.

    The scripts differ from r997's only in how they keep pedwipe's files apart, so
    the check and `mv` lines are compared after undoing that, and the analysis lines as
    they are. A README differs only in its advice on running the scripts.
    """
    differing = []
    for name in names:
        before, after = r997_text(theirs[name]), ours[name].read_text()
        if name.endswith("README.txt"):
            same = r997_readme(after) == before
        else:
            stem = script_stem(name)
            halves = (
                dat_halves(ours[name].parent, stem) if is_genome_script(name) else None
            )
            same = script_difference(before, after, halves, stem) is None
        if not same:
            differing.append(name)
    return differing


def exempt_from_bytes(family: Family, name: str) -> bool:
    """Whether an output is checked by its own test: entries 45, 47, 49, 50 and 61."""
    if name in ENTRY_45_FILES + ENTRY_49_FILES + ENTRY_50_FILES:
        return True
    if name.endswith((".in", "README.txt")):  # checked by differing_scripts
        return True
    return family.genotypes_lost and name.endswith(".ped")


def chromosomes_by_marker(
    directory: Path, read: Callable[[Path], str]
) -> dict[str, str]:
    """Each ordered marker's chromosome, from `orderedSNPs.txt`."""
    rows = table_rows(directory / "orderedSNPs.txt", read)
    return {row[1]: row[0] for row in rows}


@pytest.mark.parametrize(
    "family", EXACT_FAMILIES + RANDOM_SNP_FAMILIES, ids=lambda f: f.name
)
@pytest.mark.divergence(49)
def test_exact_runs_write_the_r997_files_but_the_x_y_and_mt_tables(
    family: Family, exact_runs: Callable[[Family], ExactRuns]
) -> None:
    # Arrange
    runs = exact_runs(family)
    theirs = r997_outputs(runs.run).keys()

    # Act
    ours = output_files(runs.r997_bins).keys()

    # Assert
    assert ours - theirs == set(PORT_ONLY)
    assert theirs - ours == set(R997_ONLY)


@pytest.mark.parametrize(
    "family", EXACT_FAMILIES + RANDOM_SNP_FAMILIES, ids=lambda f: f.name
)
@pytest.mark.divergence(4)
@pytest.mark.divergence(44)
def test_exact_runs_match_r997_byte_for_byte_with_its_last_bin_rule(
    family: Family, exact_runs: Callable[[Family], ExactRuns]
) -> None:
    # Arrange
    runs = exact_runs(family)
    theirs = r997_outputs(runs.run)
    ours = output_files(runs.r997_bins)
    names = [n for n in theirs if n in ours and not exempt_from_bytes(family, n)]

    # Act
    differing = [n for n in names if r997_bytes(theirs[n]) != ours[n].read_bytes()]
    scripts = scripted_names(theirs, ours)
    script_differences = differing_scripts(scripts, theirs, ours)

    # Assert
    assert len(names) + len(scripts) > 100
    assert {
        "missingMarkers.txt",
        "SNP_SelectedCountPerChromosome.txt",
        "plink/plink.map",
    } <= set(names)
    assert differing == []
    assert script_differences == []


@pytest.mark.parametrize(
    "family", EXACT_FAMILIES + RANDOM_SNP_FAMILIES, ids=lambda f: f.name
)
@pytest.mark.divergence(4)
@pytest.mark.divergence(50)
def test_exact_runs_select_exactly_the_markers_r997_selects_with_its_last_bin_rule(
    family: Family, exact_runs: Callable[[Family], ExactRuns]
) -> None:
    # Arrange
    runs = exact_runs(family)
    theirs = r997_text(runs.run / "out_tables" / "selectedSNPs.txt").splitlines()

    # Act
    ours = port_text(runs.r997_bins / "selectedSNPs.txt").splitlines()

    ordered = [
        row[1] for row in table_rows(runs.r997_bins / "orderedSNPs.txt", port_text)
    ]
    selected = set(ours)
    in_selection_order = [m for m in ordered if m in selected]

    # Assert
    assert len(theirs) > 10_000
    assert len(selected) == len(ours)
    assert sorted(ours) == sorted(theirs)
    assert ours == in_selection_order


@pytest.mark.parametrize("family", EXACT_FAMILIES, ids=lambda f: f.name)
@pytest.mark.divergence(4)
def test_exact_runs_select_the_markers_r997_selects_but_at_a_chromosome_end(
    family: Family, exact_runs: Callable[[Family], ExactRuns]
) -> None:
    # Arrange
    runs = exact_runs(family)
    theirs = set(r997_text(runs.run / "out_tables" / "selectedSNPs.txt").split())
    rows = table_rows(runs.default / "orderedSNPs.txt", port_text)
    chrom_of = {row[1]: row[0] for row in rows}
    cm_of = {row[1]: float(row[4]) for row in rows}
    last_cm: dict[str, float] = {}
    for marker, chrom in chrom_of.items():
        last_cm[chrom] = max(last_cm.get(chrom, 0.0), cm_of[marker])

    binsize = json.loads((runs.default / "run.json").read_text())["binsize"]

    # Act
    ours = set(port_text(runs.default / "selectedSNPs.txt").split())
    from_the_end = [last_cm[chrom_of[m]] - cm_of[m] for m in theirs ^ ours]

    # Assert
    assert len(theirs) > 10_000
    assert theirs != ours  # entry 4 shows: the last bins select other markers
    assert all(distance <= 2 * binsize for distance in from_the_end)


@pytest.mark.parametrize("family", EXACT_FAMILIES, ids=lambda f: f.name)
@pytest.mark.divergence(4)
def test_exact_runs_match_r997_on_every_chromosome_whose_selection_matches(
    family: Family, exact_runs: Callable[[Family], ExactRuns]
) -> None:
    # Arrange
    runs = exact_runs(family)
    theirs = r997_outputs(runs.run)
    chrom_of = chromosomes_by_marker(runs.default, port_text)
    r997_selected = set(r997_text(runs.run / "out_tables/selectedSNPs.txt").split())
    port_selected = set(port_text(runs.default / "selectedSNPs.txt").split())
    changed = {chrom_of[m] for m in r997_selected ^ port_selected}
    unchanged = sorted(set(chrom_of.values()) - changed)
    ours = output_files(runs.default)
    names = [t for t in SELECTION_FREE if t in theirs] + [
        n
        for n in theirs
        if n.startswith("merlin/merlin_")
        and n.split("_")[1] in unchanged
        and not exempt_from_bytes(family, n)
    ]

    # Act
    differing = [n for n in names if r997_bytes(theirs[n]) != ours[n].read_bytes()]
    kept_scripts = [
        n
        for n in scripted_names(theirs, ours)
        if n.endswith("README.txt") or n.split("_")[1] in unchanged
    ]
    script_differences = differing_scripts(kept_scripts, theirs, ours)

    # Assert
    assert len(unchanged) >= 20
    assert len(names) > 50
    assert differing == []
    assert len(kept_scripts) > 20
    assert script_differences == []


@pytest.mark.parametrize("family", EXACT_FAMILIES, ids=lambda f: f.name)
@pytest.mark.divergence(49)
def test_y_markers_are_not_counted_in_the_table_of_errors_per_snp(
    family: Family, exact_runs: Callable[[Family], ExactRuns]
) -> None:
    # Arrange
    runs = exact_runs(family)
    # r997's Y table is empty when probe IDs differ (entry 9), so the Y markers are
    # read from the run on the same FinalReport and annotation names equal to rs names.
    y_run = RUNS / READ_RS_NAMES_EXACT if family.genotypes_lost else runs.run
    y_markers = {
        line.split("\t")[0]
        for line in r997_text(y_run / "out_tables" / "chrY_SNPs.txt").splitlines()
    }
    # The Y markers with a call, by the rule `run` uses for every marker, on the
    # whole annotation (`run` itself reads autosomes and X only).
    annotation = dedupe_last(filter_annotation(read_annotation(ILLUMINA_610)[0], "CEU"))
    report = Path(f"{SMITH}/{family.typed}.FinalReport.txt")
    y_called = y_markers & called_markers(annotation, [report], [family.typed])
    theirs = table_rows(runs.run / "out_tables" / "MendelErrorsPerSNP.txt", r997_text)
    ours = table_rows(runs.r997_bins / "MendelErrorsPerSNP.txt", port_text)

    # Act
    extra = {t[0]: int(t[1]) - int(o[1]) for t, o in zip(theirs, ours, strict=True)}

    # Assert
    assert [t[0] for t in theirs] == [o[0] for o in ours]
    assert extra.pop("0") == len(y_called)
    assert set(extra.values()) == {0}
    assert (len(y_called) > 0) == (family.name != "A_exact")
    assert (runs.r997_bins / "chrY_CallRatePerSample.txt").read_bytes() == b""


@pytest.mark.parametrize("family", EXACT_FAMILIES, ids=lambda f: f.name)
@pytest.mark.divergence(45)
def test_call_rates_count_the_annotation_markers_that_were_called(
    family: Family, exact_runs: Callable[[Family], ExactRuns]
) -> None:
    # Arrange
    runs = exact_runs(family)
    name = "genotypeCallRateHomHetMiss.txt"
    theirs = table_rows(runs.run / "out_tables" / name, r997_text)[0]
    ours = table_rows(runs.r997_bins / name, port_text)[0]

    # Act
    heterozygous_and_homozygous = float(ours[3]) + float(ours[4])

    # Assert
    assert ours[:2] == theirs[:2]
    assert float(theirs[2]) < 1
    assert float(theirs[5]) > 0
    assert ours[2] == "1.0000"
    assert ours[5] == "0.0000"
    assert heterozygous_and_homozygous == pytest.approx(1, abs=1e-4)


@pytest.mark.parametrize("family", PROBE_ID_EXACT, ids=lambda f: f.name)
@pytest.mark.divergence(47)
def test_exact_runs_keep_genotypes_that_r997_loses_when_probe_ids_differ(
    family: Family, exact_runs: Callable[[Family], ExactRuns]
) -> None:
    # Arrange
    runs = exact_runs(family)
    reference = plink_calls(RUNS / READ_RS_NAMES_EXACT / "out_plink", r997_text)
    ours = plink_calls(runs.r997_bins / "plink", port_text)
    theirs = plink_calls(runs.run / "out_plink", r997_text)
    shared = ours.keys() & reference.keys()

    # Act
    genotypes_differ = [m for m in shared if ours[m][1] != reference[m][1]]
    r997_genotypes = {pair for _, pair in theirs.values()}  # every one is `1 1` (AA)

    # Assert
    assert len(shared) > 0.9 * len(ours)
    assert genotypes_differ == []
    assert r997_genotypes == {"1 1"}


@pytest.mark.parametrize("family", MAF_FAMILIES, ids=lambda f: f.name)
@pytest.mark.divergence(4)
@pytest.mark.divergence(44)
def test_maf_filtered_runs_match_r997_byte_for_byte_with_its_last_bin_rule(
    family: Family, exact_runs: Callable[[Family], ExactRuns]
) -> None:
    # Arrange
    runs = exact_runs(family)
    theirs = r997_outputs(runs.run)
    ours = output_files(runs.r997_bins)
    names = [n for n in theirs if n in ours and not exempt_from_bytes(family, n)]

    # Act
    differing = [n for n in names if r997_bytes(theirs[n]) != ours[n].read_bytes()]
    scripts = scripted_names(theirs, ours)
    script_differences = differing_scripts(scripts, theirs, ours)

    # Assert
    assert len(names) + len(scripts) > 100
    assert {
        "missingMarkers.txt",
        "SNP_SelectedCountPerChromosome.txt",
        "plink/plink.map",
    } <= set(names)
    assert differing == []
    assert script_differences == []


@pytest.mark.parametrize("family", COMMON_SNPS_FAMILIES, ids=lambda f: f.name)
@pytest.mark.divergence(30)
@pytest.mark.divergence(4)
@pytest.mark.divergence(44)
def test_common_snps_run_matches_r997_with_remove_ais_byte_for_byte(
    family: Family, exact_runs: Callable[[Family], ExactRuns]
) -> None:
    # Arrange
    runs = exact_runs(family)
    theirs = r997_outputs(runs.run)
    ours = output_files(runs.r997_bins)
    names = [n for n in theirs if n in ours and not exempt_from_bytes(family, n)]

    # Act
    differing = [n for n in names if r997_bytes(theirs[n]) != ours[n].read_bytes()]
    scripts = scripted_names(theirs, ours)
    script_differences = differing_scripts(scripts, theirs, ours)

    # Assert
    assert len(names) + len(scripts) > 100
    assert differing == []
    assert script_differences == []


BASELINE_FAMILY = next(f for f in EXACT_FAMILIES if f.name == "T_exact")
"""The run on the same data without MAF options."""


@pytest.mark.parametrize("family", MAF_FAMILIES, ids=lambda f: f.name)
def test_maf_filtered_runs_leave_fewer_markers_than_the_run_without_them(
    family: Family, exact_runs: Callable[[Family], ExactRuns]
) -> None:
    # Arrange
    filtered = exact_runs(family)

    # Act
    kept = len(table_rows(filtered.default / "orderedSNPs.txt", port_text))
    all_markers = len(
        table_rows(exact_runs(BASELINE_FAMILY).default / "orderedSNPs.txt", port_text)
    )

    # Assert
    assert 0 < kept < all_markers


@pytest.mark.parametrize("family", MAF_FAMILIES, ids=lambda f: f.name)
def test_maf_filtered_runs_record_the_maf_options_in_run_json(
    family: Family, exact_runs: Callable[[Family], ExactRuns]
) -> None:
    # Arrange
    run = exact_runs(family).default

    # Act
    recorded = json.loads((run / "run.json").read_text())

    # Assert
    assert (recorded["min_maf"], recorded["max_maf"]) == (
        family.min_maf,
        family.max_maf,
    )


@pytest.mark.parametrize("family", RANDOM_SNP_FAMILIES, ids=lambda f: f.name)
@pytest.mark.divergence(4)
@pytest.mark.divergence(67)
def test_random_snp_selects_other_markers_than_r997_by_default(
    family: Family, exact_runs: Callable[[Family], ExactRuns]
) -> None:
    # Arrange
    runs = exact_runs(family)
    theirs = set(r997_text(runs.run / "out_tables" / "selectedSNPs.txt").split())

    # Act
    ours = set(port_text(runs.default / "selectedSNPs.txt").split())

    # Assert
    assert len(theirs) > 10_000
    # r997's own bin for the last marker of a chromosome changes the choices.
    assert theirs != ours
    assert len(theirs & ours) > 0.3 * len(theirs)
