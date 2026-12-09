"""Run the MERLIN scripts `linkdatagen run` writes on a simulated pedigree.

A three-generation family of 14 is simulated over chromosomes 1, 2 and X with a
fixed seed. A fully penetrant dominant trait is planted on chromosome 1 and an
X-linked recessive trait on X by fixing which parental haplotype each meiosis
passes on at the trait locus; affected status then follows from the simulated
inheritance. Each trait gets its own output folder, as the generated README
advises. `param.tbl` is written from the README's example line, the generated
`.in` scripts are run with bash, and the parametric LOD tables are checked.

The tests skip unless `merlin`, `minx` and `pedwipe` (MERLIN 1.1.2) are on PATH;
docs/testing.md says how to build them.
"""

import json
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from builders import vcf_header
from typer.testing import CliRunner, Result

from pylinkdatagen.cli import app
from pylinkdatagen.errors import InputError
from pylinkdatagen.qc import SexCheckWarning
from pylinkdatagen.resources.build import BuildInfo, build_annotation, write_annotation

needs_merlin = pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in ("merlin", "minx", "pedwipe")),
    reason="needs merlin, minx and pedwipe (MERLIN 1.1.2) on PATH",
)

SEED = 76
FAMILY = "FAM"
STEM = "fam"
SITES = 600
SPACING = 100_000
"""Sites every 100 kb; with the 1 cM per Mb map, every 0.1 cM."""
SITE_CM = SPACING / 1_000_000
"""The distance between neighbouring sites in cM."""
X_START = 3_000_000
"""First X site, beyond GRCh38 PAR1 (which ends at 2,781,479)."""
CHROMOSOMES = {"1": 1_000_000, "2": 1_000_000, "X": X_START}
"""First site of each chromosome."""


@dataclass(frozen=True)
class Member:
    """A pedigree member; `typed` members have calls in the VCF."""

    iid: str
    father: str | None
    mother: str | None
    sex: int
    typed: bool = True


MEMBERS = (
    Member("1", None, None, 1, typed=False),
    Member("2", None, None, 2, typed=False),
    Member("3", "1", "2", 1),
    Member("4", None, None, 2),
    Member("5", "1", "2", 2),
    Member("6", None, None, 1),
    Member("7", "1", "2", 1),
    Member("8", "3", "4", 1),
    Member("9", "3", "4", 2),
    Member("10", "3", "4", 1),
    Member("11", "6", "5", 1),
    Member("12", "6", "5", 2),
    Member("13", "6", "5", 1),
    Member("14", "6", "5", 1),
)


@dataclass(frozen=True)
class Trait:
    """A planted trait: its locus, carriers of the disease haplotype and model."""

    name: str
    chrom: str
    locus_cm: float
    founder: str
    """The founder whose first haplotype carries the disease allele."""
    carriers: frozenset[str]
    model: str
    """The README's example model name to analyse with."""

    def affected(self, member: Member, copies: int) -> bool:
        """Fully penetrant: dominant on one copy, X-linked recessive in males."""
        if self.chrom == "X":
            return copies == 2 or (member.sex == 1 and copies == 1)
        return copies >= 1


DOMINANT = Trait(
    name="dominant",
    chrom="1",
    locus_cm=31.0,
    founder="1",
    carriers=frozenset({"1", "3", "5", "8", "10", "12", "13"}),
    model="Rare_dominant",
)
X_RECESSIVE = Trait(
    name="x_recessive",
    chrom="X",
    locus_cm=33.0,
    founder="2",
    carriers=frozenset({"2", "3", "5", "9", "11", "13", "14"}),
    model="Rare_recessive",
)
TRAITS = (DOMINANT, X_RECESSIVE)


def site_cm(chrom: str) -> np.ndarray:
    """Genetic positions of a chromosome's sites under the 1 cM per Mb map."""
    return (CHROMOSOMES[chrom] + SPACING * np.arange(SITES)) / 1_000_000


def haplotype_count(member: Member, chrom: str) -> int:
    return 1 if chrom == "X" and member.sex == 1 else 2


def meiosis(
    rng: np.random.Generator, haplotypes: list[np.ndarray], cm: np.ndarray, start: int
) -> np.ndarray:
    """One transmitted haplotype: `start` at the first site, Haldane crossovers."""
    if len(haplotypes) == 1:
        return haplotypes[0].copy()
    crossovers = rng.uniform(cm[0], cm[-1], rng.poisson((cm[-1] - cm[0]) / 100))
    switched = (np.searchsorted(np.sort(crossovers), cm) % 2).astype(bool)
    which = np.where(switched, 1 - start, start)
    return np.where(which == 0, haplotypes[0], haplotypes[1])


def disease_label(trait: Trait) -> int:
    """Founder haplotypes are labelled 2 * founder index + 0 or 1."""
    founders = [m.iid for m in MEMBERS if m.father is None]
    return 2 * founders.index(trait.founder)


def planted_meiosis(
    rng: np.random.Generator,
    parent: list[np.ndarray],
    cm: np.ndarray,
    trait: Trait | None,
    carrier: bool,
) -> np.ndarray:
    """A meiosis that passes the disease haplotype at the locus to carriers only.

    The haplotype at the locus is fixed, then crossovers are drawn; a meiosis
    whose locus does not end up as planted is drawn again. A parent whose every
    haplotype carries the disease allele cannot have a non-carrier child.
    """
    if trait is None:
        return meiosis(rng, parent, cm, int(rng.integers(2)))
    locus = int(np.searchsorted(cm, trait.locus_cm))
    at_locus = [h[locus] == disease_label(trait) for h in parent]
    if all(at_locus) and not carrier:
        raise ValueError(f"{trait.name}: a non-carrier child of a homozygous carrier")
    while True:
        child = meiosis(rng, parent, cm, int(rng.integers(2)))
        if not any(at_locus) or (child[locus] == disease_label(trait)) == carrier:
            return child


def simulate_inheritance(
    rng: np.random.Generator,
) -> dict[str, dict[str, list[np.ndarray]]]:
    """Founder haplotype labels per site, by chromosome and member.

    Each member's haplotypes are paternal then maternal; males have one X.
    """
    founders = [m.iid for m in MEMBERS if m.father is None]
    planted = {trait.chrom: trait for trait in TRAITS}
    inheritance: dict[str, dict[str, list[np.ndarray]]] = {}
    for chrom in CHROMOSOMES:
        cm = site_cm(chrom)
        trait = planted.get(chrom)
        haps: dict[str, list[np.ndarray]] = {}
        for member in MEMBERS:
            carrier = trait is not None and member.iid in trait.carriers
            if member.father is None or member.mother is None:
                k = founders.index(member.iid)
                labels = [2 * k, 2 * k + 1][: haplotype_count(member, chrom)]
                haps[member.iid] = [np.full(SITES, label) for label in labels]
                continue
            maternal = planted_meiosis(rng, haps[member.mother], cm, trait, carrier)
            if chrom == "X" and member.sex == 1:
                haps[member.iid] = [maternal]
                continue
            paternal = planted_meiosis(rng, haps[member.father], cm, trait, carrier)
            haps[member.iid] = [paternal, maternal]
        inheritance[chrom] = haps
    return inheritance


def disease_copies(
    inheritance: dict[str, dict[str, list[np.ndarray]]], trait: Trait
) -> dict[str, np.ndarray]:
    """Copies of the disease haplotype each member carries, per site."""
    label = disease_label(trait)
    return {
        iid: sum((h == label).astype(int) for h in haps)
        for iid, haps in inheritance[trait.chrom].items()
    }


def planted_segment(
    inheritance: dict[str, dict[str, list[np.ndarray]]], trait: Trait
) -> tuple[float, float]:
    """The cM interval around the locus where every member carries as at the locus.

    Inside it the trait segregates exactly with the disease haplotype, so the
    parametric LOD peaks there.
    """
    cm = site_cm(trait.chrom)
    locus = int(np.searchsorted(cm, trait.locus_cm))
    copies = disease_copies(inheritance, trait)
    same = np.all([c == c[locus] for c in copies.values()], axis=0)
    left = locus
    while left > 0 and same[left - 1]:
        left -= 1
    right = locus
    while right < SITES - 1 and same[right + 1]:
        right += 1
    return float(cm[left]), float(cm[right])


def affection(
    inheritance: dict[str, dict[str, list[np.ndarray]]], trait: Trait
) -> dict[str, int]:
    """Affection status (1 unaffected, 2 affected) from copies at the locus."""
    locus = int(np.searchsorted(site_cm(trait.chrom), trait.locus_cm))
    copies = disease_copies(inheritance, trait)
    return {
        m.iid: 2 if trait.affected(m, int(copies[m.iid][locus])) else 1 for m in MEMBERS
    }


def allele_frequencies(rng: np.random.Generator) -> dict[str, np.ndarray]:
    return {chrom: rng.uniform(0.2, 0.8, SITES) for chrom in CHROMOSOMES}


def founder_alleles(
    rng: np.random.Generator, freqs: dict[str, np.ndarray]
) -> dict[str, np.ndarray]:
    """Alternate-allele indicators per founder haplotype label and site."""
    labels = 2 * sum(1 for m in MEMBERS if m.father is None)
    return {
        chrom: (rng.random((labels, SITES)) < freq).astype(int)
        for chrom, freq in freqs.items()
    }


def site_table(freqs: dict[str, np.ndarray]) -> pl.DataFrame:
    return pl.concat(
        pl.DataFrame(
            {
                "chrom": f"chr{chrom}",
                "pos": first + SPACING * np.arange(SITES),
                "id": ".",
                "ref": "A",
                "alt": "G",
                "ALL": freqs[chrom],
            }
        )
        for chrom, first in CHROMOSOMES.items()
    )


def genetic_map() -> pl.DataFrame:
    """1 cM per Mb on every chromosome."""
    return pl.DataFrame(
        {
            "chrom": [c for c in CHROMOSOMES for _ in range(2)],
            "pos": [0, 200_000_000] * len(CHROMOSOMES),
            "cm": [0.0, 200.0] * len(CHROMOSOMES),
        }
    )


Calls = dict[str, dict[str, list[np.ndarray]]]
"""Alleles (0 REF, 1 ALT) per chromosome, typed member and haplotype."""


def member_calls(
    inheritance: dict[str, dict[str, list[np.ndarray]]],
    alleles: dict[str, np.ndarray],
) -> Calls:
    """Each typed member's alleles, from founder alleles and inheritance."""
    return {
        chrom: {
            m.iid: [
                alleles[chrom][h, np.arange(SITES)] for h in inheritance[chrom][m.iid]
            ]
            for m in MEMBERS
            if m.typed
        }
        for chrom in CHROMOSOMES
    }


ERROR_CHILD = next(m for m in MEMBERS if m.iid == "8")
ERROR_CHROM = "2"


def plant_errors(calls: Calls) -> list[str]:
    """Mendel-consistent genotype errors in one child, which MERLIN's --error flags.

    About every 5 cM on chromosome 2, the first site where both parents are
    heterozygous and the child is homozygous gets the other homozygote: a double
    recombinant over 0.2 cM. Returns the marker names linkdatagen gives them.
    """
    family = calls[ERROR_CHROM]
    assert ERROR_CHILD.father is not None and ERROR_CHILD.mother is not None
    het = (family[ERROR_CHILD.father][0] != family[ERROR_CHILD.father][1]) & (
        family[ERROR_CHILD.mother][0] != family[ERROR_CHILD.mother][1]
    )
    child = family[ERROR_CHILD.iid]
    candidate = het & (child[0] == child[1])
    cm = site_cm(ERROR_CHROM)
    names = []
    for target in np.arange(5.0, cm[-1] - 1.0, 5.0):
        sites = np.flatnonzero(candidate & (cm >= target))
        if sites.size == 0:
            raise ValueError(f"no site to plant an error at or past {target} cM")
        i = int(sites[0])
        for haplotype in child:
            haplotype[i] = 1 - haplotype[i]
        candidate[: i + 1] = False
        names.append(f"{ERROR_CHROM}:{CHROMOSOMES[ERROR_CHROM] + SPACING * i}:A:G")
    return names


def vcf_records(calls: Calls) -> list[str]:
    """VCF lines for the typed members; males are haploid on X."""
    lines = []
    for chrom, first in CHROMOSOMES.items():
        for i in range(SITES):
            gts = ["/".join(str(a[i]) for a in haps) for haps in calls[chrom].values()]
            lines.append(
                f"chr{chrom}\t{first + SPACING * i}\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t"
                + "\t".join(f"{gt}:30:99" for gt in gts)
            )
    return lines


def pedigree_text(status: dict[str, int]) -> str:
    return "".join(
        f"{FAMILY} {m.iid} {m.father or 0} {m.mother or 0} {m.sex} {status[m.iid]}\n"
        for m in MEMBERS
    )


@dataclass(frozen=True)
class Simulation:
    vcf: Path
    annot: Path
    status: dict[str, dict[str, int]]
    segments: dict[str, tuple[float, float]]
    errors: list[str]
    """Markers with a planted genotype error in ERROR_CHILD."""


def simulate(directory: Path) -> Simulation:
    """Write the VCF and annotation; return affection, segments and errors."""
    rng = np.random.default_rng(SEED)
    inheritance = simulate_inheritance(rng)
    freqs = allele_frequencies(rng)
    calls = member_calls(inheritance, founder_alleles(rng, freqs))
    errors = plant_errors(calls)
    annot = directory / "annot.tsv.gz"
    write_annotation(
        annot,
        build_annotation(site_table(freqs), genetic_map()),
        BuildInfo("GRCh38", "simulated", "simulated", "simulated", "test"),
    )
    typed = [m.iid for m in MEMBERS if m.typed]
    contigs = [(f"chr{c}", 200_000_000) for c in CHROMOSOMES]
    vcf = directory / "family.vcf"
    vcf.write_text(
        vcf_header(typed, contigs=contigs) + "\n".join(vcf_records(calls)) + "\n"
    )
    return Simulation(
        vcf=vcf,
        annot=annot,
        status={t.name: affection(inheritance, t) for t in TRAITS},
        segments={t.name: planted_segment(inheritance, t) for t in TRAITS},
        errors=errors,
    )


def readme_param_line(readme: Path, model: str) -> str:
    """The README's example `param.tbl` line for `model`, as a user would copy it."""
    lines = [
        line for line in readme.read_text().splitlines() if line.endswith(f"\t{model}")
    ]
    assert len(lines) == 1, f"{readme} has no single example line for {model}"
    return lines[0] + "\n"


def run_script(directory: Path, script: str) -> subprocess.CompletedProcess[str]:
    """Run a generated `.in` script with bash, as the README suggests.

    `-e` stops at the first failing command, so a failure in the middle of a
    script gives a non-zero status.
    """
    return subprocess.run(
        ["bash", "-e", script],
        cwd=directory,
        capture_output=True,
        text=True,
        check=False,
    )


MINX_X = 999
"""MINX labels the X chromosome 999 in its tables."""


def read_lods(path: Path, model: str) -> pl.DataFrame:
    """A `--tabulate` parametric table's rows for `model`: chromosome, cM and LOD.

    MERLIN's POS column is in Morgans. LOD is read as a float, so `na` becomes
    null and `-INFINITY` becomes -inf, and any other text fails the read.
    """
    table = pl.read_csv(
        path,
        separator="\t",
        infer_schema_length=None,
        schema_overrides={"LOD": pl.Float64},
        null_values=["na"],
    )
    return table.filter(pl.col("MODEL") == model).select(
        chrom=pl.when(pl.col("CHR") == MINX_X)
        .then(pl.lit("X"))
        .otherwise(pl.col("CHR").cast(pl.String)),
        cm=pl.col("POS") * 100,
        lod=pl.col("LOD"),
    )


CHROMOSOME_PARTS = ("1", "2", "23")
GENOME_PARTS = ("autosome", "X")
SOURCES = {"chromosome": CHROMOSOME_PARTS, "genome": GENOME_PARTS}


@dataclass(frozen=True)
class Analysis:
    """Script results and LOD tables for one trait's output folder."""

    trait: Trait
    segment: tuple[float, float]
    scripts: dict[str, subprocess.CompletedProcess[str]]
    tables: dict[str, Path]
    """Parametric tables by script part (1, 2, 23, autosome, X)."""
    merlin: Path
    errors: list[str]

    def lods(self, parts: tuple[str, ...]) -> pl.DataFrame:
        """The trait model's LODs from the tables of `parts`; a missing one fails."""
        return pl.concat(
            read_lods(self.tables[part], self.trait.model) for part in parts
        )


def write_param_tables(merlin: Path, model: str) -> None:
    """`param.tbl` in each folder, copied from that folder's README example."""
    for folder in (merlin, merlin / "genome"):
        param = readme_param_line(folder / "README.txt", model)
        (folder / "param.tbl").write_text(param)


def analyse(directory: Path, sim: Simulation, trait: Trait) -> Analysis:
    """Run `linkdatagen run` and every generated MERLIN script for one trait."""
    ped = directory / trait.name / f"{STEM}.ped"
    ped.parent.mkdir()
    ped.write_text(pedigree_text(sim.status[trait.name]))
    out = directory / trait.name / "out"
    args = [
        "run",
        "--ped", str(ped),
        "--vcf", str(sim.vcf),
        "--annot", str(sim.annot),
        "--pop", "ALL",
        "--out", str(out),
    ]  # fmt: skip
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, result.output

    merlin = out / "merlin"
    genome = merlin / "genome"
    write_param_tables(merlin, trait.model)
    scripts, tables = {}, {}
    for chrom in CHROMOSOME_PARTS:
        base = f"merlin_{chrom}_{STEM}"
        scripts[chrom] = run_script(merlin, f"{base}.in")
        tables[chrom] = merlin / f"{base}-parametric.tbl"
    scripts["genome"] = run_script(genome, f"merlin_genome_{STEM}.in")
    for part in GENOME_PARTS:
        tables[part] = genome / f"merlin_{part}_{STEM}-parametric.tbl"
    return Analysis(
        trait=trait,
        segment=sim.segments[trait.name],
        scripts=scripts,
        tables=tables,
        merlin=merlin,
        errors=sim.errors,
    )


@pytest.fixture(scope="module")
def analyses(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Analysis]:
    directory = tmp_path_factory.mktemp("merlin_scripts")
    sim = simulate(directory)
    return {trait.name: analyse(directory, sim, trait) for trait in TRAITS}


def test_simulation_plants_the_traits_as_designed() -> None:
    # Arrange
    rng = np.random.default_rng(SEED)

    # Act
    inheritance = simulate_inheritance(rng)
    status = {t.name: affection(inheritance, t) for t in TRAITS}
    segments = {t.name: planted_segment(inheritance, t) for t in TRAITS}

    # Assert
    dominant = {iid for iid, s in status["dominant"].items() if s == 2}
    assert dominant == DOMINANT.carriers
    x_affected = {iid for iid, s in status["x_recessive"].items() if s == 2}
    assert x_affected == {"3", "11", "13", "14"}
    for trait in TRAITS:
        left, right = segments[trait.name]
        cm = site_cm(trait.chrom)
        assert left < trait.locus_cm < right
        assert right - left < 0.5 * (cm[-1] - cm[0])


@needs_merlin
@pytest.mark.parametrize("name", [t.name for t in TRAITS])
def test_generated_scripts_exit_cleanly(
    analyses: dict[str, Analysis], name: str
) -> None:
    # Arrange
    analysis = analyses[name]

    # Act
    failed = {
        part: (result.returncode, result.stdout[-2000:], result.stderr[-2000:])
        for part, result in analysis.scripts.items()
        if result.returncode != 0
    }

    # Assert
    assert failed == {}


@needs_merlin
@pytest.mark.parametrize("source", SOURCES)
@pytest.mark.parametrize("name", [t.name for t in TRAITS])
def test_lod_tables_exist(
    analyses: dict[str, Analysis], name: str, source: str
) -> None:
    # Arrange
    analysis = analyses[name]

    # Act
    missing = [part for part in SOURCES[source] if not analysis.tables[part].exists()]

    # Assert
    assert missing == []


@needs_merlin
@pytest.mark.parametrize("source", SOURCES)
@pytest.mark.parametrize("name", [t.name for t in TRAITS])
def test_lod_tables_cover_every_chromosome(
    analyses: dict[str, Analysis], name: str, source: str
) -> None:
    # Arrange
    analysis = analyses[name]

    # Act
    lods = analysis.lods(SOURCES[source])

    # Assert
    assert sorted(lods["chrom"].unique()) == ["1", "2", "X"]
    assert lods.group_by("chrom").len()["len"].to_numpy().min() > 100


@needs_merlin
@pytest.mark.parametrize("source", SOURCES)
@pytest.mark.parametrize("name", [t.name for t in TRAITS])
def test_lod_peaks_inside_the_planted_segment(
    analyses: dict[str, Analysis], name: str, source: str
) -> None:
    # Arrange
    analysis = analyses[name]
    lods = analysis.lods(SOURCES[source])
    planted = pl.col("chrom") == analysis.trait.chrom
    left, right = analysis.segment

    # Act
    top = lods["lod"].drop_nulls().to_numpy().max()
    at_top = lods.filter(pl.col("lod") >= top - 1e-3)
    elsewhere = lods.filter(~planted)["lod"].drop_nulls().to_numpy().max()
    top_cm = at_top["cm"].to_numpy()

    # Assert
    assert top > 1.5
    assert at_top["chrom"].unique().to_list() == [analysis.trait.chrom]
    # The segment ends lie on the site grid, but its crossovers lie up to one
    # site spacing beyond them.
    assert left - SITE_CM <= top_cm.min()
    assert top_cm.max() <= right + SITE_CM
    assert elsewhere < top - 0.5


def map_markers(path: Path) -> list[str]:
    """Marker names in a MERLIN map file, after its header."""
    return [line.split()[1] for line in path.read_text().splitlines()[1:]]


def flagged_errors(path: Path) -> set[tuple[str, str]]:
    """(person, marker) pairs in a MERLIN `--error` file, after its header."""
    rows = [line.split() for line in path.read_text().splitlines()[1:]]
    return {(row[1], row[2]) for row in rows if len(row) >= 3}


def person_calls(dat: Path, ped: Path, iid: str) -> dict[str, str]:
    """One person's genotypes by marker, from a pedigree and its data file."""
    items = [line.split() for line in dat.read_text().splitlines() if line.strip()]
    items = [item for item in items if item[0] != "E"]
    for line in ped.read_text().splitlines():
        fields = line.split()
        if len(fields) > 1 and fields[1] == iid:
            return {
                item[1]: value
                for item, value in zip(items, fields[5:], strict=True)
                if item[0] == "M"
            }
    raise KeyError(iid)


@needs_merlin
@pytest.mark.parametrize("source", SOURCES)
def test_pedwipe_removes_the_errors_merlin_flags(
    analyses: dict[str, Analysis], source: str
) -> None:
    # Arrange
    analysis = analyses[DOMINANT.name]
    chromosome = f"merlin_{ERROR_CHROM}_{STEM}"
    if source == "chromosome":
        folder, checked, analysed = analysis.merlin, chromosome, chromosome
    else:
        folder = analysis.merlin / "genome"
        checked, analysed = f"merlin_autosome_{STEM}", f"merlin_autosome_wiped_{STEM}"
    selected = set(map_markers(analysis.merlin / f"{chromosome}.map"))
    planted = selected & set(analysis.errors)

    # Act
    flagged = flagged_errors(folder / f"{checked}.err")
    calls = person_calls(
        folder / f"{analysed}.dat", folder / f"{analysed}.ped", ERROR_CHILD.iid
    )

    # Assert
    assert planted
    assert {(ERROR_CHILD.iid, marker) for marker in planted} <= flagged
    assert {calls[marker] for marker in planted} == {"0/0"}


UNKNOWN_MALE = "14"
UNKNOWN_FEMALE = "12"


@pytest.fixture(scope="module")
def simulation(tmp_path_factory: pytest.TempPathFactory) -> Simulation:
    return simulate(tmp_path_factory.mktemp("unknown_sex"))


def x_recessive_pedigree(sim: Simulation, sexes: dict[str, int]) -> str:
    """The X-linked recessive pedigree, with the sex of some members replaced."""
    status = sim.status["x_recessive"]
    return "".join(
        f"{FAMILY} {m.iid} {m.father or 0} {m.mother or 0} "
        f"{sexes.get(m.iid, m.sex)} {status[m.iid]}\n"
        for m in MEMBERS
    )


def run_family(
    directory: Path,
    sim: Simulation,
    pedigree: str,
    policy: str,
    vcf: Path | None = None,
) -> tuple[Result, Path]:
    """`linkdatagen run` on the simulation with a pedigree text and sex check policy."""
    directory.mkdir()
    ped = directory / "family.ped"
    ped.write_text(pedigree)
    out = directory / "out"
    args = [
        "run",
        "--ped", str(ped),
        "--vcf", str(vcf or sim.vcf),
        "--annot", str(sim.annot),
        "--pop", "ALL",
        "--sex-check", policy,
        "--out", str(out),
    ]  # fmt: skip
    return CliRunner().invoke(app, args), out


def without_x_calls(vcf: Path, iid: str, path: Path) -> Path:
    """A copy of `vcf` with one sample's chromosome X calls missing."""
    lines = vcf.read_text().splitlines()
    header = next(line for line in lines if line.startswith("#CHROM"))
    column = header.split("\t").index(iid)
    rows = []
    for line in lines:
        fields = line.split("\t")
        if not line.startswith("#") and fields[0] == "chrX":
            fields[column] = ".:30:99"
        rows.append("\t".join(fields))
    path.write_text("\n".join(rows) + "\n")
    return path


def summary(out: Path) -> dict:
    return json.loads((out / "run.json").read_text())


def test_warn_matches_a_run_without_the_x_calls_of_a_male_of_unknown_sex(
    tmp_path: Path, simulation: Simulation
) -> None:
    # Arrange
    unknown = x_recessive_pedigree(simulation, {UNKNOWN_MALE: 0})
    known = x_recessive_pedigree(simulation, {})
    absent_vcf = without_x_calls(simulation.vcf, UNKNOWN_MALE, tmp_path / "absent.vcf")

    # Act
    with pytest.warns(SexCheckWarning, match=f"Individual {FAMILY} {UNKNOWN_MALE} "):
        warned, warned_out = run_family(tmp_path / "warn", simulation, unknown, "warn")
    absent, absent_out = run_family(
        tmp_path / "absent", simulation, known, "warn", absent_vcf
    )
    off, off_out = run_family(tmp_path / "off", simulation, unknown, "off")

    # Assert
    assert warned.exit_code == 0, warned.output
    assert absent.exit_code == 0, absent.output
    assert off.exit_code == 0, off.output
    counts = ("called", "after_mendel", "selected")
    assert {k: summary(warned_out)["markers"][k] for k in counts} == {
        k: summary(absent_out)["markers"][k] for k in counts
    }
    assert (
        summary(off_out)["markers"]["after_mendel"]
        < summary(warned_out)["markers"]["after_mendel"]
    )
    assert summary(warned_out)["x_masked"] == [{"fid": FAMILY, "iid": UNKNOWN_MALE}]
    assert summary(off_out)["x_masked"] == []


def test_fail_stops_on_a_male_of_unknown_sex(
    tmp_path: Path, simulation: Simulation
) -> None:
    # Arrange
    pedigree = x_recessive_pedigree(simulation, {UNKNOWN_MALE: 0})

    # Act
    result, _ = run_family(tmp_path / "fail", simulation, pedigree, "fail")

    # Assert
    assert isinstance(result.exception, InputError)
    assert f"Individual {FAMILY} {UNKNOWN_MALE} " in str(result.exception)
    assert "suggests male" in str(result.exception)


def test_warn_reports_a_female_of_unknown_sex_the_same_way(
    tmp_path: Path, simulation: Simulation
) -> None:
    # Arrange
    pedigree = x_recessive_pedigree(simulation, {UNKNOWN_FEMALE: 0})

    # Act
    with pytest.warns(SexCheckWarning, match="suggests female") as warned:
        result, out = run_family(tmp_path / "warn", simulation, pedigree, "warn")

    # Assert
    assert result.exit_code == 0, result.output
    message = next(
        str(w.message) for w in warned if "suggests female" in str(w.message)
    )
    assert f"Individual {FAMILY} {UNKNOWN_FEMALE} " in message
    assert summary(out)["x_masked"] == [{"fid": FAMILY, "iid": UNKNOWN_FEMALE}]
