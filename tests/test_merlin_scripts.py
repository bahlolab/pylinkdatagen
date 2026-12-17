"""Run the MERLIN scripts `linkdatagen run` writes on a simulated pedigree.

The pedigree is simulated by `scripts/simulate_family.py`, which the tutorial also
uses: a three-generation family of 14 over chromosomes 1, 2 and X with a fixed seed,
a fully penetrant dominant trait planted on chromosome 1 and an X-linked recessive
trait on X. Each trait gets its own output folder, as the generated README advises.
`param.tbl` is written from the README's example line, the generated `.in` scripts
are run with bash, and the parametric LOD tables are checked.

The tests skip unless `merlin`, `minx` and `pedwipe` (MERLIN 1.1.2) are on PATH;
docs/testing.md says how to build them.
"""

import json
import shutil
import subprocess
import warnings
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from simulate_family import (
    DOMINANT,
    ERROR_CHILD,
    ERROR_CHROM,
    FAMILY,
    MEMBERS,
    SEED,
    SITE_CM,
    STEM,
    TRAITS,
    Simulation,
    Trait,
    affection,
    pedigree_text,
    planted_segment,
    simulate,
    simulate_inheritance,
    site_cm,
)
from typer.testing import CliRunner, Result

from pylinkdatagen.cli import app
from pylinkdatagen.errors import InputError
from pylinkdatagen.options import SexCheckPolicy
from pylinkdatagen.qc import SexCheckWarning
from pylinkdatagen.run.pipeline import RunConfig, run_pipeline

needs_merlin = pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in ("merlin", "minx", "pedwipe")),
    reason="needs merlin, minx and pedwipe (MERLIN 1.1.2) on PATH",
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


def prepare(
    directory: Path, sim: Simulation, trait: Trait, regions: str | None = None
) -> Path:
    """Run `linkdatagen run` for one trait and return its `merlin` folder."""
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
    if regions:
        args += ["--regions", regions]
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, result.output

    merlin = out / "merlin"
    write_param_tables(merlin, trait.model)
    return merlin


def analyse(directory: Path, sim: Simulation, trait: Trait) -> Analysis:
    """Run `linkdatagen run` and every generated MERLIN script for one trait."""
    merlin = prepare(directory, sim, trait)
    genome = merlin / "genome"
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


@needs_merlin
def test_chromosome_scripts_run_at_the_same_time_in_one_folder(
    analyses: dict[str, Analysis], tmp_path: Path
) -> None:
    # Arrange
    sequential = analyses[DOMINANT.name]
    sim = simulate(tmp_path)
    merlin = prepare(tmp_path, sim, DOMINANT)
    scripts = [f"merlin_{chrom}_{STEM}.in" for chrom in CHROMOSOME_PARTS]

    # Act
    with ThreadPoolExecutor(len(scripts)) as pool:
        results = list(pool.map(lambda script: run_script(merlin, script), scripts))

    # Assert
    assert [r.returncode for r in results] == [0, 0, 0]
    assert not list(merlin.glob("wipe_*"))
    for chrom in CHROMOSOME_PARTS:
        name = f"merlin_{chrom}_{STEM}-parametric.tbl"
        assert (merlin / name).read_text() == (sequential.merlin / name).read_text()
    assert (merlin / "param.tbl").exists()
    assert not (merlin / "temp.tbl").exists()


SHELLS = [
    pytest.param(["bash", "-e"], id="bash"),
    pytest.param(["sh", "-e"], id="sh"),
    pytest.param(
        ["tcsh", "-f", "-e"],
        id="tcsh",
        marks=pytest.mark.skipif(shutil.which("tcsh") is None, reason="needs tcsh"),
    ),
]


@pytest.mark.parametrize("shell", SHELLS)
@pytest.mark.parametrize("kind", ["chromosome", "genome"])
def test_script_without_param_tbl_stops_with_a_message_and_changes_nothing(
    tmp_path: Path, kind: str, shell: list[str]
) -> None:
    # Arrange
    sim = simulate(tmp_path)
    merlin = prepare(tmp_path, sim, DOMINANT)
    folder = merlin / "genome" if kind == "genome" else merlin
    script = f"merlin_genome_{STEM}.in" if kind == "genome" else f"merlin_1_{STEM}.in"
    (folder / "param.tbl").unlink()
    before = {path: path.read_bytes() for path in folder.iterdir() if path.is_file()}

    # Act
    result = subprocess.run(
        [*shell, script], cwd=folder, capture_output=True, text=True, check=False
    )

    # Assert
    assert result.returncode != 0
    assert "param.tbl" in result.stderr
    after = {path: path.read_bytes() for path in folder.iterdir() if path.is_file()}
    assert after == before
    assert not list(folder.glob("wipe_*"))


@needs_merlin
def test_a_script_can_run_again_after_a_failed_error_check(tmp_path: Path) -> None:
    # Arrange
    sim = simulate(tmp_path)
    merlin = prepare(tmp_path, sim, DOMINANT)
    leftover = merlin / f"wipe_merlin_1_{STEM}"
    leftover.mkdir()
    (leftover / "wiped.dat").write_text("stale")

    # Act
    result = run_script(merlin, f"merlin_1_{STEM}.in")

    # Assert
    assert result.returncode == 0, result.stderr
    assert not leftover.exists()
    assert (merlin / f"merlin_1_{STEM}-parametric.tbl").exists()


@pytest.mark.skipif(shutil.which("tcsh") is None, reason="needs tcsh")
@needs_merlin
def test_scripts_give_the_same_tables_in_tcsh(
    analyses: dict[str, Analysis], tmp_path: Path
) -> None:
    # Arrange
    sequential = analyses[DOMINANT.name]
    sim = simulate(tmp_path)
    merlin = prepare(tmp_path, sim, DOMINANT)

    # Act
    results = [
        subprocess.run(
            ["tcsh", "-f", "-e", f"merlin_{chrom}_{STEM}.in"],
            cwd=merlin,
            capture_output=True,
            text=True,
            check=False,
        )
        for chrom in CHROMOSOME_PARTS
    ]

    # Assert
    assert [r.returncode for r in results] == [0, 0, 0], [r.stderr for r in results]
    for chrom in CHROMOSOME_PARTS:
        name = f"merlin_{chrom}_{STEM}-parametric.tbl"
        assert (merlin / name).read_text() == (sequential.merlin / name).read_text()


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
    warned, warned_out = run_family(tmp_path / "warn", simulation, unknown, "warn")
    absent, absent_out = run_family(
        tmp_path / "absent", simulation, known, "warn", absent_vcf
    )
    off, off_out = run_family(tmp_path / "off", simulation, unknown, "off")

    # Assert
    assert warned.exit_code == 0, warned.output
    assert f"Warning: Individual {FAMILY} {UNKNOWN_MALE} " in warned.stderr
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
    result, out = run_family(tmp_path / "warn", simulation, pedigree, "warn")

    # Assert
    assert result.exit_code == 0, result.output
    message = next(x for x in result.stderr.splitlines() if "suggests female" in x)
    assert f"Warning: Individual {FAMILY} {UNKNOWN_FEMALE} " in message
    assert summary(out)["x_masked"] == [{"fid": FAMILY, "iid": UNKNOWN_FEMALE}]


def pipeline_warnings(
    directory: Path, sim: Simulation, pedigree: str
) -> list[warnings.WarningMessage]:
    """The warnings that the pipeline issues on the simulation with `pedigree`."""
    directory.mkdir()
    ped = directory / "family.ped"
    ped.write_text(pedigree)
    config = RunConfig(
        ped=ped,
        vcfs=(sim.vcf,),
        annotation=sim.annot,
        pop="ALL",
        sex_check=SexCheckPolicy.WARN,
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        run_pipeline(config)
    return [w for w in caught if issubclass(w.category, SexCheckWarning)]


def test_pipeline_warns_for_a_male_of_unknown_sex(
    tmp_path: Path, simulation: Simulation
) -> None:
    # Arrange
    pedigree = x_recessive_pedigree(simulation, {UNKNOWN_MALE: 0})

    # Act
    caught = pipeline_warnings(tmp_path / "warn", simulation, pedigree)

    # Assert
    assert any(f"Individual {FAMILY} {UNKNOWN_MALE} " in str(w.message) for w in caught)


def test_pipeline_warns_for_a_female_of_unknown_sex(
    tmp_path: Path, simulation: Simulation
) -> None:
    # Arrange
    pedigree = x_recessive_pedigree(simulation, {UNKNOWN_FEMALE: 0})

    # Act
    caught = pipeline_warnings(tmp_path / "warn", simulation, pedigree)

    # Assert
    assert any("suggests female" in str(w.message) for w in caught)


@needs_merlin
@pytest.mark.parametrize(
    ("regions", "part"), [("1,2", "autosome"), ("X", "X")], ids=["autosomes", "x_only"]
)
def test_genome_script_runs_when_only_autosomes_or_only_x_have_markers(
    tmp_path: Path, regions: str, part: str
) -> None:
    # Arrange
    sim = simulate(tmp_path)
    merlin = prepare(tmp_path, sim, DOMINANT, regions)
    genome = merlin / "genome"

    # Act
    result = run_script(genome, f"merlin_genome_{STEM}.in")

    # Assert
    assert result.returncode == 0, result.stderr[-1500:]
    assert (genome / f"merlin_{part}_{STEM}-parametric.tbl").exists()
