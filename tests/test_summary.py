"""`linkdatagen summary`: a run summary with no names, family IDs or paths."""

import re
import shutil
from dataclasses import dataclass
from pathlib import Path

import pytest
from simulate_family import DOMINANT, MEMBERS, STEM, Simulation, pedigree_text, simulate
from test_merlin_scripts import CHROMOSOME_PARTS, run_script, write_param_tables
from typer.testing import CliRunner

from pylinkdatagen.cli import app
from pylinkdatagen.errors import InputError
from pylinkdatagen.summary import guard, lod
from pylinkdatagen.summary.labels import PedigreeRow, label_individuals

needs_merlin = pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in ("merlin", "minx", "pedwipe")),
    reason="needs merlin, minx and pedwipe (MERLIN 1.1.2) on PATH",
)


def row(
    fid: str,
    iid: str,
    pid: str = "0",
    mid: str = "0",
    sex: str = "1",
    affected: str = "1",
    genotyped: bool = True,
) -> PedigreeRow:
    return PedigreeRow(fid, iid, pid, mid, sex, affected, genotyped)


TRIO = [
    row("Smith", "dad", sex="1"),
    row("Smith", "mum", sex="2"),
    row("Smith", "kid", "dad", "mum", sex="2", affected="2"),
]


# Labels


def test_labels_count_generations_from_the_founders() -> None:
    # Arrange
    rows = [*TRIO, row("Smith", "grandkid", "kid", "dad", sex="0", affected="0")]

    # Act
    people = label_individuals(rows)

    # Assert
    labels = {iid: p.label for (_, iid), p in people.items()}
    assert labels == {
        "dad": "F1.G0.1",
        "mum": "F1.G0.2",
        "kid": "F1.G1.1",
        "grandkid": "F1.G2.1",
    }
    assert people[("Smith", "dad")].founder
    assert not people[("Smith", "kid")].founder


def test_labels_record_sex_affected_status_and_parents() -> None:
    # Arrange
    rows = [*TRIO, row("Smith", "other", "dad", "ghost", sex="0", affected="0")]

    # Act
    people = label_individuals(rows)

    # Assert
    kid = people[("Smith", "kid")]
    assert (kid.sex, kid.affected) == ("female", "yes")
    assert (kid.father, kid.mother) == ("F1.G0.1", "F1.G0.2")
    other = people[("Smith", "other")]
    assert (other.sex, other.affected) == ("unknown", "unknown")
    assert (other.father, other.mother) == ("F1.G0.1", "-")


def test_labels_number_families_by_order_and_ignore_family_ids() -> None:
    # Arrange
    rows = [row("zeta", "a"), row("alpha", "a"), row("zeta", "b")]

    # Act
    people = label_individuals(rows)

    # Assert
    assert [p.label for p in people.values()] == ["F1.G0.1", "F2.G0.1", "F1.G0.2"]


def test_labels_do_not_depend_on_names() -> None:
    # Arrange
    renamed = [
        row("Jones", "p1"),
        row("Jones", "p2", sex="2"),
        row("Jones", "p3", "p1", "p2", sex="2", affected="2"),
    ]

    # Act
    first = [p.label for p in label_individuals(TRIO).values()]
    second = [p.label for p in label_individuals(renamed).values()]

    # Assert
    assert first == second


def test_labels_hold_no_name() -> None:
    # Act
    people = label_individuals(TRIO)

    # Assert
    for person in people.values():
        text = " ".join(str(v) for v in vars(person).values())
        assert not {"Smith", "dad", "mum", "kid"} & set(re.split(r"[ .]", text))


def test_labels_reject_an_individual_who_descends_from_itself() -> None:
    # Arrange
    rows = [row("F", "a", "b", "c"), row("F", "b", "a", "c"), row("F", "c")]

    # Act and Assert
    with pytest.raises(InputError, match="descends from itself"):
        label_individuals(rows)


# MERLIN tables

PARAMETRIC = (
    "CHR\tPOS\tLABEL\tMODEL\tLOD\tALPHA\tHLOD\n"
    "1\t0.0110\t1.100\tRare_dominant\t-4.4096\t0.0000\t0.0000\n"
    "1\t0.0280\trs12345_PATIENT\tRare_dominant\t2.4081\t1.0000\t2.4081\n"
    "999\t0.0372\t37.2\tRare_dominant\t-INFINITY\t0.0000\t0.0000\n"
    "23\t0.0400\t40\tRare_dominant\tna\t0.0000\t0.0000\n"
    "2\t0.0100\t1\tJohn's model\t1.0\t0\t1.0\n"
)
NONPARAMETRIC = (
    "CHR\tPOS\tLABEL\tANALYSIS\tZSCORE\tDELTA\tLOD\tPVALUE\tExDELTA\tExLOD\tPVALUE\n"
    "na\tna\tmin\tdisease [Pairs]\t-1.7\t-0.35\t-0.2\t0.83\t-9.9\t-1.4\t0.99\n"
    "1\t1.100\t1.100\tdisease [Pairs]\t-0.563\t-0.352\t-0.079\t0.7262\t-0.7\t-0.084\t0.73\n"
)


def test_parametric_rows_are_converted_to_cm_and_drop_marker_labels(
    tmp_path: Path,
) -> None:
    # Arrange
    table = tmp_path / "t-parametric.tbl"
    table.write_text(PARAMETRIC)

    # Act
    rows = lod.read_lod_tables([table])

    # Assert
    first = next(r for r in rows if r.chrom == "1" and r.cm == 1.1)
    assert (first.model, first.values) == ("Rare_dominant", ("-4.4096",))
    assert "PATIENT" not in repr(rows)
    assert {r.cm for r in rows if r.chrom == "1"} == {1.1, 2.8}


def test_chromosome_x_codes_and_odd_scores_are_normalised(tmp_path: Path) -> None:
    # Arrange
    table = tmp_path / "t-parametric.tbl"
    table.write_text(PARAMETRIC)

    # Act
    rows = lod.read_lod_tables([table])

    # Assert
    on_x = {r.cm: r.values for r in rows if r.chrom == "X"}
    assert on_x == {3.72: ("-inf",), 4.0: ("NA",)}


def test_a_model_name_that_is_not_plain_is_replaced(tmp_path: Path) -> None:
    # Arrange
    table = tmp_path / "t-parametric.tbl"
    table.write_text(PARAMETRIC.replace("John's model", "John's\tmodel;"))

    # Act
    rows = lod.read_lod_tables([table])

    # Assert
    assert {r.model for r in rows} == {"Rare_dominant", "model1"}


def test_nonparametric_rows_skip_the_bounds_and_keep_cm(tmp_path: Path) -> None:
    # Arrange
    table = tmp_path / "t-nonparametric.tbl"
    table.write_text(NONPARAMETRIC)

    # Act
    rows = lod.read_lod_tables([table])

    # Assert
    assert len(rows) == 1
    assert (rows[0].cm, rows[0].values) == (1.1, ("-0.563", "-0.079", "-0.084"))


def test_a_file_that_is_not_a_merlin_table_is_an_error(tmp_path: Path) -> None:
    # Arrange
    table = tmp_path / "other.tbl"
    table.write_text("a\tb\n1\t2\n")

    # Act and Assert
    with pytest.raises(InputError, match="not a MERLIN"):
        lod.read_lod_tables([table])


# The guard


def test_guard_finds_long_names_anywhere_and_short_names_as_words() -> None:
    # Arrange
    forbidden = {"NA12878", "ab"}

    # Act
    found = [
        guard.leaks("x NA12878y", forbidden),
        guard.leaks("a ab b", forbidden),
        guard.leaks("tab", forbidden),
    ]

    # Assert
    assert found == [[7], [2], []]


def test_guard_error_does_not_repeat_the_name() -> None:
    # Act and Assert
    with pytest.raises(InputError) as error:
        guard.check_redacted("has SecretName in it", {"SecretName"})
    assert "SecretName" not in str(error.value)


# The summary of a run


@dataclass(frozen=True)
class SummarisedRun:
    root: Path
    out: Path
    summary: str
    files: list[Path]
    """Every file and folder the user names: inputs, tables, the run and summary."""
    names: set[str]
    """Every family ID, individual ID and sample name of the run.

    The plain case has IIDs 1 to 14, which are also counts, so only the renamed case
    can test for IIDs.
    """


def rename(sim: Simulation, directory: Path, fid: str, prefix: str) -> Path:
    """The simulation's VCF and PED with a new family ID and IIDs; returns the PED."""
    mapping = {m.iid: f"{prefix}{m.iid}x" for m in MEMBERS}
    vcf_lines = sim.vcf.read_text().splitlines()
    renamed = []
    for line in vcf_lines:
        if line.startswith("#CHROM"):
            line = "\t".join(mapping.get(c, c) for c in line.split("\t"))
        renamed.append(line)
    (directory / "calls.vcf").write_text("\n".join(renamed) + "\n")
    lines = []
    for text in pedigree_text(sim.status[DOMINANT.name]).splitlines():
        _, iid, pid, mid, sex, status = text.split()
        lines.append(
            f"{fid} {mapping[iid]} {mapping.get(pid, 0)} {mapping.get(mid, 0)} "
            f"{sex} {status}\n"
        )
    ped = directory / "pedigree_in.ped"
    ped.write_text("".join(lines))
    return ped


def run_and_summarise(
    root: Path, sim: Simulation, *, fid: str | None, prefix: str | None, merlin: bool
) -> SummarisedRun:
    """`linkdatagen run`, MERLIN's scripts when asked, then `linkdatagen summary`."""
    root.mkdir()
    if prefix is None:
        ped = root / f"{STEM}.ped"
        ped.write_text(pedigree_text(sim.status[DOMINANT.name]))
        vcf = sim.vcf
        names = {"FAM", *(m.iid for m in MEMBERS)}
    else:
        assert fid is not None
        ped = rename(sim, root, fid, prefix)
        vcf = root / "calls.vcf"
        names = {fid, *(f"{prefix}{m.iid}x" for m in MEMBERS)}
    out = root / "results_folder"
    args = [
        "run", "--ped", str(ped), "--vcf", str(vcf), "--annot", str(sim.annot),
        "--pop", "ALL", "--out", str(out),
    ]  # fmt: skip
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, result.output
    tables = []
    if merlin:
        folder = out / "merlin"
        write_param_tables(folder, DOMINANT.model)
        for chrom in CHROMOSOME_PARTS:
            assert run_script(folder, f"merlin_{chrom}_{ped.stem}.in").returncode == 0
            tables.append(folder / f"merlin_{chrom}_{ped.stem}-parametric.tbl")
            tables.append(folder / f"merlin_{chrom}_{ped.stem}-nonparametric.tbl")
    target = root / "to_send.txt"
    summary_args = ["summary", str(out), "--out", str(target)]
    for table in tables:
        summary_args += ["--lod", str(table)]
    done = CliRunner().invoke(app, summary_args)
    assert done.exit_code == 0, done.output
    files = [ped, vcf, sim.annot, out, target, *tables]
    return SummarisedRun(root, out, target.read_text(), files, names)


@pytest.fixture(scope="module")
def simulation(tmp_path_factory: pytest.TempPathFactory) -> Simulation:
    return simulate(tmp_path_factory.mktemp("summary_sim"))


def have_merlin() -> bool:
    return all(shutil.which(tool) for tool in ("merlin", "minx", "pedwipe"))


@pytest.fixture(scope="module")
def plain(
    tmp_path_factory: pytest.TempPathFactory, simulation: Simulation
) -> SummarisedRun:
    root = tmp_path_factory.mktemp("plain") / "case"
    return run_and_summarise(
        root, simulation, fid=None, prefix=None, merlin=have_merlin()
    )


@pytest.fixture(scope="module")
def renamed(
    tmp_path_factory: pytest.TempPathFactory, simulation: Simulation
) -> SummarisedRun:
    root = tmp_path_factory.mktemp("renamed") / "case"
    return run_and_summarise(
        root, simulation, fid="Okonkwo", prefix="Patient", merlin=have_merlin()
    )


def words(text: str) -> set[str]:
    return set(re.findall(r"[A-Za-z0-9_.+\-]+", text))


def path_leaks(case: SummarisedRun) -> set[str]:
    """The paths, file names, stems and folder names of a run found in its summary.

    These are the root folder and its parents, and every file and folder the user
    names (`SummarisedRun.files`). A whole path is looked for anywhere in the text. A
    name is looked for as a whole word.
    """
    paths = {case.root, *case.root.parents, *case.files}
    names: set[str] = set()
    for path in paths:
        names |= {path.name, path.stem, *path.name.split(".")}
    tokens = words(case.summary)
    return {str(p) for p in paths if str(p) != "/" and str(p) in case.summary} | {
        n for n in names if len(n) >= 3 and n in tokens
    }


def test_summary_holds_no_sample_name_or_family_id(
    plain: SummarisedRun, renamed: SummarisedRun
) -> None:
    # Arrange
    cases = [plain, renamed]

    # Act
    found = {
        name
        for case in cases
        for name in case.names
        if not name.isdigit() and name in case.summary
    }

    # Assert
    assert found == set()


def test_summary_holds_no_input_or_output_path(
    plain: SummarisedRun, renamed: SummarisedRun
) -> None:
    # Arrange
    cases = [plain, renamed]

    # Act
    found = {item for case in cases for item in path_leaks(case)}

    # Assert
    assert found == set()


def test_summary_holds_no_marker_name(plain: SummarisedRun) -> None:
    # Arrange
    markers = (plain.out / "merlin" / f"merlin_1_{STEM}.map").read_text()
    marker = markers.splitlines()[1].split()[1]

    # Act
    found = marker in plain.summary

    # Assert
    assert not found


def test_summary_labels_match_for_the_same_pedigree_under_other_names(
    plain: SummarisedRun, renamed: SummarisedRun
) -> None:
    # Arrange
    def section(text: str, name: str) -> str:
        return text.split(f"## {name}\n")[1].split("\n\n")[0]

    # Act
    first = section(plain.summary, "individuals")
    second = section(renamed.summary, "individuals")

    # Assert
    assert first == second
    assert "F1.G2.7\tF1\t2\tno\tmale\tno\tyes\tF1.G0.4\tF1.G1.2" in first


def test_summary_has_counts_and_per_individual_tables(plain: SummarisedRun) -> None:
    # Act
    text = plain.summary

    # Assert
    assert "tool\tlinkdatagen " in text
    assert "markers_selected\t600" in text
    assert "individuals\t14" in text
    for name in ("mendel_errors", "sex_check", "population_fit", "chromosomes"):
        assert f"## {name}\n" in text
    assert "F1.G1.1\tmale\tmale\t" in text
    assert "1\tALL\t" in text


@needs_merlin
def test_summary_copies_the_lod_peak_from_the_merlin_tables(
    plain: SummarisedRun,
) -> None:
    # Arrange
    peaks = plain.summary.split("## lod_peaks\n")[1].splitlines()

    # Act
    best = [line.split("\t") for line in peaks if line.startswith("parametric")]

    # Assert
    assert ["parametric", "Rare_dominant", "1", "28.1", "2.4081"] in best
    assert "## lod_nonparametric\n" in plain.summary


def test_summary_is_the_same_when_made_twice(plain: SummarisedRun) -> None:
    # Arrange
    target = plain.root / "again.txt"

    # Act
    result = CliRunner().invoke(app, ["summary", str(plain.out), "--out", str(target)])

    # Assert
    assert result.exit_code == 0, result.output
    first = plain.summary.split("## lod_parametric")[0]
    assert target.read_text().split("## lod_parametric")[0].strip() == first.strip()


def test_summary_writes_nothing_when_a_name_would_leak(
    tmp_path: Path, simulation: Simulation
) -> None:
    # Arrange: a run folder called after a patient, which the summary also holds
    # as a word in its settings.
    run = run_and_summarise(
        tmp_path / "case", simulation, fid=None, prefix=None, merlin=False
    )
    folder = tmp_path / "markers_selected"
    shutil.copytree(run.out, folder)
    target = tmp_path / "leaky.txt"

    # Act
    result = CliRunner().invoke(app, ["summary", str(folder), "--out", str(target)])

    # Assert
    assert result.exit_code != 0
    assert not target.exists()
    assert "markers_selected" not in result.output.replace("\n", "")


def test_summary_needs_a_finished_run(tmp_path: Path) -> None:
    # Act
    result = CliRunner().invoke(app, ["summary", str(tmp_path)])

    # Assert
    assert result.exit_code != 0


def test_outputs_page_describes_every_section_of_the_summary(
    plain: SummarisedRun,
) -> None:
    # Arrange
    page = (Path(__file__).parents[1] / "docs" / "outputs.md").read_text()
    sections = re.findall(r"^## (\w+)$", plain.summary, flags=re.MULTILINE)

    # Act
    undocumented = [name for name in sections if f"`{name}`" not in page]

    # Assert
    assert "redacted_summary.txt" in page
    assert undocumented == []


def test_guard_ignores_short_folder_names_but_keeps_short_sample_names() -> None:
    # Arrange
    run_json = {"samples": ["ab"], "vcfs": ["/data/x/NA1.vcf.gz"]}

    # Act
    found = guard.identifiers(set(), run_json, [Path("run")])

    # Assert
    assert "run" not in found
    assert {"ab", "NA1.vcf.gz", "/data/x/NA1.vcf.gz"} <= found
