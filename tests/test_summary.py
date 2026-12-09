"""`linkdatagen summary`: a run summary with no names, family IDs or paths."""

import json
import re
import shutil
from collections.abc import Callable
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
from pylinkdatagen.summary.pipeline import (
    NUMBER,
    RELATEDNESS_COLUMNS,
    RELATIONSHIPS,
    build_summary,
    cell_number,
    choice,
    known_populations,
    population_cell,
    population_section,
    relatedness_section,
    settings_section,
    sex_flag_word,
)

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
    assert (first.model, first.values) == ("model1", ("-4.4096",))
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


def test_every_model_name_is_replaced_in_order_of_first_appearance(
    tmp_path: Path,
) -> None:
    # Arrange
    table = tmp_path / "t-parametric.tbl"
    table.write_text(PARAMETRIC.replace("Rare_dominant", "rs429358_dom"))

    # Act
    rows = lod.read_lod_tables([table])

    # Assert
    assert {r.model for r in rows} == {"model1", "model2"}
    assert "rs429358" not in repr(rows)
    assert next(r for r in rows if r.chrom == "2").model == "model2"


def test_a_nonparametric_table_without_exlod_gives_na(tmp_path: Path) -> None:
    # Arrange: MERLIN writes the exact columns only with --exp.
    table = tmp_path / "t-nonparametric.tbl"
    table.write_text(
        "CHR\tPOS\tLABEL\tANALYSIS\tZSCORE\tDELTA\tLOD\tPVALUE\n"
        "1\t1.100\t1.100\tdisease [Pairs]\t-0.563\t-0.352\t-0.079\t0.7262\n"
    )

    # Act
    rows = lod.read_lod_tables([table])

    # Assert
    assert rows[0].values == ("-0.563", "-0.079", "NA")


def test_a_table_without_a_required_column_is_an_input_error(tmp_path: Path) -> None:
    # Arrange
    table = tmp_path / "t-parametric.tbl"
    table.write_text("CHR\tLABEL\tMODEL\tLOD\n1\tx\tm\t0\n")

    # Act and Assert
    with pytest.raises(InputError, match="no POS column"):
        lod.read_lod_tables([table])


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


def test_guard_finds_long_names_in_a_cell_and_short_names_as_the_whole_cell() -> None:
    # Arrange
    forbidden = {"na12878", "ab", "1"}

    # Act
    found = [
        guard.leaks(["xNA12878y"], forbidden),
        guard.leaks(["AB"], forbidden),
        guard.leaks(["tab", "abc", "10"], forbidden),
        guard.leaks(["1"], forbidden),
    ]

    # Assert
    assert found == [[7], [2], [], [1]]


def test_guard_error_does_not_repeat_the_name() -> None:
    # Act and Assert
    with pytest.raises(InputError) as error:
        guard.check_redacted(["SecretName"], {"secretname"})
    assert "SecretName" not in str(error.value)


def test_guard_identifiers_hold_names_and_file_names_but_not_folders() -> None:
    # Arrange
    run_json = {"samples": ["Ab"], "vcfs": ["/data/GRCh38/NA1.vcf.gz"]}

    # Act
    found = guard.identifiers({"F1"}, run_json, [Path("/data/lod/t.tbl")])

    # Assert
    assert found == {"f1", "ab", "na1.vcf.gz", "/data/grch38/na1.vcf.gz", "t.tbl"}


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


def rename(
    sim: Simulation, directory: Path, fid: str, name_of: Callable[[str], str]
) -> Path:
    """The simulation's VCF and PED with a new family ID and IIDs; returns the PED."""
    mapping = {m.iid: name_of(m.iid) for m in MEMBERS}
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
    root: Path,
    sim: Simulation,
    *,
    fid: str | None,
    name_of: Callable[[str], str] | None,
    merlin: bool,
) -> SummarisedRun:
    """`linkdatagen run`, MERLIN's scripts when asked, then `linkdatagen summary`."""
    root.mkdir(parents=True)
    if name_of is None:
        ped = root / f"{STEM}.ped"
        ped.write_text(pedigree_text(sim.status[DOMINANT.name]))
        vcf = sim.vcf
        names = {"FAM", *(m.iid for m in MEMBERS)}
    else:
        assert fid is not None
        ped = rename(sim, root, fid, name_of)
        vcf = root / "calls.vcf"
        names = {fid, *(name_of(m.iid) for m in MEMBERS)}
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
        root, simulation, fid=None, name_of=None, merlin=have_merlin()
    )


@pytest.fixture(scope="module")
def renamed(
    tmp_path_factory: pytest.TempPathFactory, simulation: Simulation
) -> SummarisedRun:
    root = tmp_path_factory.mktemp("renamed") / "case"
    return run_and_summarise(
        root,
        simulation,
        fid="Okonkwo",
        name_of=lambda iid: f"Patient{iid}x",
        merlin=have_merlin(),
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
    assert ["parametric", "model1", "1", "28.1", "2.4081"] in best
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


def copy_run(case: SummarisedRun, destination: Path) -> Path:
    """A copy of a finished run folder that a test can damage."""
    shutil.copytree(case.out, destination)
    return destination


def test_summary_writes_nothing_when_a_copied_cell_holds_a_name(
    tmp_path: Path, plain: SummarisedRun
) -> None:
    # Arrange: the population name, which is copied, is also the family ID.
    folder = copy_run(plain, tmp_path / "run")
    record = json.loads((folder / "run.json").read_text())
    record["population"] = "FAM"
    (folder / "run.json").write_text(json.dumps(record))
    target = tmp_path / "leaky.txt"

    # Act
    result = CliRunner().invoke(app, ["summary", str(folder), "--out", str(target)])

    # Assert
    assert result.exit_code != 0
    assert not target.exists()
    assert "FAM" not in result.output.replace("\n", "")


def test_summary_is_written_for_ids_that_match_its_own_words(
    tmp_path: Path, simulation: Simulation
) -> None:
    # Arrange: IDs that collide with labels and headers, and a run folder under
    # folders that are called like the build and the program.
    taken = {
        "1": "father",
        "2": "mother",
        "3": "child",
        "4": "G0",
        "5": "no",
        "6": "na",
    }
    root = tmp_path / "data" / "GRCh38" / "linkdatagen" / "case"

    # Act
    case = run_and_summarise(
        root,
        simulation,
        fid="F1",
        name_of=lambda iid: taken.get(iid, iid),
        merlin=False,
    )

    # Assert
    assert "F1.G0.1" in case.summary
    section = case.summary.split("## individuals\n")[1].split("\n\n")[0]
    assert all(line.startswith("F1.G") for line in section.splitlines()[1:])


def test_summary_reads_the_relationship_words_of_the_relatedness_table() -> None:
    # Arrange
    words_in_table = ["full siblings", "first degree", "second degree", "third degree"]

    # Act
    mapped = [choice(word, RELATIONSHIPS) for word in words_in_table]

    # Assert
    assert mapped == words_in_table
    assert choice("Jane Doe", RELATIONSHIPS) == "other"


def test_sex_check_says_unknown_for_an_ungenotyped_individual_of_unknown_sex() -> None:
    # Act
    found = [
        sex_flag_word("recorded sex is unknown (not genotyped)"),
        sex_flag_word("recorded sex is unknown; sex cannot be inferred"),
        sex_flag_word("not checked: too few calls"),
        sex_flag_word("ok"),
    ]

    # Assert
    assert found == ["unknown", "flagged", "not checked", "ok"]


def test_a_copied_rank_is_a_number(tmp_path: Path, plain: SummarisedRun) -> None:
    # Arrange
    folder = copy_run(plain, tmp_path / "run")
    path = folder / "populationFit.txt"
    lines = path.read_text().splitlines()
    cells = lines[1].split("\t")
    cells[0] = "Jane"
    path.write_text("\n".join([lines[0], "\t".join(cells), *lines[2:]]) + "\n")

    # Act
    rows = population_section(folder, {"ALL"}).rows

    # Assert
    assert rows[0][0] == "NA"


@pytest.mark.parametrize("damage", ["json", "list", "column"])
def test_a_damaged_or_older_run_folder_is_an_input_error(
    tmp_path: Path, plain: SummarisedRun, damage: str
) -> None:
    # Arrange
    folder = copy_run(plain, tmp_path / "run")
    if damage == "json":
        (folder / "run.json").write_text("{not json")
    elif damage == "list":
        (folder / "run.json").write_text("[1, 2]")
    else:
        path = folder / "MendelErrorsPerSample.txt"
        text = path.read_text().replace("ME_Rate", "Rate", 1)
        path.write_text(text)
    target = tmp_path / "out.txt"

    # Act
    result = CliRunner().invoke(app, ["summary", str(folder), "--out", str(target)])

    # Assert
    assert result.exit_code == 2
    assert isinstance(result.exception, SystemExit)
    assert not target.exists()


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


def test_summary_is_written_when_a_short_id_equals_a_population_code(
    tmp_path: Path, simulation: Simulation
) -> None:
    # Arrange: the family ID is ALL, which is the annotation's own population.
    root = tmp_path / "case"

    # Act
    case = run_and_summarise(
        root, simulation, fid="ALL", name_of=lambda iid: f"Patient{iid}x", merlin=False
    )

    # Assert
    section = case.summary.split("## population_fit\n")[1].split("\n\n")[0]
    assert section.splitlines()[1].split("\t")[1] == "ALL"


def test_a_population_that_is_not_the_annotations_is_still_guarded(
    tmp_path: Path, plain: SummarisedRun
) -> None:
    # Arrange: the chosen population is not in the annotation, and is a family ID.
    folder = copy_run(plain, tmp_path / "run")
    record = json.loads((folder / "run.json").read_text())
    record["population"] = "FAM"
    record["annotation"]["populations"] = "ALL,CHB"
    (folder / "run.json").write_text(json.dumps(record))
    target = tmp_path / "leaky.txt"

    # Act
    result = CliRunner().invoke(app, ["summary", str(folder), "--out", str(target)])

    # Assert
    assert result.exit_code != 0
    assert not target.exists()


def test_known_populations_are_fixed_codes_in_the_annotation() -> None:
    # Act: XYZ is in the header, but a custom column name is run text
    listed = known_populations({"annotation": {"populations": "ALL,XYZ"}})
    fixed = known_populations({})

    # Assert
    assert listed == {"ALL"}
    assert {"CHB", "FIN", "CEU", "MXL"} <= fixed
    assert population_cell("FIN", fixed) == "FIN"
    assert isinstance(population_cell("Jane", fixed), guard.Copied)


def test_a_relatedness_table_left_by_an_earlier_run_is_not_read(
    tmp_path: Path, plain: SummarisedRun
) -> None:
    # Arrange: the run says the check was off, but an old table names a stranger.
    folder = copy_run(plain, tmp_path / "run")
    record = json.loads((folder / "run.json").read_text())
    record["relatedness"] = {"policy": "off", "status": "off", "flagged": []}
    (folder / "run.json").write_text(json.dumps(record))
    header = "\t".join(RELATEDNESS_COLUMNS)
    stale = "\t".join(["Gone", "Nobody", "Gone", "Else", "Yes", *["x"] * 6])
    (folder / "relatedness.txt").write_text(f"{header}\n{stale}\n")

    # Act
    sections = relatedness_section(folder, {}, record)

    # Assert
    assert sections[1].name == "relatedness_flagged"
    assert sections[1].rows == []
    assert ("state", "off") in sections[0].rows


def test_quote_characters_in_tables_do_not_swallow_rows(
    tmp_path: Path, simulation: Simulation
) -> None:
    # Arrange: IIDs and a model label that start with a double quote.
    table = tmp_path / "t-parametric.tbl"
    table.write_text(
        "CHR\tPOS\tLABEL\tMODEL\tLOD\tALPHA\tHLOD\n"
        '1\t0.0110\t"m1\t"model a\t1.5\t0\t0\n'
        '1\t0.0200\tm2\t"model a\t2.5\t0\t0\n'
        "2\t0.0100\tm3\tplain\t0.5\t0\t0\n"
    )
    case = run_and_summarise(
        tmp_path / "case",
        simulation,
        fid="Quoted",
        name_of=lambda iid: f'"P{iid}',
        merlin=False,
    )

    # Act
    rows = lod.read_lod_tables([table])

    # Assert
    assert [(r.chrom, r.model) for r in rows] == [
        ("1", "model1"),
        ("1", "model1"),
        ("2", "model2"),
    ]
    individuals = case.summary.split("## individuals\n")[1].split("\n\n")[0]
    assert len(individuals.splitlines()) == len(MEMBERS) + 1
    assert '"' not in case.summary


def test_a_short_row_in_a_run_table_is_an_input_error(
    tmp_path: Path, plain: SummarisedRun
) -> None:
    # Arrange
    folder = copy_run(plain, tmp_path / "run")
    path = folder / "MendelErrorsPerSample.txt"
    lines = path.read_text().splitlines()
    lines[1] = "\t".join(lines[1].split("\t")[:2])
    path.write_text("\n".join(lines) + "\n")

    # Act and Assert
    with pytest.raises(InputError, match="fewer cells"):
        build_summary(folder, [])


@pytest.mark.parametrize(
    ("tool", "kept"),
    [
        ("linkdatagen 0.3.1", True),
        ("linkdatagen 1.0.0rc1", True),
        ("linkdatagen 0.3.1.dev4+g1a2b3c", False),
        ("linkdatagen 0.3.1 Jane Doe", False),
        ("linkdatagen 0.3.1\n", False),
        ("linkdatagen 1x", False),
    ],
)
def test_the_tool_version_must_be_a_pep_440_version(tool: str, kept: bool) -> None:
    # Act
    found = settings_section({"tool": tool}).rows[0][1]

    # Assert
    assert (found == tool) is kept


def test_a_word_with_a_final_newline_is_not_a_plain_word() -> None:
    # Act
    cells = [population_cell("ALL\n", set()), choice("ALL\n", ["ALL"])]
    numbers = [NUMBER.fullmatch("1\n"), lod.NUMBER.fullmatch("1\n"), cell_number("1")]

    # Assert
    assert cells == ["redacted", "other"]
    assert numbers == [None, None, "1"]
