"""docs/models.md: its marked shell blocks run with MERLIN on the simulated family.

Each shell block on the page that has a comment above it, `<!-- models: run -->`, is
run as written, in order, in one shell in the `merlin/` folder that `linkdatagen run`
writes for the dominant simulated family (the folder the tutorial leaves behind). The
test checks that every block exits 0 and that the expected files appear. It does not
check LOD values: the models on the page are placeholders.

The run skips unless `merlin` and `pedwipe` (MERLIN 1.1.2) are on PATH.
"""

import re
import shutil
import subprocess
from pathlib import Path

import pytest
from simulate_family import pedigree_text, simulate
from typer.testing import CliRunner

from pylinkdatagen.cli import app

pytestmark = [pytest.mark.docs, pytest.mark.xdist_group("models_howto")]

ROOT = Path(__file__).parents[1]
PAGE = ROOT / "docs" / "models.md"
BLOCK = re.compile(
    r"<!-- models: (?P<kind>[\w-]+) -->\n```(?:sh|bash)\n(?P<code>.*?)```",
    re.DOTALL,
)
BLOCK_DONE = "BLOCK_DONE"

EXPECTED_FILES = (
    "param.tbl",
    "merlin_1_dominant.err",
    "merlin_1_dominant-parametric.tbl",
    "model1-parametric.tbl",
    "sexclasses-parametric.tbl",
    "liability-parametric.tbl",
    "models-parametric.tbl",
    "affected_only-parametric.tbl",
    "nonparametric/np-nonparametric.tbl",
    "merlin-00000077-00001-parametric.tbl",
    "merlin-00000077-00005-parametric.tbl",
)

needs_merlin = pytest.mark.skipif(
    any(shutil.which(tool) is None for tool in ("merlin", "pedwipe")),
    reason="needs merlin and pedwipe (MERLIN 1.1.2) on PATH",
)


def page_blocks() -> list[str]:
    """The code of every block marked `run`, in page order."""
    return [m["code"] for m in BLOCK.finditer(PAGE.read_text()) if m["kind"] == "run"]


def test_every_shell_block_is_marked_run() -> None:
    # Arrange
    text = PAGE.read_text()
    fences = len(re.findall(r"^```(?:sh|bash|shell|console|zsh)$", text, re.MULTILINE))

    # Act
    marked = len(page_blocks())

    # Assert
    assert fences > 0
    assert marked == fences


def test_page_has_no_em_dashes() -> None:
    # Arrange
    text = PAGE.read_text()

    # Act
    found = "—" in text

    # Assert
    assert not found


@pytest.fixture(scope="module")
def merlin_folder(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The `merlin/` folder of a `linkdatagen run` on the dominant family."""
    directory = tmp_path_factory.mktemp("models_howto")
    sim = simulate(directory)
    ped = directory / "dominant.ped"
    ped.write_text(pedigree_text(sim.status["dominant"]))
    out = directory / "run"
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
    return out


@pytest.fixture(scope="module")
def page_run(merlin_folder: Path) -> subprocess.CompletedProcess[str]:
    """Run the page's blocks once, from the folder above `run/merlin`."""
    parts = []
    for code in page_blocks():
        parts.append(code)
        parts.append(f"echo {BLOCK_DONE}\n")
    script = "set -euo pipefail\n" + "".join(parts)
    return subprocess.run(
        ["bash", "-c", script],
        cwd=merlin_folder.parent,
        capture_output=True,
        text=True,
        check=False,
    )


@needs_merlin
def test_every_block_exits_zero(page_run: subprocess.CompletedProcess[str]) -> None:
    # Arrange
    expected = len(page_blocks())

    # Act
    done = page_run.stdout.count(BLOCK_DONE)

    # Assert
    assert page_run.returncode == 0, page_run.stderr[-3000:]
    assert done == expected


@needs_merlin
def test_expected_output_files_appear(
    page_run: subprocess.CompletedProcess[str], merlin_folder: Path
) -> None:
    # Arrange
    merlin = merlin_folder / "merlin"

    # Act
    missing = [name for name in EXPECTED_FILES if not (merlin / name).is_file()]

    # Assert
    assert page_run.returncode == 0, page_run.stderr[-3000:]
    assert missing == []


def block_output(run: subprocess.CompletedProcess[str], needle: str) -> list[str]:
    """The stdout lines printed by the one page block whose code contains `needle`."""
    outputs = run.stdout.split(f"{BLOCK_DONE}\n")
    matches = [out for code, out in zip(page_blocks(), outputs) if needle in code]
    assert len(matches) == 1, needle
    return matches[0].splitlines()


def table_rows(path: Path) -> list[list[str]]:
    """Tab-separated rows of a MERLIN table."""
    return [line.split("\t") for line in path.read_text().splitlines()]


@needs_merlin
def test_every_model_file_was_recognised(
    page_run: subprocess.CompletedProcess[str],
) -> None:
    # Arrange
    out = page_run.stdout

    # Act
    counts = re.findall(r"(\d+) models recognized", out)

    # Assert
    assert counts == ["1", "1", "1", "3", "1"]


@needs_merlin
def test_no_option_is_undefined_and_no_error_is_reported(
    page_run: subprocess.CompletedProcess[str], merlin_folder: Path
) -> None:
    # Arrange
    merlin = merlin_folder / "merlin"
    outputs = list(merlin.rglob("*.out"))
    texts = [page_run.stdout, page_run.stderr]
    texts += [p.read_text() for p in outputs]

    # Act
    bad = [t for t in texts if "is undefined" in t or "Error:" in t]

    # Assert
    assert page_run.returncode == 0, page_run.stderr[-3000:]
    assert merlin / "nonparametric" / "np.out" in outputs
    assert bad == []


@needs_merlin
def test_error_check_ran_once(
    page_run: subprocess.CompletedProcess[str], merlin_folder: Path
) -> None:
    # Arrange
    merlin = merlin_folder / "merlin"

    # Act
    error_files = sorted(p.name for p in merlin.glob("*.err"))

    # Assert
    assert page_run.returncode == 0, page_run.stderr[-3000:]
    assert error_files == ["merlin_1_dominant.err"]


@needs_merlin
def test_nonparametric_folder_has_no_parametric_table(
    page_run: subprocess.CompletedProcess[str], merlin_folder: Path
) -> None:
    # Arrange
    folder = merlin_folder / "merlin" / "nonparametric"

    # Act
    parametric = list(folder.glob("*-parametric.tbl"))

    # Assert
    assert page_run.returncode == 0, page_run.stderr[-3000:]
    assert parametric == []


@needs_merlin
def test_nonparametric_table_has_exponential_columns_and_both_analyses(
    page_run: subprocess.CompletedProcess[str], merlin_folder: Path
) -> None:
    # Arrange
    table = merlin_folder / "merlin" / "nonparametric" / "np-nonparametric.tbl"
    rows = table_rows(table)

    # Act
    header, body = rows[0], rows[1:]
    analyses = {row[header.index("ANALYSIS")].split()[-1] for row in body}

    # Assert
    assert page_run.returncode == 0, page_run.stderr[-3000:]
    assert "ExLOD" in header
    assert "ExDELTA" in header
    assert header.count("PVALUE") == 2
    assert {"[ALL]", "[Pairs]"} <= analyses
    assert [row[:2] for row in body[:2]] == [["na", "na"]] * 2


@needs_merlin
def test_parametric_table_header_matches_the_page(
    page_run: subprocess.CompletedProcess[str],
) -> None:
    # Arrange
    printed = block_output(page_run, "--prefix model1 ")

    # Act
    header = printed[1].split("\t")

    # Assert
    assert printed[0].endswith("1 models recognized")
    assert len(printed) == 4
    assert header == ["CHR", "POS", "LABEL", "MODEL", "LOD", "ALPHA", "HLOD"]


@needs_merlin
def test_several_models_block_lists_every_label(
    page_run: subprocess.CompletedProcess[str],
) -> None:
    # Arrange
    printed = block_output(page_run, "cut -f4 models-parametric.tbl")

    # Act
    labels = printed[1:]

    # Assert
    assert printed[0].endswith("3 models recognized")
    assert labels == ["MODEL", "model1", "model2", "model3"]


@needs_merlin
def test_affected_only_ped_has_no_affection_value_one(
    page_run: subprocess.CompletedProcess[str], merlin_folder: Path
) -> None:
    # Arrange
    merlin = merlin_folder / "merlin"
    printed = block_output(page_run, "uniq -c")
    ped = (merlin / "affected_only.ped").read_text().splitlines()
    original = (merlin / "merlin_1_dominant.ped").read_text().splitlines()

    # Act
    counted = {line.split()[1]: int(line.split()[0]) for line in printed[:-1]}
    values = {line.split()[-1] for line in ped}

    # Assert
    assert "1" not in counted
    assert "1" not in values
    assert "2" in counted
    assert sum(counted.values()) == len(ped) == len(original)
    assert printed[-1].endswith("1 models recognized")


@needs_merlin
def test_simulation_block_lists_five_replicates_of_equal_length(
    page_run: subprocess.CompletedProcess[str],
) -> None:
    # Arrange
    printed = block_output(page_run, "--simulate")

    # Act
    listed = printed[:5]
    sizes = {line.split()[-1] for line in printed[5:]}

    # Assert
    assert len(printed) == 5 + 6
    assert listed == [f"merlin-00000077-{i:05d}-parametric.tbl" for i in range(1, 6)]
    assert len(sizes) == 1


def test_page_says_the_blocks_are_bash_and_misspelt_options_are_ignored() -> None:
    # Arrange
    text = PAGE.read_text()

    # Act
    mentions = ("bash arrays", "is undefined")

    # Assert
    assert all(phrase in text for phrase in mentions)


def run_merlin(folder: Path, args: list[str]) -> str:
    """Run MERLIN on the wiped dominant files in `folder` and return its output."""
    base = folder / "merlin_1_dominant"
    command = [
        "merlin",
        "-d", f"{base}.dat",
        "-p", f"{base}.ped",
        "-f", f"{base}.freq",
        "-m", f"{base}.map",
        "--smallswap", "--megabytes:9999", "--founders", "--grid", "0.3",
        *args,
    ]  # fmt: skip
    done = subprocess.run(
        command, cwd=folder, capture_output=True, text=True, check=False
    )
    assert done.returncode == 0, done.stdout[-2000:]
    return done.stdout


@pytest.fixture
def scratch(
    page_run: subprocess.CompletedProcess[str], merlin_folder: Path, tmp_path: Path
) -> Path:
    """A copy of the wiped files and `model1.tbl`, to run extra MERLIN commands in."""
    assert page_run.returncode == 0, page_run.stderr[-3000:]
    source = merlin_folder / "merlin"
    for name in ("dat", "ped", "freq", "map"):
        shutil.copy(source / f"merlin_1_dominant.{name}", tmp_path)
    shutil.copy(source / "model1.tbl", tmp_path)
    return tmp_path


@needs_merlin
def test_class_line_without_spaces_around_equals_is_rejected(scratch: Path) -> None:
    # Arrange
    model = "disease\t0.01\t*\tm\n SEX=FEMALE\t0.05,0.4,0.4\n OTHERWISE\t0.05,0.5,0.5\n"
    (scratch / "nospace.tbl").write_text(model)

    # Act
    out = run_merlin(scratch, ["--model", "nospace.tbl", "--tabulate"])

    # Assert
    assert "Can't condition on 'SEX=FEMALE'" in out
    assert "0 models recognized" in out
    assert re.search(r"^ +Input: +SEX=FEMALE.*\n +Error:", out, re.MULTILINE)


@needs_merlin
def test_class_and_blank_lines_are_not_counted_as_models(scratch: Path) -> None:
    # Arrange
    model = "disease 0.01 * m\nSEX = FEMALE 0.05,0.4,0.4\nELSE 0.05,0.5,0.5\n\n"
    (scratch / "classes.tbl").write_text(model)

    # Act
    out = run_merlin(scratch, ["--model", "classes.tbl", "--tabulate"])

    # Assert
    assert len(model.splitlines()) == 4
    assert "1 models recognized" in out


@needs_merlin
def test_parametric_pos_is_morgans_and_nonparametric_pos_is_cm(scratch: Path) -> None:
    # Arrange
    args = ["--model", "model1.tbl", "--npl", "--tabulate", "--prefix", "units"]

    # Act
    run_merlin(scratch, args)
    parametric = table_rows(scratch / "units-parametric.tbl")[1]
    nonparametric = table_rows(scratch / "units-nonparametric.tbl")[3]

    # Assert
    assert float(parametric[1]) * 100 == pytest.approx(float(parametric[2]), abs=0.01)
    assert float(nonparametric[1]) == pytest.approx(float(nonparametric[2]), abs=0.01)


@needs_merlin
@pytest.mark.parametrize(
    ("reruns", "name"),
    [
        ([], "same-parametric.tbl"),
        (["--reruns", "1"], "same-parametric.tbl"),
        (["--reruns", "2"], "merlin-00000077-00001-parametric.tbl"),
    ],
)
def test_simulation_table_name_depends_on_reruns(
    scratch: Path, reruns: list[str], name: str
) -> None:
    # Arrange
    args = ["--model", "model1.tbl", "--simulate", "-r", "77", "--tabulate"]
    args += ["--prefix", "same", *reruns]

    # Act
    run_merlin(scratch, args)

    # Assert
    assert (scratch / name).is_file()
    assert (scratch / "same-parametric.tbl").is_file() == (
        name == "same-parametric.tbl"
    )


@needs_merlin
def test_single_simulation_overwrites_real_table_with_same_prefix(
    scratch: Path,
) -> None:
    # Arrange
    run_merlin(scratch, ["--model", "model1.tbl", "--tabulate", "--prefix", "same"])
    real = (scratch / "same-parametric.tbl").read_text()

    # Act
    args = ["--model", "model1.tbl", "--simulate", "-r", "5", "--tabulate"]
    run_merlin(scratch, [*args, "--prefix", "same"])

    # Assert
    assert (scratch / "same-parametric.tbl").read_text() != real
