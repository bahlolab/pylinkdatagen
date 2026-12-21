"""Tests of the measurement, comparison and report helpers of scripts/benchmark.py."""

import argparse
import importlib.util
import json
import shutil
import subprocess
import sys
from pathlib import Path
from types import ModuleType

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "benchmark.py"


def load_benchmark() -> ModuleType:
    spec = importlib.util.spec_from_file_location("benchmark", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules["benchmark"] = module
    spec.loader.exec_module(module)
    return module


bench = load_benchmark()

GNU_TIME = """\
\tCommand being timed: "perl linkdatagen.pl"
\tUser time (seconds): 12.50
\tSystem time (seconds): 1.25
\tElapsed (wall clock) time (h:mm:ss or m:ss): 1:02.50
\tMaximum resident set size (kbytes): 2048
\tExit status: 0
"""


def test_parse_gnu_time_reads_wall_cpu_and_memory() -> None:
    # Arrange
    text = GNU_TIME

    # Act
    measure = bench.parse_gnu_time(text)

    # Assert
    assert measure.wall_s == 62.5
    assert measure.cpu_s == 13.75
    assert measure.max_rss_bytes == 2048 * 1024
    assert measure.ok


def test_parse_gnu_time_marks_a_failed_command() -> None:
    # Arrange
    text = GNU_TIME.replace("Exit status: 0", "Exit status: 2")

    # Act
    measure = bench.parse_gnu_time(text)

    # Assert
    assert not measure.ok


def test_parse_gnu_time_rejects_text_without_the_fields() -> None:
    # Arrange, Act, Assert
    with pytest.raises(ValueError, match="Elapsed"):
        bench.parse_gnu_time("User time (seconds): 1\n")


@pytest.mark.parametrize(
    ("text", "seconds"), [("0:01.50", 1.5), ("1:00:05", 3605.0), ("2:30", 150.0)]
)
def test_parse_elapsed_reads_both_time_formats(text: str, seconds: float) -> None:
    # Arrange, Act
    parsed = bench.parse_elapsed(text)

    # Assert
    assert parsed == seconds


def test_summarize_gives_median_and_range() -> None:
    # Arrange
    values = [3.0, 1.0, 2.0]

    # Act
    summary = bench.summarize(values)

    # Assert
    assert summary == {"median": 2.0, "min": 1.0, "max": 3.0}


def test_measure_command_records_time_and_memory_of_the_child(tmp_path: Path) -> None:
    # Arrange
    code = "x = bytearray(60_000_000); import time; time.sleep(0.2)"

    # Act
    measure = bench.measure_command(
        [sys.executable, "-c", code], tmp_path, tmp_path / "log.txt"
    )

    # Assert
    assert measure.ok
    assert measure.wall_s >= 0.2
    assert measure.max_rss_bytes > 60_000_000


def test_measure_command_marks_a_failing_child(tmp_path: Path) -> None:
    # Arrange
    argv = [sys.executable, "-c", "raise SystemExit(3)"]

    # Act
    measure = bench.measure_command(argv, tmp_path, tmp_path / "log.txt")

    # Assert
    assert not measure.ok


def write_outputs(folder: Path, files: dict[str, str]) -> dict[str, Path]:
    for name, text in files.items():
        path = folder / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
    return bench.port_outputs(folder)


def test_compare_outputs_reports_same_for_identical_files(tmp_path: Path) -> None:
    # Arrange
    files = {"MendelErrors.txt": "a\n", "plink/plink.ped": "b\n"}
    theirs = write_outputs(tmp_path / "r997", files)
    ours = write_outputs(tmp_path / "port", files)

    # Act
    result = bench.compare_outputs(theirs, ours)

    # Assert
    assert result["status"] == "same"
    assert result["files_compared"] == 2


def test_compare_outputs_exempts_only_the_listed_files(tmp_path: Path) -> None:
    # Arrange
    theirs = write_outputs(
        tmp_path / "r997",
        {
            "selectedSNPs.txt": "a\nb\n",
            "genotypeCallRateHomHetMiss.txt": "x\n",
            "chrX_SNPs.txt": "c\n",
        },
    )
    ours = write_outputs(
        tmp_path / "port",
        {
            "selectedSNPs.txt": "b\na\n",
            "genotypeCallRateHomHetMiss.txt": "y\n",
            "run.json": "{}",
        },
    )

    # Act
    result = bench.compare_outputs(theirs, ours)

    # Assert
    assert result["status"] == "exempt"
    assert result["exempt"] == {
        "selectedSNPs.txt": 50,
        "genotypeCallRateHomHetMiss.txt": 45,
    }
    assert result["unexpected"] == []


def test_compare_outputs_fails_when_selected_markers_differ(tmp_path: Path) -> None:
    # Arrange
    theirs = write_outputs(tmp_path / "r997", {"selectedSNPs.txt": "a\nb\n"})
    ours = write_outputs(tmp_path / "port", {"selectedSNPs.txt": "a\nc\n"})

    # Act
    result = bench.compare_outputs(theirs, ours)

    # Assert
    assert result["unexpected"] == ["selectedSNPs.txt"]


@pytest.mark.parametrize(
    "name", ["plink/plink.map", "orderedSNPs.txt", "MendelErrors.txt"]
)
def test_compare_outputs_fails_on_any_other_changed_file(
    tmp_path: Path, name: str
) -> None:
    # Arrange
    theirs = write_outputs(tmp_path / "r997", {name: "a\n"})
    ours = write_outputs(tmp_path / "port", {name: "b\n"})

    # Act
    result = bench.compare_outputs(theirs, ours)

    # Assert
    assert result["status"] == "unexpected"
    assert result["unexpected"] == [name]


def test_compare_outputs_fails_on_a_missing_or_extra_file(tmp_path: Path) -> None:
    # Arrange
    theirs = write_outputs(tmp_path / "r997", {"MendelErrors.txt": "a\n", "x.txt": "1"})
    ours = write_outputs(tmp_path / "port", {"MendelErrors.txt": "a\n", "y.txt": "2"})

    # Act
    result = bench.compare_outputs(theirs, ours)

    # Assert
    assert result["status"] == "unexpected"
    assert result["unexpected"] == ["only in r997: x.txt", "only in linkdatagen: y.txt"]


def test_compare_outputs_checks_a_readme_against_the_r997_text(tmp_path: Path) -> None:
    # Arrange
    theirs = write_outputs(tmp_path / "r997", {"merlin/README.txt": "r997 text\n"})
    ours = write_outputs(tmp_path / "port", {"merlin/README.txt": "other text\n"})

    # Act
    result = bench.compare_outputs(theirs, ours)

    # Assert
    assert result["unexpected"] == ["merlin/README.txt"]


def test_count_differing_counts_shared_files_that_differ(tmp_path: Path) -> None:
    # Arrange
    theirs = write_outputs(tmp_path / "r997", {"a": "1", "b": "1", "c": "1"})
    ours = write_outputs(tmp_path / "port", {"a": "1", "b": "2", "d": "9"})

    # Act
    count = bench.count_differing(theirs, ours)

    # Assert
    assert count == 1


def test_output_digest_ignores_run_json(tmp_path: Path) -> None:
    # Arrange
    one = write_outputs(tmp_path / "one", {"a.txt": "x", "run.json": "1"})
    two = write_outputs(tmp_path / "two", {"a.txt": "x", "run.json": "2"})

    # Act
    digests = (bench.output_digest(one), bench.output_digest(two))

    # Assert
    assert digests[0] == digests[1]


def results_fixture() -> dict:
    def summary(a: float) -> dict:
        return {"median": a, "min": a - 1, "max": a + 1}

    def program(wall: float) -> dict:
        return {
            "wall_s": summary(wall),
            "cpu_s": summary(wall),
            "max_rss_bytes": summary(2 * 2**20),
        }

    return {
        "suite": "small",
        "repeat": 3,
        "host": {
            "date": "2026-01-01T00:00:00+00:00",
            "cpu": "Test CPU",
            "cores": 4,
            "memory_bytes": 8 * 2**30,
            "os": "Linux 6 x86_64",
            "work_filesystem": "ext4",
            "python": "3.12",
            "polars": "1",
            "numpy": "2",
            "cyvcf2": "0.3",
            "linkdatagen": "0.3.0",
            "git_commit": "abc",
        },
        "container": {
            "engine_version": "podman version 5",
            "image": "img",
            "image_id": "id",
            "image_digest": "sha256:dd",
            "memory_limit": "none",
        },
        "container_start_s": [0.25, 0.3, 0.2],
        "cases": [
            {
                "name": "famA",
                "r997": program(10.0),
                "linkdatagen": program(5.0),
                "comparison": {
                    "status": "exempt",
                    "files_compared": 10,
                    "files_identical": 8,
                    "exempt": {"selectedSNPs.txt": 50, "MendelErrorsPerSNP.txt": 49},
                    "default_run_files_differing": 7,
                    "unexpected": [],
                },
                "output_digest": "ff",
                "ok": True,
            }
        ],
        "inputs": {"famA.ped": "aa"},
    }


def test_render_report_puts_the_programs_and_ratio_side_by_side() -> None:
    # Arrange
    results = results_fixture()

    # Act
    text = bench.render_report(results)

    # Assert
    assert "| famA | r997 | 10.0 (9.0 to 11.0) |" in text
    assert "| famA | linkdatagen | 5.0 (4.0 to 6.0) |" in text
    assert "| famA | 2.0 | 2.0 | 1.0 |" in text
    assert "8 of 10 files identical, 2 exempt" in text
    assert "Entry 50: selectedSNPs.txt" in text
    assert "differs from r997-tiebreak in 7 files (entry 4)" in text
    assert "Time to start an empty container: 0.25 (0.20 to 0.30) s" in text
    assert "Test CPU, 4 cores, 8.0 GiB" in text
    assert "`famA.ped`: `aa`" in text
    assert "every output matches the known state" in text


def test_render_report_names_the_failed_family() -> None:
    # Arrange
    results = results_fixture()
    results["cases"][0]["ok"] = False
    results["cases"][0]["comparison"]["status"] = "unexpected"
    results["cases"][0]["comparison"]["unexpected"] = ["MendelErrors.txt"]

    # Act
    text = bench.render_report(results)

    # Assert
    assert "FAILED for famA" in text
    assert "UNEXPECTED: MendelErrors.txt" in text


def test_report_command_rewrites_report_md_from_results_json(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "results.json").write_text(json.dumps(results_fixture()))
    args = bench.argparse.Namespace(folder=str(tmp_path))

    # Act
    code = bench.report_command(args)

    # Assert
    assert code == 0
    assert "# Benchmark: small suite" in (tmp_path / "report.md").read_text()


def test_git_commit_ignores_git_environment_variables(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    # Arrange
    monkeypatch.setenv("GIT_DIR", str(tmp_path / "nowhere"))

    # Act
    commit = bench.git_commit()

    # Assert
    assert commit == "unknown" or len(commit.removesuffix("-dirty")) == 40


def test_container_starts_and_runs_a_command(tmp_path: Path) -> None:
    # Arrange
    engine = shutil.which("podman")
    if not engine:
        pytest.skip("no podman")
    if subprocess.run(
        [engine, "image", "inspect", bench.IMAGE], check=False, capture_output=True
    ).returncode:
        pytest.skip("no oracle image; see tests/oracle/README.md")

    # Act
    times = bench.time_container_start(engine, 1, tmp_path)

    # Assert
    assert len(times) == 1 and times[0] > 0


@pytest.mark.parametrize("text", ["0", "-1"])
def test_repeat_below_one_is_refused(text: str) -> None:
    # Arrange
    def call() -> int:
        return bench.positive_int(text)

    # Act and Assert
    with pytest.raises(argparse.ArgumentTypeError, match="at least 1"):
        call()
