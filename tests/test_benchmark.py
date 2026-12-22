"""Tests of the measurement, comparison and report helpers of scripts/benchmark.py."""

import argparse
import gzip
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
            "image_arch": "arm64",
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


# --- vcf suite --------------------------------------------------------------------


def fake_prepared(root: Path) -> Path:
    """A prepared folder of the vcf suite with tiny files."""
    prep = root / "benchmark" / "vcf"
    for sub in ("annot/reader", "vcf", "fields"):
        (prep / sub).mkdir(parents=True)
    (prep / "annot" / "annotHapMap2U.txt").write_text("u\n")
    (prep / "annot" / "reader" / "annotHapMap2U.txt").write_text("r\n")
    (prep / "ceu_trio.ws").write_text("1 2 3\n")
    for sample in bench.HG19_SAMPLES:
        with gzip.open(prep / "vcf" / f"{sample}.vcf.gz", "wt") as handle:
            handle.write(f"##fileformat=VCFv4.2\n#CHROM\t{sample}\n")
    annotation = prep / "annot" / bench.cut_name(("22", "X"))
    annotation.write_text("a\n")
    manifest = {
        "annotation": str(annotation),
        "annotation_sha256": "cut",
        "release_annotation": "release.tsv.gz",
        "release_annotation_sha256": "release",
        "vcf_sha256": {s: f"records-{s}" for s in bench.HG19_SAMPLES},
    }
    (prep / bench.VCF_MANIFEST).write_text(json.dumps(manifest))
    return prep


def test_windows_cover_a_contig_once_with_a_short_last_window() -> None:
    # Arrange
    length = 12

    # Act
    found = bench.windows(length, step=5)

    # Assert
    assert found == [(1, 5), (6, 10), (11, 12)]


def test_combine_measures_adds_times_and_takes_the_largest_memory() -> None:
    # Arrange
    steps = [bench.Measure(1.0, 0.5, 100), bench.Measure(2.0, 1.5, 300, ok=False)]

    # Act
    combined = bench.combine_measures(steps)

    # Assert
    assert combined == bench.Measure(3.0, 2.0, 300, ok=False)


def test_check_mq_dp_stops_when_no_record_has_mq_or_dp() -> None:
    # Arrange
    good, bad = ["60\t12", "40\t8"], [".\t12", ".\t8"]

    # Act
    bench.check_mq_dp(good)

    # Assert
    with pytest.raises(SystemExit, match="INFO/MQ"):
        bench.check_mq_dp(bad)
    with pytest.raises(SystemExit, match="INFO/MQ"):
        bench.check_mq_dp([])


def test_check_bam_header_accepts_hs37d5_and_refuses_other_references() -> None:
    # Arrange
    lengths = {"22": 100, "X": 200}
    header = "@SQ\tSN:22\tLN:100\n@SQ\tSN:X\tLN:200\n@SQ\tSN:hs37d5\tLN:5\n"

    # Act
    bench.check_bam_header(header, lengths, ("22", "X"))

    # Assert
    with pytest.raises(SystemExit):
        bench.check_bam_header(header.replace("hs37d5", "other"), lengths, ("22", "X"))
    with pytest.raises(SystemExit):
        bench.check_bam_header(header.replace("LN:200", "LN:201"), lengths, ("22", "X"))
    with pytest.raises(SystemExit):
        bench.check_bam_header(
            header.replace("SN:22", "SN:chr22"), lengths, ("22", "X")
        )


def test_require_tools_names_the_missing_program() -> None:
    # Arrange, Act, Assert
    with pytest.raises(SystemExit, match="no-such-program-xyz"):
        bench.require_tools(["no-such-program-xyz"])


def test_vcf_suite_asks_for_the_preparation_when_it_is_missing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path))

    # Act, Assert
    with pytest.raises(SystemExit, match="prepare --suite vcf"):
        bench.trio_suite(bench.VCF_SUITE)


def test_vcf_suite_returns_one_case_from_the_prepared_folder(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path))
    prep = fake_prepared(tmp_path)

    # Act
    cases = bench.trio_suite(bench.VCF_SUITE)

    # Assert
    assert [c.name for c in cases] == ["ceu_trio_22_X"]
    assert cases[0].prep == prep
    assert cases[0].calls == prep / "vcf"
    assert cases[0].source_annot == prep / "annot" / bench.cut_name(("22", "X"))


def test_vcf_suite_names_a_test_mode_input(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path))
    manifest = fake_prepared(tmp_path) / bench.VCF_MANIFEST
    prepared = json.loads(manifest.read_text())
    manifest.write_text(json.dumps({**prepared, "test_regions": [["22", 1, 2]]}))

    # Act
    cases = bench.trio_suite(bench.VCF_SUITE)

    # Assert
    assert [c.name for c in cases] == ["ceu_trio_test_regions"]


def test_port_vcf_argv_gives_one_vcf_option_for_each_file(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path))
    fake_prepared(tmp_path)
    case = bench.trio_suite(bench.VCF_SUITE)[0]

    # Act
    argv = bench.port_vcf_argv(case, tmp_path / "out")

    # Assert
    assert argv.count("--vcf") == 3
    assert argv[argv.index("--regions") + 1] == "22,X"
    assert [a for a in argv if a.endswith("NA12878.vcf.gz")]


def test_r997_vcf_scripts_run_the_reader_then_the_linkage_program(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path))
    fake_prepared(tmp_path)
    case = bench.trio_suite(bench.VCF_SUITE)[0]

    # Act
    reader = bench.r997_vcf_reader_script(case, "r997")
    linkage = bench.r997_vcf_linkage_script(case, "r997")

    # Assert
    assert "/opt/ldg/r997/vcf2linkdatagen.pl" in reader
    assert "-vc ug" in reader
    assert "/opt/ldg/r997/linkdatagen.pl" in linkage
    assert "-data m" in linkage
    assert "-callFile calls.brlmm" in linkage


def test_prepare_vcf_case_writes_plain_text_vcfs_and_the_id_list(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path / "cache"))
    fake_prepared(tmp_path / "cache")
    case = bench.trio_suite(bench.VCF_SUITE)[0]

    # Act
    bench.prepare_vcf_case(case, tmp_path / "work")

    # Assert
    setup = tmp_path / "work" / "setup" / "ceu_trio_22_X"
    assert (setup / "vcf" / "NA12891.vcf").read_text().startswith("##fileformat")
    assert (setup / "ids.txt").read_text().splitlines() == [
        f"/work/vcf/{s}.vcf" for s in bench.HG19_SAMPLES
    ]
    assert (setup / "annot" / "reader" / "annotHapMap2U.txt").is_file()


def test_input_checksums_read_the_vcf_digests_from_the_manifest(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path / "cache"))
    monkeypatch.setenv("PATH", "")
    fake_prepared(tmp_path / "cache")
    case = bench.trio_suite(bench.VCF_SUITE)[0]

    # Act
    sums = bench.input_checksums([case], tmp_path / "work")

    # Assert
    assert sums["NA12891.vcf.gz (records, without the header)"] == "records-NA12891"
    assert sums["release.tsv.gz (release file, before the cut)"] == "release"
    assert bench.cut_name(("22", "X")) in sums


def test_count_output_lines_counts_each_kind_of_line() -> None:
    # Arrange
    report = (
        "same: a\nsame after normalising: b (x)\nknown divergence: c (d)\n"
        "    < indented line\nDIFF: e (3 lines)\nDIFF: f (1 lines)\nr997 only: g\n"
    )

    # Act
    counts = bench.count_output_lines(report)

    # Assert
    assert counts == {
        "same after normalising": 1,
        "same": 1,
        "known divergence": 1,
        "DIFF": 2,
        "r997 only": 1,
    }


def test_render_report_describes_the_output_comparison_of_a_vcf_case() -> None:
    # Arrange
    results = results_fixture()
    results["suite"] = "vcf"
    results["cases"][0]["comparison"] = {
        "kind": "vcf",
        "status": "exempt",
        "unexpected": [],
        "readers_ok": True,
        "output_lines": {
            "same": 20,
            "same after normalising": 30,
            "known divergence": 2,
            "DIFF": 21,
            "r997 only": 1,
        },
        "report_folder": "reports/famA",
    }

    # Act
    text = bench.render_report(results)

    # Assert
    assert "readers agree; outputs: 20 same, 30 same after normalising" in text
    assert "21 DIFF" in text
    assert "`reports/famA`" in text
    assert "Entry 50" not in text


def test_parse_test_region_reads_a_region_and_refuses_other_text() -> None:
    # Arrange, Act
    region = bench.parse_test_region("X:20000000-20050000")

    # Assert
    assert region == ("X", 20000000, 20050000)
    for bad in ("chr1:5-10", "22:10-5", "22"):
        with pytest.raises(bench.argparse.ArgumentTypeError):
            bench.parse_test_region(bad)


def test_read_windows_limits_the_read_to_the_test_regions() -> None:
    # Arrange
    limit = [("22", 1000, 1011), ("X", 50, 60)]

    # Act
    on_22 = bench.read_windows("22", 10**8, limit)
    whole = bench.read_windows("22", 12, None)

    # Assert
    assert on_22 == [(1000, 1011)]
    assert bench.read_windows("X", 10**8, limit) == [(50, 60)]
    assert whole == [(1, 12)]


def test_keep_targets_in_keeps_only_sites_inside_the_regions(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "targets.tsv"
    path.write_text("22\t5\n22\t15\nX\t7\nX\t30\n")

    # Act
    kept = bench.keep_targets_in(path, [("22", 10, 20), ("X", 1, 10)])

    # Assert
    assert kept == 2
    assert path.read_text() == "22\t15\nX\t7\n"


def test_container_argv_leaves_out_the_data_mount_when_there_is_no_data_folder(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path))

    # Act
    without = bench.container_argv("podman", None, tmp_path, "true")
    (tmp_path / "data").mkdir()
    with_data = bench.container_argv("podman", None, tmp_path, "true")

    # Assert
    assert not any(a.endswith(":/data:ro") for a in without)
    assert any(a.endswith(":/data:ro") for a in with_data)


def window_fakes(monkeypatch: pytest.MonkeyPatch, sites: int) -> list[str]:
    """Replace the programs that call_window runs; return the order of the steps."""
    steps: list[str] = []

    def fake_targets(
        targets: Path, region: str, bounds: tuple[int, int], dest: Path
    ) -> int:
        dest.write_text("22\t5\n" * sites)
        steps.append("targets")
        return sites

    def fake_fetch(
        bam: str, index: Path, region: str, bounds: tuple[int, int], dest: Path
    ) -> None:
        dest.write_text("bam")
        steps.append("fetch")

    def fake_run(argv: list[str], **kwargs: object) -> None:
        Path(f"{argv[-1]}.bai").write_text("bai")
        steps.append("index")

    def fake_call(ref: Path, targets: Path, bam: Path, dest: Path) -> None:
        assert bam.is_file()
        dest.write_text("vcf")
        steps.append("call")

    monkeypatch.setattr(bench, "window_targets", fake_targets)
    monkeypatch.setattr(bench, "fetch_window", fake_fetch)
    monkeypatch.setattr(bench.subprocess, "run", fake_run)
    monkeypatch.setattr(bench, "call_bam", fake_call)
    return steps


def test_call_window_calls_a_window_and_deletes_its_bam(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    steps = window_fakes(monkeypatch, sites=2)

    # Act
    done = bench.call_window(
        "url", tmp_path / "x.bai", tmp_path, tmp_path, "22", (1, 5)
    )

    # Assert
    assert steps == ["targets", "fetch", "index", "call"]
    assert done == tmp_path / "22_000000001.vcf"
    assert done.read_text() == "vcf"
    assert sorted(p.name for p in tmp_path.iterdir()) == ["22_000000001.vcf"]


def test_call_window_makes_no_read_for_a_window_without_target_sites(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    steps = window_fakes(monkeypatch, sites=0)

    # Act
    done = bench.call_window(
        "url", tmp_path / "x.bai", tmp_path, tmp_path, "22", (1, 5)
    )

    # Assert
    assert done is None
    assert steps == ["targets"]
    assert list(tmp_path.iterdir()) == []


def test_call_window_keeps_a_finished_window_vcf(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    steps = window_fakes(monkeypatch, sites=2)
    (tmp_path / "22_000000001.vcf").write_text("finished")

    # Act
    done = bench.call_window(
        "url", tmp_path / "x.bai", tmp_path, tmp_path, "22", (1, 5)
    )

    # Assert
    assert steps == []
    assert done is not None and done.read_text() == "finished"


def test_read_windows_uses_the_window_size_it_is_given() -> None:
    # Arrange
    limit = [("22", 100, 139)]

    # Act
    found = bench.read_windows("22", 10**8, limit, step=20)

    # Assert
    assert found == [(100, 119), (120, 139)]


@pytest.mark.skipif(not shutil.which("bcftools"), reason="bcftools is not installed")
def test_vcf_records_sha256_ignores_the_header(tmp_path: Path) -> None:
    # Arrange
    body = "22\t5\t.\tA\tG\t.\t.\t.\tGT\t0/1\n"
    head = "##fileformat=VCFv4.2\n##contig=<ID=22>\n"
    cols = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    one, two = tmp_path / "one.vcf", tmp_path / "two.vcf"
    one.write_text(head + "##path=/a\n" + cols + body)
    two.write_text(head + "##path=/b\n" + cols + body)

    # Act
    first, second = bench.vcf_records_sha256(one), bench.vcf_records_sha256(two)

    # Assert
    assert first == second


def write_annotation(path: Path, rows: list[str]) -> None:
    columns = "#chrom\tpos\tid\tref\talt\tallele_a\tallele_b\tcm\n"
    header = "##linkdatagen_annotation=2\n##build=GRCh37\n"
    with gzip.open(path, "wt") as handle:
        handle.write(header + columns + "".join(rows))


def test_cut_annotation_keeps_the_header_and_the_rows_of_the_contigs(
    tmp_path: Path,
) -> None:
    # Arrange
    rows = [
        "1\t5\ta\tA\tG\tA\tG\t0.5\n",
        "22\t6\tb\tA\tG\tA\tG\t0.60\n",
        "X\t7\tc\tA\tG\tA\tG\t0.7\n",
        "10\t8\td\tA\tG\tA\tG\t0.8\n",
    ]
    source, dest = tmp_path / "all.tsv.gz", tmp_path / "cut.tsv.gz"
    write_annotation(source, rows)

    # Act
    kept = bench.cut_annotation(source, dest, ("22", "X"))

    # Assert
    with gzip.open(dest, "rt") as handle:
        lines = handle.readlines()
    assert kept == 2
    assert (
        lines[:3]
        == ["##linkdatagen_annotation=2\n", "##build=GRCh37\n"]
        + ["#chrom\tpos\tid\tref\talt\tallele_a\tallele_b\tcm\n"][:1]
    )
    assert lines[3:] == [rows[1], rows[2]]
    assert not (tmp_path / "cut.tsv.gz.part").exists()


def test_check_request_accepts_the_same_request_and_an_empty_folder(
    tmp_path: Path,
) -> None:
    # Arrange
    request = {"test_regions": [("22", 1, 5)], "annotation_sha256": "a"}
    bench.check_request(tmp_path, request)
    (tmp_path / "vcf").mkdir()
    (tmp_path / "vcf" / "NA12891.vcf.gz.tbi").write_text("x")
    (tmp_path / bench.REQUEST).write_text(json.dumps(request))

    # Act, Assert
    bench.check_request(tmp_path, request)


def test_check_request_stops_for_another_request_and_for_an_unmarked_folder(
    tmp_path: Path,
) -> None:
    # Arrange
    request = {"test_regions": None, "annotation_sha256": "a"}
    (tmp_path / "vcf").mkdir()
    (tmp_path / "vcf" / "NA12891.vcf.gz.tbi").write_text("x")

    # Act, Assert
    with pytest.raises(SystemExit, match="another preparation"):
        bench.check_request(tmp_path, request)
    (tmp_path / bench.REQUEST).write_text(
        json.dumps({"test_regions": [["22", 1, 5]], "annotation_sha256": "a"})
    )
    with pytest.raises(SystemExit, match="PYLINKDATAGEN_CACHE"):
        bench.check_request(tmp_path, request)


def test_finish_sample_writes_the_index_after_the_fields_table(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    for sub in ("vcf", "fields", "annot"):
        (tmp_path / sub).mkdir()
    raw = tmp_path / "vcf" / "S.raw.vcf"
    raw.write_text("raw")
    steps: list[str] = []

    def fake_run(argv: list[str], **kwargs: object) -> subprocess.CompletedProcess:
        if argv[0] == "tabix":
            steps.append("tabix")
            assert (tmp_path / "fields" / "S.tsv.gz").is_file()
            assert (tmp_path / "vcf" / "S.vcf.gz").is_file()
        elif argv[:2] == ["bcftools", "annotate"]:
            Path(argv[argv.index("-o") + 1]).write_text("vcf")
        text = kwargs.get("text", False)
        out = "60\t5\n" if text else b"60\t5\n"
        return subprocess.CompletedProcess(argv, 0, stdout=out, stderr="")

    monkeypatch.setattr(bench.subprocess, "run", fake_run)

    # Act
    bench.finish_sample("S", tmp_path, raw)

    # Assert
    assert steps == ["tabix"]
    assert not any(p.name.endswith(".part") for p in tmp_path.rglob("*"))


def test_prepare_targets_skips_a_finished_annot_folder(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    (tmp_path / "annot").mkdir()
    monkeypatch.setattr(
        bench.subprocess, "run", lambda *a, **k: pytest.fail("ran a program")
    )

    # Act
    bench.prepare_targets(tmp_path, tmp_path / "release.tsv.gz", ("22", "X"))

    # Assert
    assert (tmp_path / "annot").is_dir()


def test_prepare_vcf_removes_the_old_manifest_and_writes_the_marker(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path))
    prep = bench.prep_dir(bench.VCF_SUITE)
    prep.mkdir(parents=True)
    (prep / bench.VCF_MANIFEST).write_text("{}")
    release = tmp_path / "release.tsv.gz"
    release.write_text("r")
    request = {"test_regions": None, "annotation_sha256": bench.sha256_file(release)}
    (prep / bench.REQUEST).write_text(json.dumps(request))
    seen: list[bool] = []

    def fake_targets(
        prep: Path, annotation: Path, contigs: tuple, limit: object = None
    ) -> None:
        seen.append((prep / bench.VCF_MANIFEST).exists())
        (prep / "annot").mkdir()
        (prep / "annot" / bench.cut_name(("22", "X"))).write_text("cut")

    def fake_finish(sample: str, prep: Path, raw: Path) -> None:
        (prep / "vcf" / f"{sample}.done").write_text("")

    monkeypatch.setattr(bench, "require_tools", lambda names: None)
    monkeypatch.setattr(bench, "fetch_annotation", lambda release_tag: release)
    monkeypatch.setattr(bench, "fetch_reference", lambda ref: None)
    monkeypatch.setattr(bench, "prepare_targets", fake_targets)
    monkeypatch.setattr(bench, "contig_lengths", lambda fai: {})
    monkeypatch.setattr(bench, "call_windows", lambda *a, **k: prep / "raw")
    monkeypatch.setattr(bench, "finish_sample", fake_finish)
    monkeypatch.setattr(bench, "vcf_records_sha256", lambda vcf: "digest")
    args = bench.argparse.Namespace(annot_release=None, test_region=None, jobs=4)

    # Act
    bench.prepare_trio(bench.VCF_SUITE, args)

    # Assert
    assert seen == [False]
    assert json.loads((prep / bench.REQUEST).read_text())["test_regions"] is None
    manifest = json.loads((prep / bench.VCF_MANIFEST).read_text())
    assert manifest["annotation"].endswith(bench.cut_name(("22", "X")))
    assert manifest["release_annotation"] == "release.tsv.gz"


def test_cut_annotation_gives_the_same_bytes_for_the_same_source(
    tmp_path: Path,
) -> None:
    # Arrange
    source = tmp_path / "all.tsv.gz"
    write_annotation(source, ["22\t6\tb\tA\tG\tA\tG\t0.60\n"])

    # Act
    bench.cut_annotation(source, tmp_path / "one.tsv.gz", ("22",))
    bench.time.sleep(1.1)
    bench.cut_annotation(source, tmp_path / "two.tsv.gz", ("22",))

    # Assert
    assert (tmp_path / "one.tsv.gz").read_bytes() == (
        tmp_path / "two.tsv.gz"
    ).read_bytes()


def test_sort_test_regions_orders_by_contig_then_start() -> None:
    # Arrange
    regions = [("X", 5, 9), ("22", 50, 60), ("22", 10, 20)]

    # Act
    ordered = bench.sort_test_regions(regions, bench.VCF_SUITE.contigs)

    # Assert
    assert ordered == [("22", 10, 20), ("22", 50, 60), ("X", 5, 9)]


def test_sort_test_regions_stops_when_two_regions_on_one_contig_overlap() -> None:
    # Arrange
    regions = [("22", 10, 20), ("22", 20, 30)]

    # Act, Assert
    with pytest.raises(SystemExit, match="overlap"):
        bench.sort_test_regions(regions, bench.VCF_SUITE.contigs)


def test_render_report_says_when_the_comparison_steps_failed() -> None:
    # Arrange
    results = results_fixture()
    results["cases"][0]["comparison"] = {
        "kind": "vcf",
        "status": "unexpected",
        "unexpected": ["x"],
        "readers_ok": False,
        "outputs_ok": False,
        "output_lines": dict.fromkeys(
            ("same", "same after normalising", "known divergence", "DIFF", "r997 only"),
            0,
        ),
        "report_folder": "reports/famA",
    }

    # Act
    text = bench.render_report(results)

    # Assert
    assert "READER COMPARISON FAILED" in text
    assert "OUTPUT COMPARISON FAILED" in text
    assert "0 DIFF" not in text


def test_an_image_for_another_cpu_stops_the_run() -> None:
    # Act, Assert
    with pytest.raises(
        SystemExit, match="built for amd64 and the container engine runs on arm64"
    ):
        bench.check_image_arch("amd64", "arm64")


def test_an_image_for_this_cpu_passes() -> None:
    # Act
    result = bench.check_image_arch("arm64", "arm64")

    # Assert
    assert result is None


def test_differing_genotypes_counts_the_rows_of_that_class(tmp_path: Path) -> None:
    # Arrange
    readers = tmp_path / "readers.md"
    readers.write_text(
        "| sample | class | r997 | port | len |\n"
        "| --- | --- | --- | --- | --- |\n"
        "| NA12878 | both, same genotype |  |  | 500 |\n"
        "| NA12878 | both, different genotype |  |  | 3 |\n"
        "| NA12891 | both, different genotype |  |  | 4 |\n"
    )

    # Act
    count = bench.differing_genotypes(readers)

    # Assert
    assert count == 7


def test_the_report_names_readers_that_differ() -> None:
    # Arrange
    comparison = {
        "kind": "vcf",
        "readers_ok": False,
        "genotypes_differ": 7,
        "outputs_ok": True,
        "output_lines": {
            "same": 1,
            "same after normalising": 0,
            "known divergence": 0,
            "DIFF": 0,
        },
    }

    # Act
    text = bench.comparison_text(comparison)

    # Assert
    assert text.startswith("READERS DIFFER at 7 genotypes")


# --- genome suite, time limit and apptainer ---------------------------------------


def test_sort_test_regions_takes_any_contig_of_the_suite_and_refuses_others() -> None:
    # Arrange
    regions = [("X", 5, 9), ("1", 50, 60), ("22", 10, 20)]

    # Act
    ordered = bench.sort_test_regions(regions, bench.GENOME_SUITE.contigs)

    # Assert
    assert ordered == [("1", 50, 60), ("22", 10, 20), ("X", 5, 9)]
    with pytest.raises(SystemExit, match="not on a contig of the suite"):
        bench.sort_test_regions([("1", 5, 9)], bench.VCF_SUITE.contigs)


def test_used_contigs_are_those_of_the_test_regions_in_suite_order() -> None:
    # Arrange
    limit = [("X", 5, 9), ("1", 50, 60), ("1", 70, 80)]

    # Act
    used = bench.used_contigs(bench.GENOME_SUITE, limit)

    # Assert
    assert used == ("1", "X")
    assert bench.used_contigs(bench.GENOME_SUITE, None) == bench.GENOME_SUITE.contigs
    assert len(bench.GENOME_SUITE.contigs) == 23


def test_cut_name_of_the_vcf_suite_is_the_name_it_always_had() -> None:
    # Act
    name = bench.cut_name(bench.VCF_SUITE.contigs)

    # Assert
    assert name == "release_22_X.tsv.gz"


def test_reference_dir_is_shared_and_falls_back_to_an_old_vcf_copy(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path))
    shared = tmp_path / "benchmark" / "ref"
    legacy = tmp_path / "benchmark" / "vcf" / "ref"

    # Act
    empty = bench.reference_dir()
    legacy.mkdir(parents=True)
    (legacy / "hs37d5.fa.gz").write_text("x")
    old = bench.reference_dir()
    shared.mkdir(parents=True)
    (shared / "hs37d5.fa.gz").write_text("x")
    both = bench.reference_dir()

    # Assert
    assert empty == shared
    assert old == legacy
    assert both == shared


def test_genome_suite_reads_its_contigs_from_the_manifest(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path))
    prep = tmp_path / "benchmark" / "genome"
    prep.mkdir(parents=True)
    manifest = {"test_regions": [["1", 1, 2], ["X", 1, 2]], "contigs": ["1", "X"]}
    (prep / bench.VCF_MANIFEST).write_text(json.dumps(manifest))

    # Act
    case = bench.SUITES["genome"]()[0]
    argv = bench.port_vcf_argv(case, tmp_path / "out")

    # Assert
    assert case.name == "ceu_trio_test_regions"
    assert case.source_annot == prep / "annot" / "release_1_X.tsv.gz"
    assert argv[argv.index("--regions") + 1] == "1,X"


def test_trio_suite_uses_the_cut_that_an_older_test_mode_folder_holds(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path))
    prep = fake_prepared(tmp_path)
    manifest = {"test_regions": [["22", 1, 2]], "contigs": ["22"]}
    (prep / bench.VCF_MANIFEST).write_text(json.dumps(manifest))

    # Act
    case = bench.trio_suite(bench.VCF_SUITE)[0]

    # Assert
    assert case.source_annot == prep / "annot" / "release_22_X.tsv.gz"
    assert case.regions == ("22",)


def test_genome_suite_without_test_regions_covers_1_to_22_and_x(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path))
    prep = tmp_path / "benchmark" / "genome"
    prep.mkdir(parents=True)
    (prep / bench.VCF_MANIFEST).write_text(json.dumps({"test_regions": None}))

    # Act
    case = bench.SUITES["genome"]()[0]

    # Assert
    assert case.name == "ceu_trio_genome"
    assert case.regions == bench.GENOME_SUITE.contigs


def test_find_engine_takes_apptainer_when_a_sif_is_named_else_podman(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Arrange
    on_path: set[str] = {"podman", "apptainer"}
    monkeypatch.setattr(bench.shutil, "which", lambda n: n if n in on_path else None)
    monkeypatch.setenv(bench.SIF_ENV, "/images/oracle.sif")

    # Act
    with_sif = bench.find_engine()
    monkeypatch.delenv(bench.SIF_ENV)
    without_sif = bench.find_engine()
    on_path.discard("podman")

    # Assert
    assert (with_sif, without_sif) == ("apptainer", "podman")
    with pytest.raises(SystemExit, match="PYLINKDATAGEN_ORACLE_SIF"):
        bench.find_engine()
    monkeypatch.setenv(bench.SIF_ENV, "/images/oracle.sif")
    on_path.discard("apptainer")
    with pytest.raises(SystemExit, match="apptainer is not on the PATH"):
        bench.find_engine()


def test_container_argv_with_apptainer_binds_the_folders_and_cleans_the_env(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path))
    (tmp_path / "data").mkdir()
    sif = tmp_path / "oracle.sif"
    sif.write_text("sif")
    monkeypatch.setenv(bench.SIF_ENV, str(sif))
    work = tmp_path / "work"

    # Act
    argv = bench.container_argv("apptainer", None, work, "true")

    # Assert
    assert argv == [
        "apptainer", "exec", "--cleanenv", "--env", "PERL_HASH_SEED=0",
        "--bind", f"{tmp_path / 'data'}:/data:ro",
        "--bind", f"{bench.ORACLE}:/oracle:ro",
        "--bind", f"{work}:/work",
        "--pwd", "/work", str(sif), "sh", "-c", "true",
    ]  # fmt: skip


def test_container_record_with_apptainer_gives_the_sif_digest_and_architecture(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    sif = tmp_path / "oracle.sif"
    sif.write_text("sif")
    monkeypatch.setenv(bench.SIF_ENV, str(sif))
    monkeypatch.setattr(bench.platform, "machine", lambda: "x86_64")
    answers = {"uname -m": "x86_64", "--version": "apptainer version 1.3.4"}
    monkeypatch.setattr(
        bench, "run_text", lambda argv: answers.get(argv[-1], "unexpected")
    )

    # Act
    record = bench.container_record("apptainer", None, tmp_path)

    # Assert
    assert record["engine_version"] == "apptainer version 1.3.4"
    assert record["image_id"].startswith(f"sha256:{bench.sha256_file(sif)}")
    assert record["image_arch"] == "amd64"
    assert record["r997_measured"] == "outside"


def test_container_record_with_apptainer_refuses_a_memory_limit(
    tmp_path: Path,
) -> None:
    # Act, Assert
    with pytest.raises(SystemExit, match="--memory needs podman"):
        bench.container_record("apptainer", "8g", tmp_path)


def test_container_record_with_apptainer_stops_for_another_cpu(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    sif = tmp_path / "oracle.sif"
    sif.write_text("sif")
    monkeypatch.setenv(bench.SIF_ENV, str(sif))
    monkeypatch.setattr(bench.platform, "machine", lambda: "aarch64")
    monkeypatch.setattr(bench, "run_text", lambda argv: "x86_64")

    # Act, Assert
    with pytest.raises(SystemExit, match="built for amd64"):
        bench.container_record("apptainer", None, tmp_path)


def test_limited_puts_the_command_under_timeout_only_with_a_limit() -> None:
    # Act
    with_limit = bench.limited("perl x.pl > log", 60)
    without = bench.limited("perl x.pl > log", None)

    # Assert
    assert with_limit == "timeout -k 10 60 perl x.pl > log"
    assert without == "perl x.pl > log"


def test_parse_gnu_time_marks_a_run_stopped_by_timeout() -> None:
    # Arrange
    text = GNU_TIME.replace("Exit status: 0", "Exit status: 124")

    # Act
    measure = bench.parse_gnu_time(text)

    # Assert
    assert measure.stopped and not measure.ok
    assert measure.max_rss_bytes == 2048 * 1024


def test_run_in_container_with_podman_reads_gnu_time_and_keeps_a_stop(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    seen: list[str] = []

    def fake_run(argv: list[str], **kwargs: object) -> subprocess.CompletedProcess:
        seen.append(argv[-1])
        (tmp_path / "time_r997.txt").write_text(
            GNU_TIME.replace("Exit status: 0", "Exit status: 124")
        )
        return subprocess.CompletedProcess(argv, 124)

    monkeypatch.setattr(bench.subprocess, "run", fake_run)

    # Act
    measure = bench.run_in_container("podman", None, tmp_path, "perl x", "r997", 5)

    # Assert
    assert seen == ["/usr/bin/time -v -o /work/time_r997.txt timeout -k 10 5 perl x"]
    assert measure.stopped
    assert measure.wall_s == 62.5


def test_run_in_container_with_apptainer_measures_from_outside(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    seen: list[list[str]] = []

    def fake_measure(argv: list[str], cwd: Path, log: Path) -> object:
        seen.append(argv)
        return bench.Measure(3.0, 2.0, 100, ok=False, exit_code=124)

    monkeypatch.setattr(bench, "measure_command", fake_measure)
    monkeypatch.setattr(bench, "oracle_sif", lambda: tmp_path / "oracle.sif")

    # Act
    measure = bench.run_in_container("apptainer", None, tmp_path, "perl x", "r997", 5)

    # Assert
    assert seen[0][-1] == "timeout -k 10 5 perl x"
    assert "/usr/bin/time" not in seen[0][-1]
    assert measure.stopped


def test_measure_command_records_the_exit_code(tmp_path: Path) -> None:
    # Act
    measure = bench.measure_command(
        [sys.executable, "-c", "raise SystemExit(124)"], tmp_path, tmp_path / "log"
    )

    # Assert
    assert measure.exit_code == 124 and measure.stopped


def test_run_r997_vcf_ends_the_run_when_the_reader_is_stopped(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    monkeypatch.setenv("PYLINKDATAGEN_CACHE", str(tmp_path / "cache"))
    fake_prepared(tmp_path / "cache")
    case = bench.trio_suite(bench.VCF_SUITE)[0]
    (tmp_path / "work" / "setup" / case.name).mkdir(parents=True)
    names: list[str] = []

    def fake_step(*args: object) -> object:
        names.append(str(args[4]))
        return bench.Measure(5.0, 5.0, 10, ok=False, exit_code=124)

    monkeypatch.setattr(bench, "run_in_container", fake_step)
    monkeypatch.setattr(bench, "recode_calls", lambda c, r: pytest.fail("recoded"))

    # Act
    measure, _ = bench.run_r997_vcf(
        case, "podman", None, "r997", tmp_path / "work", "r997_0", 5
    )

    # Assert
    assert names == ["reader"]
    assert measure.stopped


def test_run_case_keeps_a_stopped_r997_row_and_makes_no_comparison(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    case = bench.Case("c", tmp_path, tmp_path, "", tmp_path, tmp_path)
    r997_calls: list[str] = []

    def fake_r997(*args: object) -> tuple:
        r997_calls.append(str(args[5]))
        return bench.Measure(1.0, 0.5, 300, ok=False, exit_code=124), tmp_path

    def fake_port(case: object, annot: Path, work: Path, label: str) -> tuple:
        out = work / label
        out.mkdir()
        (out / "a.txt").write_text("a")
        return bench.Measure(2.0, 2.0, 200), out

    monkeypatch.setattr(bench, "prepare_case", lambda c, e, w: tmp_path)
    monkeypatch.setattr(bench, "run_r997", fake_r997)
    monkeypatch.setattr(bench, "run_port", fake_port)

    # Act
    result = bench.run_case(case, "podman", None, 2, tmp_path, limit=1)

    # Assert
    assert r997_calls == ["r997_0"]
    assert len(result["linkdatagen"]["runs"]) == 2
    assert result["comparison"]["kind"] == "none"
    assert result["comparison"]["reason"] == "r997 did not finish within 1 s"
    assert result["ok"]


def test_run_case_ends_the_r997_repeats_after_a_failure_and_fails_the_case(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    case = bench.Case("c", tmp_path, tmp_path, "", tmp_path, tmp_path)
    r997_calls: list[str] = []

    def fake_r997(*args: object) -> tuple:
        r997_calls.append(str(args[5]))
        return bench.Measure(1.0, 0.5, 300, ok=False, exit_code=137), tmp_path

    def fake_port(case: object, annot: Path, work: Path, label: str) -> tuple:
        out = work / label
        out.mkdir()
        (out / "a.txt").write_text("a")
        return bench.Measure(2.0, 2.0, 200), out

    monkeypatch.setattr(bench, "prepare_case", lambda c, e, w: tmp_path)
    monkeypatch.setattr(bench, "run_r997", fake_r997)
    monkeypatch.setattr(bench, "run_port", fake_port)

    # Act
    result = bench.run_case(case, "podman", None, 2, tmp_path, limit=60)

    # Assert
    assert r997_calls == ["r997_0"]
    assert len(result["linkdatagen"]["runs"]) == 2
    assert result["comparison"]["reason"] == "r997 failed (exit code 137)"
    assert not result["ok"]
    assert not bench.not_compared(result)


def test_run_case_keeps_the_timings_when_the_tiebreak_run_of_a_vcf_case_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    case = bench.Case("c", tmp_path, tmp_path, "", tmp_path, tmp_path, prep=tmp_path)

    def fake_r997(*args: object) -> tuple:
        failed = args[3] == "r997-tiebreak"
        return bench.Measure(1.0, 0.5, 300, not failed, 2 if failed else 0), tmp_path

    def fake_port(case: object, annot: Path, work: Path, label: str) -> tuple:
        out = work / label
        out.mkdir()
        (out / "a.txt").write_text("a")
        return bench.Measure(2.0, 2.0, 200), out

    monkeypatch.setattr(bench, "prepare_case", lambda c, e, w: tmp_path)
    monkeypatch.setattr(bench, "run_r997", fake_r997)
    monkeypatch.setattr(bench, "run_port", fake_port)

    # Act
    result = bench.run_case(case, "podman", None, 1, tmp_path)

    # Assert
    assert len(result["r997"]["runs"]) == 1
    assert result["comparison"]["kind"] == "none"
    assert "r997-tiebreak run failed (exit code 2)" in result["comparison"]["reason"]
    assert not result["ok"]


def test_render_report_says_that_r997_did_not_finish() -> None:
    # Arrange
    results = results_fixture()
    case = results["cases"][0]
    case["r997"]["runs"] = [{"exit_code": 124}]
    case["r997_limit_s"] = 60
    case["comparison"] = bench.no_comparison("r997 did not finish within 60 s")

    # Act
    text = bench.render_report(results)

    # Assert
    assert (
        "| famA | r997, did not finish: stopped at the limit of 60 s; no later repeat | 10.0"
        in text
    )
    assert "| famA | at least 2.0 |" in text
    assert "none: r997 did not finish within 60 s" in text
    assert "r997 did not finish for famA" in text


def test_render_report_says_when_r997_is_measured_from_outside() -> None:
    # Arrange
    results = results_fixture()
    results["container"]["r997_measured"] = "outside"

    # Act
    text = bench.render_report(results)

    # Assert
    assert "measured from outside the container, so they include its start" in text


def test_render_report_does_not_call_a_case_good_when_only_the_tiebreak_run_stopped(
    tmp_path: Path,
) -> None:
    # Arrange
    results = results_fixture()
    case = results["cases"][0]
    case["r997"]["runs"] = [{"exit_code": 0}]
    case["r997_limit_s"] = 60
    case["comparison"] = bench.no_comparison("r997-tiebreak did not finish within 60 s")
    (tmp_path / "results.json").write_text(json.dumps(results))

    # Act
    text = bench.render_report(results)
    code = bench.report_command(argparse.Namespace(folder=str(tmp_path)))

    # Assert
    assert "every run finished" not in text
    assert "NOT COMPARED for famA" in text
    assert (
        "| famA | r997, not compared: the untimed r997-tiebreak run was stopped" in text
    )
    assert code == 1


def test_parse_gnu_time_gives_128_plus_the_signal_of_a_killed_command() -> None:
    # Arrange
    text = GNU_TIME.replace("Exit status: 0", "Command terminated by signal 9")

    # Act
    measure = bench.parse_gnu_time(text)

    # Assert
    assert measure.exit_code == 137 and not measure.ok


@pytest.mark.parametrize("returncode", [137, 9])
def test_run_in_container_with_podman_counts_a_kill_after_the_limit_as_a_stop(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, returncode: int
) -> None:
    # Arrange
    def fake_run(argv: list[str], **kwargs: object) -> subprocess.CompletedProcess:
        (tmp_path / "time_r997.txt").write_text(
            GNU_TIME.replace("Exit status: 0\n", "")
        )
        return subprocess.CompletedProcess(argv, returncode)

    monkeypatch.setattr(bench.subprocess, "run", fake_run)

    # Act
    limited = bench.run_in_container("podman", None, tmp_path, "perl x", "r997", 5)
    early = bench.run_in_container("podman", None, tmp_path, "perl x", "r997", 100)
    unlimited = bench.run_in_container("podman", None, tmp_path, "perl x", "r997")

    # Assert
    assert limited.stopped
    assert not early.stopped and early.exit_code == returncode
    assert not unlimited.stopped and unlimited.exit_code == returncode


@pytest.mark.parametrize("code", [137, -9])
def test_run_in_container_with_apptainer_counts_a_kill_after_the_limit_as_a_stop(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, code: int
) -> None:
    # Arrange
    def fake_measure(argv: list[str], cwd: Path, log: Path) -> object:
        return bench.Measure(3.0, 2.0, 100, ok=False, exit_code=code)

    monkeypatch.setattr(bench, "measure_command", fake_measure)
    monkeypatch.setattr(bench, "oracle_sif", lambda: tmp_path / "oracle.sif")

    # Act
    limited = bench.run_in_container("apptainer", None, tmp_path, "perl x", "r997", 2)
    early = bench.run_in_container("apptainer", None, tmp_path, "perl x", "r997", 5)
    unlimited = bench.run_in_container("apptainer", None, tmp_path, "perl x", "r997")

    # Assert
    assert limited.stopped
    assert not early.stopped
    assert not unlimited.stopped


def test_finished_cut_keeps_the_cut_of_an_older_finished_annot_folder(
    tmp_path: Path,
) -> None:
    # Arrange
    old = tmp_path / "old"
    (old / "annot").mkdir(parents=True)
    (old / "annot" / "release_22_X.tsv.gz").write_bytes(b"")
    new = tmp_path / "new"

    # Act
    kept = bench.finished_cut(old, ("22",))
    named = bench.finished_cut(new, ("22",))

    # Assert
    assert kept == old / "annot" / "release_22_X.tsv.gz"
    assert named == new / "annot" / "release_22.tsv.gz"


@pytest.mark.skipif(shutil.which("realpath") is None, reason="needs realpath")
def test_genome_sbatch_makes_relative_paths_absolute_before_it_changes_folder(
    tmp_path: Path,
) -> None:
    # Arrange
    stubs = tmp_path / "bin"
    stubs.mkdir()
    (stubs / "uv").write_text(
        '#!/bin/sh\necho "$PYLINKDATAGEN_CACHE $PYLINKDATAGEN_ORACLE_SIF $*"\n'
    )
    (stubs / "uv").chmod(0o755)
    (tmp_path / "o.sif").write_bytes(b"")
    script = SCRIPT.parent / "annotation" / "benchmark_genome.sbatch"
    env = {
        "PATH": f"{stubs}:/usr/bin:/bin",
        "OUT": "relout",
        "SRC": str(SCRIPT.parents[1]),
        "PYLINKDATAGEN_ORACLE_SIF": "o.sif",
        "MODE": "run",
    }

    # Act
    done = subprocess.run(
        ["bash", str(script)],
        check=False,
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
    )

    # Assert
    assert done.returncode == 0, done.stderr
    cache, sif, *rest = done.stdout.split()
    out = (tmp_path / "relout").resolve()
    assert cache == str(out / "cache")
    assert sif == str((tmp_path / "o.sif").resolve())
    assert rest[-1] == str(out / "results")


def test_genome_sbatch_stops_at_once_on_a_sif_path_that_names_no_file(
    tmp_path: Path,
) -> None:
    # Arrange
    script = SCRIPT.parent / "annotation" / "benchmark_genome.sbatch"
    env = {
        "PATH": "/usr/bin:/bin",
        "OUT": "relout",
        "SRC": str(SCRIPT.parents[1]),
        "PYLINKDATAGEN_ORACLE_SIF": "typo/o.sif",
    }

    # Act
    done = subprocess.run(
        ["bash", str(script)],
        check=False,
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
    )

    # Assert
    assert done.returncode == 1
    assert "PYLINKDATAGEN_ORACLE_SIF does not name a file: typo/o.sif" in done.stderr


def test_download_leaves_no_part_file_when_curl_fails(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    def fake_run(argv: list[str], **kwargs: object) -> None:
        Path(argv[argv.index("-o") + 1]).write_bytes(b"half")
        raise subprocess.CalledProcessError(56, argv)

    monkeypatch.setattr(bench.subprocess, "run", fake_run)

    # Act
    with pytest.raises(subprocess.CalledProcessError):
        bench.download("https://example.org/x", tmp_path / "x")

    # Assert
    assert list(tmp_path.iterdir()) == []


def test_link_or_copy_copies_when_the_file_system_has_no_hard_links(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    (tmp_path / "a").write_text("a")

    def no_link(src: str, dst: str) -> None:
        raise OSError(45, "Operation not supported")

    # Act
    bench.link_or_copy(str(tmp_path / "a"), str(tmp_path / "linked"))
    monkeypatch.setattr(bench.os, "link", no_link)
    bench.link_or_copy(str(tmp_path / "a"), str(tmp_path / "copied"))

    # Assert
    assert (tmp_path / "linked").samefile(tmp_path / "a")
    assert (tmp_path / "copied").read_text() == "a"
    assert not (tmp_path / "copied").samefile(tmp_path / "a")
