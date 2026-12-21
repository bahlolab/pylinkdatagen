# /// script
# requires-python = ">=3.12"
# dependencies = ["pylinkdatagen"]
#
# [tool.uv.sources]
# pylinkdatagen = { path = "..", editable = true }
# ///
"""Time `linkdatagen` against the Perl r997 on the same inputs and the same machine.

  uv run scripts/benchmark.py run --suite small --out RESULTS [--repeat 3]
  uv run scripts/benchmark.py report RESULTS

`run` runs each case of the suite with plain r997 (inside the oracle container) and with
`linkdatagen`, one after the other, `--repeat` times each. It runs `r997-tiebreak` once
and compares its outputs with those of `linkdatagen`. It writes `results.json` and
`report.md` to RESULTS. `report` writes `report.md` again from `results.json`.

Wall time, CPU time and peak resident memory are measured on the process that runs the
program: `r997` under GNU `time` inside the container, `linkdatagen` as a child process
(`wait4`). The time to start an empty container is measured on its own. The only suite
is `small`, the Smith et al. (2011) Illumina families A and T. Add a suite by writing a
function that returns a list of `Case` and registering it in `SUITES`.

Needs podman, the oracle image (`uv run scripts/oracle.py build`) and the
public data (`uv run scripts/fetch_data.py`). See docs/benchmarks.md.
"""

import argparse
import hashlib
import json
import os
import platform
import re
import shutil
import statistics
import subprocess
import sys
import time
from collections.abc import Callable, Iterable
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

from pylinkdatagen.writers.merlin import (
    dat_halves,
    is_genome_script,
    r997_readme,
    script_difference,
    script_stem,
)

ROOT = Path(__file__).resolve().parents[1]
ORACLE = ROOT / "tests" / "oracle"
IMAGE = "pylinkdatagen-oracle"
SMITH = Path("smith") / "smith_kr_et_al_2011_test_data"
CONTAINER_TIMEOUT_S = 6 * 3600
MAIN = "from pylinkdatagen import main; main()"
# r997 bins the last marker of a chromosome alone (entry 4). The port does not, so this
# entry point patches the rule in, as `exact_runs` in tests/test_finalreport_oracle.py
# does. It is not an option of the tool.
LAST_BIN_MAIN = (
    "from functools import partial\n"
    "from pylinkdatagen.run import pipeline\n"
    "from pylinkdatagen.selection import select_markers\n"
    "pipeline.select_markers = partial(select_markers, last_marker_alone=True)\n" + MAIN
)

# Outputs of `linkdatagen run` that r997 has no counterpart of.
PORT_ONLY = (
    "chrX_HetRatioPerSample.txt",
    "plink/plink.frq",
    "populationFit.txt",
    "relatedness.txt",
    "run.json",
)
# Tables r997 writes and `linkdatagen run` does not (divergence 49).
R997_ONLY = ("chrMT_SNPs.txt", "chrX_SNPs.txt", "chrY_SNPs.txt")
# Outputs that are not compared byte for byte, with the entry of docs/divergences.md.
# Each has its own check in tests/test_finalreport_oracle.py. `selectedSNPs.txt` (entry
# 50) differs only in order, and the benchmark checks that its lines are the same.
EXEMPT_BY_ENTRY = {
    "MendelErrorsPerSNP.txt": 49,
    "chrY_CallRatePerSample.txt": 49,
    "genotypeCallRateHomHetMiss.txt": 45,
    "selectedSNPs.txt": 50,
}


def cache_dir() -> Path:
    """The cache folder for downloads, data and oracle outputs."""
    default = Path.home() / ".cache" / "pylinkdatagen"
    return Path(os.environ.get("PYLINKDATAGEN_CACHE", default))


@dataclass(frozen=True)
class Measure:
    """Cost of one run of one program."""

    wall_s: float
    cpu_s: float
    max_rss_bytes: int
    ok: bool = True


@dataclass(frozen=True)
class Case:
    """One family, with what each program needs to run it."""

    name: str
    ped: Path
    wsl: Path
    typed: str
    """File-name prefix of the typed individual's FinalReport."""
    calls: Path
    """Folder of the FinalReports."""
    source_annot: Path
    """The legacy annotation that r997 reads before it is cut to the called markers."""
    options: tuple[str, ...] = ("-chip", "2", "-pop", "CEU")


# --- Measurement ------------------------------------------------------------------


def maxrss_bytes(raw: int) -> int:
    """`ru_maxrss` in bytes (Linux reports KiB, macOS bytes)."""
    return raw if sys.platform == "darwin" else raw * 1024


def measure_command(
    argv: list[str], cwd: Path, log: Path, env: dict[str, str] | None = None
) -> Measure:
    """Run a command to its end and return its wall time, CPU time and peak memory.

    The numbers come from `wait4` on the child alone, so they are the same on Linux and
    macOS and cover the child and the processes it waited for.
    """
    start = time.perf_counter()
    with log.open("wb") as sink:
        child = subprocess.Popen(
            argv,
            cwd=cwd,
            stdout=sink,
            stderr=subprocess.STDOUT,
            env={**os.environ, **(env or {})},
        )
        _, status, usage = os.wait4(child.pid, 0)
    wall = time.perf_counter() - start
    child.returncode = os.waitstatus_to_exitcode(status)
    return Measure(
        wall_s=wall,
        cpu_s=usage.ru_utime + usage.ru_stime,
        max_rss_bytes=maxrss_bytes(usage.ru_maxrss),
        ok=child.returncode == 0,
    )


def parse_elapsed(text: str) -> float:
    """Seconds from GNU time's `h:mm:ss` or `m:ss.ss`."""
    seconds = 0.0
    for part in text.strip().split(":"):
        seconds = seconds * 60 + float(part)
    return seconds


def parse_gnu_time(text: str) -> Measure:
    """Wall time, CPU time and peak memory from the output of `/usr/bin/time -v`."""

    def field_of(label: str) -> str:
        found = re.search(rf"^\s*{re.escape(label)}:\s*(\S+)\s*$", text, re.MULTILINE)
        if not found:
            raise ValueError(f"no '{label}' line in the GNU time output")
        return found[1]

    exit_status = re.search(r"^\s*Exit status:\s*(\d+)", text, re.MULTILINE)
    return Measure(
        wall_s=parse_elapsed(field_of("Elapsed (wall clock) time (h:mm:ss or m:ss)")),
        cpu_s=float(field_of("User time (seconds)"))
        + float(field_of("System time (seconds)")),
        max_rss_bytes=int(field_of("Maximum resident set size (kbytes)")) * 1024,
        ok=exit_status is None or exit_status[1] == "0",
    )


def summarize(values: list[float]) -> dict[str, float]:
    """Median, minimum and maximum of a list of values."""
    return {
        "median": statistics.median(values),
        "min": min(values),
        "max": max(values),
    }


def summarize_runs(runs: list[Measure]) -> dict[str, dict[str, float]]:
    """Median and range of each measure over the repeats."""
    return {
        "wall_s": summarize([r.wall_s for r in runs]),
        "cpu_s": summarize([r.cpu_s for r in runs]),
        "max_rss_bytes": summarize([float(r.max_rss_bytes) for r in runs]),
    }


# --- Output comparison ------------------------------------------------------------


def r997_outputs(run: Path) -> dict[str, Path]:
    """Every r997 output of a run, named by the path of the same output in `run`."""
    found: dict[str, Path] = {}
    for folder, prefix in (
        ("out_tables", ""),
        ("out_plink", "plink/"),
        ("out_merlin", "merlin/"),
    ):
        base = run / folder
        for path in sorted(base.rglob("*")) if base.is_dir() else []:
            if path.is_file():
                found[prefix + path.relative_to(base).as_posix()] = path
    return found


def port_outputs(out: Path) -> dict[str, Path]:
    """Every output file of `linkdatagen run`, by its path in the output folder."""
    return {
        p.relative_to(out).as_posix(): p for p in sorted(out.rglob("*")) if p.is_file()
    }


def is_script(name: str) -> bool:
    """A MERLIN script or README, which differ by design (divergence 61)."""
    return name.endswith((".in", "README.txt"))


def differing_scripts(
    names: list[str], theirs: dict[str, Path], ours: dict[str, Path]
) -> list[str]:
    """Scripts whose check or analysis lines, or READMEs, differ from r997's.

    The scripts differ from r997's only in how they keep pedwipe's files apart, so the
    check and `mv` lines are compared after undoing that, and the analysis lines as they
    are. A README differs only in its advice on running the scripts (divergence 61).
    """
    differing = []
    for name in names:
        before, after = theirs[name].read_text(), ours[name].read_text()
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


def compare_outputs(theirs: dict[str, Path], ours: dict[str, Path]) -> dict:
    """Compare r997-tiebreak's outputs with those of `linkdatagen`, file by file.

    Every shared file must be byte for byte the same, except the files of
    `EXEMPT_BY_ENTRY` (the lines of `selectedSNPs.txt` must still be the same set) and
    the MERLIN scripts and READMEs, which are compared as `differing_scripts` does
    (entry 61). A missing file, an extra file or any other difference is unexpected.
    The result is `same` when nothing is exempt, `exempt` when only exempt files differ
    and `unexpected` else.
    """
    shared = sorted(theirs.keys() & ours.keys())
    differing = [n for n in shared if theirs[n].read_bytes() != ours[n].read_bytes()]
    scripts = [n for n in shared if is_script(n)]
    bad_scripts = set(differing_scripts(scripts, theirs, ours))
    exempt: dict[str, int] = {}
    unexpected: list[str] = []
    for name in differing:
        if name in bad_scripts:
            unexpected.append(name)
        elif is_script(name):
            exempt[name] = 61
        elif name == "selectedSNPs.txt":
            same_set = sorted(theirs[name].read_text().split()) == sorted(
                ours[name].read_text().split()
            )
            if same_set:
                exempt[name] = 50
            else:
                unexpected.append(name)
        elif name in EXEMPT_BY_ENTRY:
            exempt[name] = EXEMPT_BY_ENTRY[name]
        else:
            unexpected.append(name)
    only_theirs = sorted(theirs.keys() - ours.keys())
    only_ours = sorted(ours.keys() - theirs.keys())
    unexpected += [f"only in r997: {n}" for n in only_theirs if n not in R997_ONLY]
    unexpected += [f"only in linkdatagen: {n}" for n in only_ours if n not in PORT_ONLY]
    if unexpected:
        status = "unexpected"
    elif exempt or only_theirs or only_ours:
        status = "exempt"
    else:
        status = "same"
    return {
        "status": status,
        "files_compared": len(shared),
        "files_identical": len(shared) - len(differing),
        "exempt": exempt,
        "unexpected": unexpected,
    }


def count_differing(theirs: dict[str, Path], ours: dict[str, Path]) -> int:
    """How many shared files differ byte for byte (information, not a check)."""
    return sum(
        theirs[n].read_bytes() != ours[n].read_bytes()
        for n in theirs.keys() & ours.keys()
    )


def output_digest(files: dict[str, Path]) -> str:
    """One SHA-256 over the names and contents of the outputs (without `run.json`)."""
    digest = hashlib.sha256()
    for name in sorted(n for n in files if n != "run.json"):
        digest.update(name.encode() + b"\0")
        digest.update(hashlib.sha256(files[name].read_bytes()).digest())
    return digest.hexdigest()


# --- Host and inputs --------------------------------------------------------------


def sha256_file(path: Path) -> str:
    """SHA-256 of a file, read in chunks."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(1 << 20):
            digest.update(chunk)
    return digest.hexdigest()


def run_text(argv: list[str]) -> str:
    """Standard output of a command, or an empty string if it cannot run."""
    try:
        done = subprocess.run(argv, capture_output=True, text=True, check=False)
    except OSError:
        return ""
    return done.stdout.strip() if done.returncode == 0 else ""


def cpu_model() -> str:
    """The CPU model from `/proc/cpuinfo` or `sysctl`, else what `platform` knows."""
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.is_file():
        for line in cpuinfo.read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    return (
        run_text(["sysctl", "-n", "machdep.cpu.brand_string"]) or platform.processor()
    )


def memory_bytes() -> int:
    """Physical memory of the host."""
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (ValueError, OSError):
        return 0


def filesystem_of(path: Path) -> str:
    """The file system that holds a folder, from `df` and `mount` or `stat`."""
    path.mkdir(parents=True, exist_ok=True)
    if sys.platform == "darwin":
        device = run_text(["df", str(path)]).splitlines()[-1].split()[0]
        mounts = run_text(["mount"])
        found = re.search(
            rf"^{re.escape(device)} on .*\(([^,)]+)", mounts, re.MULTILINE
        )
        return found[1] if found else device
    return run_text(["stat", "-f", "-c", "%T", str(path)]) or "unknown"


def package_version(name: str) -> str:
    """The installed version of a package, or `not installed`."""
    try:
        return version(name)
    except PackageNotFoundError:
        return "not installed"


def git_commit() -> str:
    """The commit of this checkout, with `-dirty` if files changed, or `unknown`."""
    env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}

    def git(*args: str) -> str:
        done = subprocess.run(
            ["git", "-C", str(ROOT), *args],
            capture_output=True,
            text=True,
            check=False,
            env=env,
        )
        return done.stdout.strip() if done.returncode == 0 else ""

    commit = git("rev-parse", "HEAD")
    if not commit:
        return "unknown"
    return commit + ("-dirty" if git("status", "--porcelain") else "")


def host_record(work: Path) -> dict:
    """The machine, the software versions and the commit."""
    return {
        "date": datetime.now(UTC).isoformat(timespec="seconds"),
        "cpu": cpu_model(),
        "cores": os.cpu_count() or 0,
        "memory_bytes": memory_bytes(),
        "os": f"{platform.system()} {platform.release()} {platform.machine()}",
        "work_filesystem": filesystem_of(work),
        "python": platform.python_version(),
        "polars": package_version("polars"),
        "numpy": package_version("numpy"),
        "cyvcf2": package_version("cyvcf2"),
        "linkdatagen": package_version("pylinkdatagen"),
        "git_commit": git_commit(),
    }


# --- Container --------------------------------------------------------------------


def find_engine() -> str:
    """The container engine: podman, which `scripts/oracle.py build` also uses."""
    if not shutil.which("podman"):
        sys.exit("podman is not on the PATH; the oracle image is built and run with it")
    return "podman"


def positive_int(text: str) -> int:
    """An argparse type for a count of at least 1."""
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError(f"must be at least 1, not {value}")
    return value


def container_record(engine: str, memory: str | None) -> dict:
    """Engine, version, image digest and memory limit of the container."""
    inspected = run_text(
        [engine, "image", "inspect", IMAGE, "--format", "{{.Id}} {{.Digest}}"]
    )
    if not inspected:
        sys.exit(f"no image {IMAGE}; build it with `uv run scripts/oracle.py build`")
    image_id, _, digest = inspected.partition(" ")
    return {
        "engine": engine,
        "engine_version": run_text([engine, "--version"]),
        "image": IMAGE,
        "image_id": image_id,
        "image_digest": digest.strip() or "none (built locally)",
        "memory_limit": memory or "none",
    }


def container_argv(
    engine: str, memory: str | None, work: Path, script: str
) -> list[str]:
    """The command that runs a shell script in the oracle container."""
    return [
        engine,
        "run",
        "--rm",
        *(["--memory", memory] if memory else []),
        "-e",
        "PERL_HASH_SEED=0",
        "-v",
        f"{cache_dir() / 'data'}:/data:ro",
        "-v",
        f"{ORACLE}:/oracle:ro",
        "-v",
        f"{work}:/work",
        "-w",
        "/work",
        IMAGE,
        "sh",
        "-c",
        script,
    ]


def r997_script(case: Case, variant: str, timed: bool) -> str:
    """The shell script of one r997 run, with the Perl command under GNU time."""
    perl = (
        f"perl /opt/ldg/{variant}/linkdatagen.pl -data i -pedfile {case.ped.name} "
        f"-whichSamplesList {case.wsl.name} -callDir /data/{SMITH.as_posix()}/ "
        f"{' '.join(case.options[:2])} -annotDir annot {' '.join(case.options[2:])} "
        "-prog me,pl -MendelErrors removeSNPs -outputDir out"
    )
    prefix = "/usr/bin/time -v -o /work/time.txt " if timed else ""
    return f"{prefix}{perl} > /work/r997.log 2>&1"


def time_container_start(engine: str, repeat: int, work: Path) -> list[float]:
    """Wall seconds to start the container and run `true`, `repeat` times."""
    times = []
    for _ in range(repeat):
        start = time.perf_counter()
        subprocess.run(
            container_argv(engine, None, work, "true"),
            check=True,
            capture_output=True,
        )
        times.append(time.perf_counter() - start)
    return times


# --- The small suite --------------------------------------------------------------


def small_suite() -> list[Case]:
    """Families A and T of Smith et al. (2011), on the Illumina 610 annotation."""
    data = cache_dir() / "data"
    calls = data / SMITH
    annot = data / "annot" / "annotIllumina" / "annot610.txt"
    missing = [p for p in (calls, annot) if not p.exists()]
    if missing:
        sys.exit(f"missing {missing[0]}; run `uv run scripts/fetch_data.py`")
    pedigrees = ORACLE / "pedigrees"
    return [
        Case(
            f"fam{f}",
            pedigrees / f"fam{f}.ped",
            pedigrees / f"fam{f}.wsl",
            typed,
            calls,
            annot,
        )
        for f, typed in (("A", "A-7"), ("T", "T-1"))
    ]


SUITES: dict[str, Callable[[], list[Case]]] = {"small": small_suite}
"""Suites by name. A new suite (`vcf`, `genome`) returns its own cases."""


def prepare_case(case: Case, engine: str, work: Path) -> Path:
    """Make the annotation both programs read, outside the timed steps.

    r997 reads the annotation without the markers that `linkdatagen` drops, made by
    `tests/oracle/exact_annot.pl` from the family's FinalReports, so that both programs
    bin the same markers. `linkdatagen` reads the same file, as the oracle tests do.
    Returns that annotation.
    """
    setup = work / "setup" / case.name
    if setup.exists():
        shutil.rmtree(setup)
    setup.mkdir(parents=True)
    shutil.copy(case.ped, setup / case.ped.name)
    shutil.copy(case.wsl, setup / case.wsl.name)
    (setup / "annot").mkdir()
    script = (
        f"perl /oracle/exact_annot.pl /data/annot/annotIllumina/{case.source_annot.name} "
        f"/data/{SMITH.as_posix()}/ {case.wsl.name} {case.ped.name} > annot/{case.source_annot.name}"
    )
    subprocess.run(container_argv(engine, None, setup, script), check=True)
    return setup / "annot" / case.source_annot.name


def run_r997(
    case: Case,
    engine: str,
    memory: str | None,
    variant: str,
    work: Path,
    label: str,
    timed: bool,
) -> tuple[Measure | None, Path]:
    """One r997 run in a fresh folder; its measure comes from GNU time in the container."""
    run = work / "runs" / case.name / label
    if run.exists():
        shutil.rmtree(run)
    run.mkdir(parents=True)
    setup = work / "setup" / case.name
    shutil.copy(setup / case.ped.name, run)
    shutil.copy(setup / case.wsl.name, run)
    shutil.copytree(setup / "annot", run / "annot")
    done = subprocess.run(
        container_argv(engine, memory, run, r997_script(case, variant, timed)),
        check=False,
        capture_output=True,
        timeout=CONTAINER_TIMEOUT_S,
    )
    if not timed:
        return None, run
    try:
        measure = parse_gnu_time((run / "time.txt").read_text())
    except (OSError, ValueError):
        measure = Measure(0.0, 0.0, 0, ok=False)
    return Measure(
        measure.wall_s,
        measure.cpu_s,
        measure.max_rss_bytes,
        measure.ok and done.returncode == 0,
    ), run


def run_port(
    case: Case, annot: Path, work: Path, label: str, last_bin: bool = False
) -> tuple[Measure, Path]:
    """One `linkdatagen run --finalreport` run, measured as a child process.

    With `last_bin` the run uses r997's rule for the last marker of a chromosome
    (entry 4), set in the child process as the oracle tests set it. There is no option.
    """
    run = work / "runs" / case.name / label
    if run.exists():
        shutil.rmtree(run)
    run.mkdir(parents=True)
    out = run / "out"
    argv = [
        sys.executable,
        "-c",
        LAST_BIN_MAIN if last_bin else MAIN,
        "run",
        "--ped", str(case.ped),
        "--finalreport", str(case.calls / case.typed),
        "--annot", str(annot),
        "--pop", "CEU",
        "--out", str(out),
        "--sex-check", "off",
    ]  # fmt: skip
    return measure_command(argv, run, run / "linkdatagen.log"), out


def run_case(
    case: Case, engine: str, memory: str | None, repeat: int, work: Path
) -> dict:
    """Run one case: r997 and `linkdatagen` alternately, then `r997-tiebreak` once."""
    annot = prepare_case(case, engine, work)
    r997_runs: list[Measure] = []
    port_runs: list[Measure] = []
    for i in range(repeat):
        measure, r997_dir = run_r997(
            case, engine, memory, "r997", work, f"r997_{i}", True
        )
        r997_runs.append(measure or Measure(0.0, 0.0, 0, ok=False))
        port_measure, port_out = run_port(case, annot, work, f"port_{i}")
        port_runs.append(port_measure)
        print(
            f"{case.name} repeat {i + 1}/{repeat}: r997 {r997_runs[-1].wall_s:.1f}s, linkdatagen {port_runs[-1].wall_s:.1f}s",
            flush=True,
        )
    _, tiebreak_dir = run_r997(
        case, engine, memory, "r997-tiebreak", work, "r997-tiebreak", False
    )
    _, last_bin_out = run_port(case, annot, work, "port_last_bin", last_bin=True)
    theirs = r997_outputs(tiebreak_dir)
    comparison = compare_outputs(theirs, port_outputs(last_bin_out))
    ours = port_outputs(port_out)
    comparison["default_run_files_differing"] = count_differing(theirs, ours)
    comparison["r997_matches_tiebreak_files"] = sorted(
        n
        for n, p in r997_outputs(r997_dir).items()
        if n in theirs and p.read_bytes() != theirs[n].read_bytes()
    )
    return {
        "name": case.name,
        "r997": {"runs": [asdict(r) for r in r997_runs], **summarize_runs(r997_runs)},
        "linkdatagen": {
            "runs": [asdict(r) for r in port_runs],
            **summarize_runs(port_runs),
        },
        "comparison": comparison,
        "output_digest": output_digest(ours),
        "ok": all(r.ok for r in r997_runs + port_runs)
        and comparison["status"] != "unexpected",
    }


def input_checksums(cases: Iterable[Case], work: Path) -> dict[str, str]:
    """SHA-256 of every input file: pedigrees, sample lists, annotations and reports."""
    paths: set[Path] = set()
    for case in cases:
        paths |= {
            case.ped,
            case.wsl,
            case.source_annot,
            work / "setup" / case.name / "annot" / case.source_annot.name,
        }
        paths |= {case.calls / f"{case.typed}.FinalReport.txt"}
    return {
        (p.relative_to(work).as_posix() if work in p.parents else p.name): sha256_file(
            p
        )
        for p in sorted(paths)
        if p.is_file()
    }


# --- Report -----------------------------------------------------------------------


def fmt_range(summary: dict[str, float], scale: float = 1.0, digits: int = 1) -> str:
    """`median (min to max)` of a summary, divided by `scale`."""
    median, low, high = (summary[k] / scale for k in ("median", "min", "max"))
    return f"{median:.{digits}f} ({low:.{digits}f} to {high:.{digits}f})"


def ratio(a: dict[str, float], b: dict[str, float]) -> str:
    """The ratio of the medians of two summaries, r997 over `linkdatagen`."""
    return f"{a['median'] / b['median']:.1f}" if b["median"] else "n/a"


def comparison_text(comparison: dict) -> str:
    """One cell that says whether the outputs match."""
    if comparison["status"] == "same":
        return f"same ({comparison['files_compared']} files)"
    if comparison["status"] == "exempt":
        return (
            f"{comparison['files_identical']} of {comparison['files_compared']} files identical, "
            f"{len(comparison['exempt'])} exempt (see below)"
        )
    return "UNEXPECTED: " + "; ".join(comparison["unexpected"])


def exempt_lines(case: dict) -> list[str]:
    """The exempt files of a case with their entries, and the count of the timed run."""
    comparison = case["comparison"]
    by_entry: dict[int, list[str]] = {}
    for name, entry in comparison["exempt"].items():
        by_entry.setdefault(entry, []).append(name)
    lines = [
        f"- {case['name']}: {comparison['files_identical']} of {comparison['files_compared']} files identical."
    ]
    lines += [
        f"    - Entry {entry}: {', '.join(sorted(names)) if len(names) < 4 else str(len(names)) + ' files'}"
        for entry, names in sorted(by_entry.items())
    ]
    lines += [f"    - UNEXPECTED: {item}" for item in comparison["unexpected"]]
    lines.append(
        f"    - For information, the timed default run differs from r997-tiebreak in {comparison['default_run_files_differing']} files (entry 4)."
    )
    return lines


def render_report(results: dict) -> str:
    """The Markdown report of a benchmark run."""
    host, box, start = (
        results["host"],
        results["container"],
        results["container_start_s"],
    )
    lines = [
        f"# Benchmark: {results['suite']} suite",
        "",
        (
            "Times are wall seconds; CPU is user plus system seconds; memory is the "
            "peak resident set in MiB. Cells give the median and, in brackets, the "
            f"range over {results['repeat']} repeat(s). Ratios are r997 over `linkdatagen`."
        ),
        "",
        "| Family | Program | Wall (s) | CPU (s) | Peak memory (MiB) |",
        "| --- | --- | --- | --- | --- |",
    ]
    for case in results["cases"]:
        for key, label in (("r997", "r997"), ("linkdatagen", "linkdatagen")):
            r = case[key]
            lines.append(
                f"| {case['name']} | {label} | {fmt_range(r['wall_s'])} | {fmt_range(r['cpu_s'])} | {fmt_range(r['max_rss_bytes'], 2**20, 0)} |"
            )
    lines += [
        "",
        "| Family | Wall ratio | CPU ratio | Memory ratio | Output comparison |",
        "| --- | --- | --- | --- | --- |",
    ]
    for case in results["cases"]:
        a, b = case["r997"], case["linkdatagen"]
        lines.append(
            f"| {case['name']} | {ratio(a['wall_s'], b['wall_s'])} | {ratio(a['cpu_s'], b['cpu_s'])} | {ratio(a['max_rss_bytes'], b['max_rss_bytes'])} | {comparison_text(case['comparison'])} |"
        )
    failed = [c["name"] for c in results["cases"] if not c["ok"]]
    lines += [
        "",
        f"Result: {'FAILED for ' + ', '.join(failed) if failed else 'every run finished and every output matches the known state'}.",
        "",
        "## Container",
        "",
        f"- Engine: {box['engine_version']}",
        f"- Image: {box['image']}, id {box['image_id']}, digest {box['image_digest']}",
        f"- Memory limit: {box['memory_limit']}",
        f"- Time to start an empty container: {fmt_range(summarize(start), 1.0, 2)} s. The r997 times above are measured inside the container and do not include it.",
        "",
        "## Host",
        "",
        f"- Date: {host['date']}",
        f"- CPU: {host['cpu']}, {host['cores']} cores, {host['memory_bytes'] / 2**30:.1f} GiB memory",
        f"- Operating system: {host['os']}",
        f"- File system of the work folder: {host['work_filesystem']}",
        f"- Python {host['python']}, polars {host['polars']}, numpy {host['numpy']}, cyvcf2 {host['cyvcf2']}, linkdatagen {host['linkdatagen']}",
        f"- Git commit: {host['git_commit']}",
        "",
        "## Output comparison",
        "",
        "r997-tiebreak against `linkdatagen` with r997's rule for the last marker of a chromosome (entry 4), in an untimed run. Files not listed are identical byte for byte.",
        "",
        *[line for c in results["cases"] for line in exempt_lines(c)],
        "",
        "## Output digests",
        "",
        "| Family | SHA-256 of the linkdatagen outputs |",
        "| --- | --- |",
        *[f"| {c['name']} | `{c['output_digest']}` |" for c in results["cases"]],
        "",
        "## Inputs (SHA-256)",
        "",
        *[f"- `{name}`: `{digest}`" for name, digest in results["inputs"].items()],
        "",
    ]
    return "\n".join(lines)


# --- Commands ---------------------------------------------------------------------


def run_command(args: argparse.Namespace) -> int:
    """Run a suite and write `results.json` and `report.md`."""
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    engine = find_engine()
    container = container_record(engine, args.memory)
    cases = SUITES[args.suite]()
    results = {
        "suite": args.suite,
        "repeat": args.repeat,
        "host": host_record(out),
        "container": container,
        "container_start_s": time_container_start(engine, max(args.repeat, 3), out),
        "cases": [run_case(c, engine, args.memory, args.repeat, out) for c in cases],
    }
    results["inputs"] = input_checksums(cases, out)
    (out / "results.json").write_text(json.dumps(results, indent=1) + "\n")
    report = render_report(results)
    (out / "report.md").write_text(report)
    print(report)
    return 0 if all(c["ok"] for c in results["cases"]) else 1


def report_command(args: argparse.Namespace) -> int:
    """Write `report.md` again from the `results.json` of a run."""
    folder = Path(args.folder)
    results = json.loads((folder / "results.json").read_text())
    report = render_report(results)
    (folder / "report.md").write_text(report)
    print(report)
    return 0 if all(c["ok"] for c in results["cases"]) else 1


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = parser.add_subparsers(dest="command", required=True)
    p_run = sub.add_parser("run", help="Run a suite.")
    p_run.add_argument("--suite", choices=sorted(SUITES), required=True)
    p_run.add_argument("--out", required=True, help="Folder for the runs and results.")
    p_run.add_argument(
        "--repeat",
        type=positive_int,
        default=3,
        help="Runs of each program (default 3).",
    )
    p_run.add_argument(
        "--memory", help="Memory limit of the container, such as 8g (default none)."
    )
    p_rep = sub.add_parser("report", help="Write report.md from a results folder.")
    p_rep.add_argument("folder")
    args = parser.parse_args()
    sys.exit(run_command(args) if args.command == "run" else report_command(args))


if __name__ == "__main__":
    main()
