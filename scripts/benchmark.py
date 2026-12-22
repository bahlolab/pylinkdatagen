# /// script
# requires-python = ">=3.12"
# dependencies = ["pylinkdatagen"]
#
# [tool.uv.sources]
# pylinkdatagen = { path = "..", editable = true }
# ///
"""Time `linkdatagen` against the Perl r997 on the same inputs and the same machine.

  uv run scripts/benchmark.py prepare --suite vcf     # once; the `small` suite needs none
  uv run scripts/benchmark.py run --suite small --out RESULTS [--repeat 3] [--r997-limit S]
  uv run scripts/benchmark.py report RESULTS

`run` runs each case of the suite with plain r997 (inside the oracle container) and with
`linkdatagen`, one after the other, `--repeat` times each. It runs `r997-tiebreak` once
and compares its outputs with those of `linkdatagen`. It writes `results.json` and
`report.md` to RESULTS. `report` writes `report.md` again from `results.json`.

Wall time, CPU time and peak resident memory are measured on the process that runs the
program: `r997` under GNU `time` inside the podman container (with apptainer, from
outside, as `linkdatagen`), `linkdatagen` as a child process (`wait4`). The time to start
an empty container is measured on its own. The suites are `small`, the Smith et al.
(2011) Illumina families A and T, `vcf`, the 1000 Genomes CEU trio on hg19 (chromosomes
22 and X) through the VCF readers, and `genome`, the same trio on chromosomes 1 to 22 and
X. Add a suite by writing a function that returns a list of `Case` and registering it in
`SUITES`.

Needs podman and the oracle image (`uv run scripts/oracle.py build`), or apptainer and a
sif file of the image in `PYLINKDATAGEN_ORACLE_SIF`, and the public data
(`uv run scripts/fetch_data.py` for `small`; `prepare --suite vcf` or `--suite genome`,
which also needs samtools and bcftools, for the trio suites). See docs/benchmarks.md.
"""

import argparse
import gzip
import hashlib
import itertools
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
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, replace
from datetime import UTC, datetime
from functools import partial
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

from pylinkdatagen.io.annotation_v2 import read_header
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
    return Path(os.environ.get("PYLINKDATAGEN_CACHE", default)).resolve()


@dataclass(frozen=True)
class Measure:
    """Cost of one run of one program."""

    wall_s: float
    cpu_s: float
    max_rss_bytes: int
    ok: bool = True
    exit_code: int = 0

    @property
    def stopped(self) -> bool:
        """Whether the run was stopped at the time limit (the exit code of `timeout`)."""
        return self.exit_code == TIMEOUT_EXIT


TIMEOUT_EXIT = 124
"""The exit code of GNU `timeout` when it stops the command."""


def was_stopped(run: dict) -> bool:
    """Whether a run of `results.json` was stopped at the time limit."""
    return run.get("exit_code") == TIMEOUT_EXIT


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
    prep: Path | None = None
    """Folder of the prepared inputs of the `vcf` suite. Set only for a case that reads
    VCFs: `calls` is then its `vcf` folder and `source_annot` the version-2 annotation."""
    regions: tuple[str, ...] = ()
    """Contigs of a case that reads VCFs, as `--regions` gets them."""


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
        exit_code=child.returncode,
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
    signal = re.search(r"^\s*Command terminated by signal (\d+)", text, re.MULTILINE)
    if signal:
        # GNU time writes no exit status for a command that a signal ended.
        code = 128 + int(signal[1])
    else:
        code = int(exit_status[1]) if exit_status else 0
    return Measure(
        wall_s=parse_elapsed(field_of("Elapsed (wall clock) time (h:mm:ss or m:ss)")),
        cpu_s=float(field_of("User time (seconds)"))
        + float(field_of("System time (seconds)")),
        max_rss_bytes=int(field_of("Maximum resident set size (kbytes)")) * 1024,
        ok=code == 0,
        exit_code=code,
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

SIF_ENV = "PYLINKDATAGEN_ORACLE_SIF"
"""The variable that names the apptainer image file (`.sif`) of the oracle image."""


def find_engine() -> str:
    """The container engine: apptainer when a sif file is named, else podman."""
    if os.environ.get(SIF_ENV):
        if shutil.which("apptainer"):
            return "apptainer"
        sys.exit(f"{SIF_ENV} is set, but apptainer is not on the PATH")
    if shutil.which("podman"):
        return "podman"
    sys.exit(
        f"podman is not on the PATH and {SIF_ENV} is not set; r997 runs in the "
        "oracle container (see docs/benchmarks.md)"
    )


def oracle_sif() -> Path:
    """The sif file of the oracle image that `PYLINKDATAGEN_ORACLE_SIF` names."""
    sif = Path(os.environ.get(SIF_ENV, "")).resolve()
    if not sif.is_file():
        sys.exit(f"{SIF_ENV} does not name a file: {sif}")
    return sif


def positive_int(text: str) -> int:
    """An argparse type for a count of at least 1."""
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError(f"must be at least 1, not {value}")
    return value


ARCH_NAMES = {"x86_64": "amd64", "AMD64": "amd64", "aarch64": "arm64"}


def engine_arch(engine: str) -> str:
    """The CPU architecture that the container engine runs on, as images name it."""
    arch = (
        run_text([engine, "info", "--format", "{{.Host.Arch}}"]) or platform.machine()
    )
    return ARCH_NAMES.get(arch, arch)


def check_image_arch(image_arch: str, host: str) -> None:
    """Stop when the image is for another CPU, because r997 then runs under emulation."""
    if image_arch != host:
        sys.exit(
            f"the image {IMAGE} is built for {image_arch} and the container engine runs on {host}, "
            "so r997 runs under emulation and its times are too long. Build the image "
            "for this machine with `uv run scripts/oracle.py build`."
        )


def container_record(engine: str, memory: str | None, work: Path) -> dict:
    """Engine, version, image digest and memory limit of the container.

    With podman, r997 is measured by GNU time inside the container. With apptainer it is
    measured from outside, so its numbers include the start of the container.
    """
    if engine == "apptainer":
        if memory:
            sys.exit("--memory needs podman; apptainer sets no memory limit here")
        sif = oracle_sif()
        inside = run_text(container_argv(engine, None, work, "uname -m"))
        if not inside:
            sys.exit(f"apptainer cannot run {sif}")
        image_arch = ARCH_NAMES.get(inside, inside)
        check_image_arch(
            image_arch, ARCH_NAMES.get(platform.machine(), platform.machine())
        )
        return {
            "engine": engine,
            "engine_version": run_text([engine, "--version"]),
            "image": str(sif),
            "image_id": f"sha256:{sha256_file(sif)} (the sif file)",
            "image_arch": image_arch,
            "image_digest": "none (a sif file)",
            "memory_limit": "none",
            "r997_measured": "outside",
        }
    inspected = run_text(
        [engine, "image", "inspect", IMAGE,
         "--format", "{{.Id}} {{.Architecture}} {{.Digest}}"]
    )  # fmt: skip
    if not inspected:
        sys.exit(f"no image {IMAGE}; build it with `uv run scripts/oracle.py build`")
    image_id, image_arch, *digest = inspected.split(" ")
    check_image_arch(image_arch, engine_arch(engine))
    digest = " ".join(digest)
    return {
        "engine": engine,
        "engine_version": run_text([engine, "--version"]),
        "image": IMAGE,
        "image_id": image_id,
        "image_arch": image_arch,
        "image_digest": digest.strip() or "none (built locally)",
        "memory_limit": memory or "none",
        "r997_measured": "inside",
    }


def container_argv(
    engine: str, memory: str | None, work: Path, script: str
) -> list[str]:
    """The command that runs a shell script in the oracle container."""
    data = cache_dir() / "data"
    mounts = [(data, "/data", True)] if data.is_dir() else []
    mounts += [(ORACLE, "/oracle", True), (work, "/work", False)]
    if engine == "apptainer":
        binds = [
            a
            for source, target, ro in mounts
            for a in ("--bind", f"{source}:{target}" + (":ro" if ro else ""))
        ]
        return [
            "apptainer", "exec", "--cleanenv", "--env", "PERL_HASH_SEED=0",
            *binds, "--pwd", "/work", str(oracle_sif()), "sh", "-c", script,
        ]  # fmt: skip
    volumes = [
        a
        for source, target, ro in mounts
        for a in ("-v", f"{source}:{target}" + (":ro" if ro else ""))
    ]
    return [
        engine, "run", "--rm",
        *(["--memory", memory] if memory else []),
        "-e", "PERL_HASH_SEED=0",
        *volumes, "-w", "/work", IMAGE, "sh", "-c", script,
    ]  # fmt: skip


def limited(command: str, limit: float | None) -> str:
    """A command under GNU `timeout` when there is a limit, else as it is.

    `timeout` sends TERM at the limit and exits with 124. If the command is still
    running 10 s later, it sends KILL and exits with 137.
    """
    return f"timeout -k 10 {limit:.0f} {command}" if limit else command


KILLED_EXITS = (137, 9, -9)
"""Exit codes of a run that KILL ended: from `timeout`, from GNU time, from `wait4`."""


def limit_exit(code: int, limit: float | None, wall_s: float) -> int:
    """The exit code of a limited run, with a KILL at the limit counted as a stop (124).

    A KILL before the limit has another cause, for example a memory limit, and stays a
    failure.
    """
    at_limit = limit is not None and wall_s >= limit
    return TIMEOUT_EXIT if at_limit and code in KILLED_EXITS else code


def run_in_container(
    engine: str,
    memory: str | None,
    run: Path,
    command: str,
    name: str,
    limit: float | None = None,
) -> Measure:
    """Run one r997 step in the container and measure it, with an optional time limit.

    With podman the step runs under GNU time inside the container, which writes
    `time_<name>.txt`. With apptainer the container runs as a child process with no
    virtual machine, so it is measured from outside as `linkdatagen` is.
    """
    if engine == "apptainer":
        measure = measure_command(
            container_argv(engine, memory, run, limited(command, limit)),
            run,
            run / f"container_{name}.log",
        )
        code = limit_exit(measure.exit_code, limit, measure.wall_s)
        return replace(measure, exit_code=code)
    timed = f"/usr/bin/time -v -o /work/time_{name}.txt {limited(command, limit)}"
    done = subprocess.run(
        container_argv(engine, memory, run, timed), check=False, capture_output=True
    )
    measure = read_time(run / f"time_{name}.txt")
    code = limit_exit(measure.exit_code or done.returncode, limit, measure.wall_s)
    return Measure(
        measure.wall_s,
        measure.cpu_s,
        measure.max_rss_bytes,
        measure.ok and done.returncode == 0,
        code,
    )


def r997_script(case: Case, variant: str) -> str:
    """The shell command of one r997 run on FinalReports."""
    return (
        f"perl /opt/ldg/{variant}/linkdatagen.pl -data i -pedfile {case.ped.name} "
        f"-whichSamplesList {case.wsl.name} -callDir /data/{SMITH.as_posix()}/ "
        f"{' '.join(case.options[:2])} -annotDir annot {' '.join(case.options[2:])} "
        "-prog me,pl -MendelErrors removeSNPs -outputDir out > /work/r997.log 2>&1"
    )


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


# --- The vcf suite ----------------------------------------------------------------

HG19_SAMPLES = ("NA12891", "NA12892", "NA12878")
"""Father, mother and daughter, in the order of rows 1 to 3 of `ceu_trio.ped`."""
HG19_REF_URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/phase2_reference_assembly_sequence"
HG19_REF_SIZE = 892326179
HG19_REF_SUMS = {
    "hs37d5.fa.gz": "e9157e19a95e01dfc47080b5b6aa559c861de90b9934c2ea7c49cd5ec49e0285",
    "hs37d5.fa.gz.fai": "1eab7540d4b62ef0b43b50581d027be37c1ee57da9e9cb75957e750641c8630c",
    "hs37d5.fa.gz.gzi": "4542808776e9376b2593cf461987d567f4b08d05babb6373a716591297cc9805",
}
# The public S3 copy of the 1000 Genomes FTP tree. The EBI server holds the same files
# but drops long reads.
HG19_BAM_URL = "https://1000genomes.s3.amazonaws.com/phase3/data"
HG19_BAM_NAME = "{sample}.mapped.ILLUMINA.bwa.CEU.high_coverage_pcr_free.20130906.bam"
HG19_ANNOT = "grch37_1kg_p3_decode2019"
WINDOW = 5_000_000
"""Bases of one BAM read. One read of a whole chromosome takes hours and fails when the
connection drops."""
VCF_TOOLS = ("samtools", "bcftools", "bgzip", "tabix", "curl", "uv")
VCF_MANIFEST = "prepared.json"
REQUEST = "request.json"


@dataclass(frozen=True)
class TrioSuite:
    """A suite of the CEU trio on hg19: its contigs and the name of its full case."""

    name: str
    contigs: tuple[str, ...]
    case_name: str


VCF_SUITE = TrioSuite("vcf", ("22", "X"), "ceu_trio_22_X")
GENOME_SUITE = TrioSuite(
    "genome", (*(str(n) for n in range(1, 23)), "X"), "ceu_trio_genome"
)
TRIO_SUITES = {s.name: s for s in (VCF_SUITE, GENOME_SUITE)}


def cut_name(contigs: tuple[str, ...]) -> str:
    """File name of the release annotation cut to `contigs`."""
    return f"release_{'_'.join(contigs)}.tsv.gz"


def finished_cut(prep: Path, contigs: tuple[str, ...]) -> Path:
    """The cut annotation of a prepared folder.

    A finished `annot` folder keeps the cut that it holds, also one made under an older
    naming rule; a folder without one gets the name for `contigs`.
    """
    held = sorted((prep / "annot").glob("release_*.tsv.gz"))
    return held[0] if len(held) == 1 else prep / "annot" / cut_name(contigs)


def prep_dir(suite: TrioSuite) -> Path:
    """The cache folder of the prepared inputs of a suite."""
    return cache_dir() / "benchmark" / suite.name


def reference_dir() -> Path:
    """The folder of hs37d5, shared by the suites.

    A `vcf` folder made before the reference was shared holds it in `benchmark/vcf/ref`.
    That copy is used when the shared folder has none, and nothing is moved.
    """
    shared = cache_dir() / "benchmark" / "ref"
    legacy = prep_dir(VCF_SUITE) / "ref"
    fasta = "hs37d5.fa.gz"
    if not (shared / fasta).is_file() and (legacy / fasta).is_file():
        return legacy
    return shared


def require_tools(names: Iterable[str]) -> None:
    """Stop with a message when a program is not on the PATH."""
    missing = [n for n in names if not shutil.which(n)]
    if missing:
        sys.exit(
            f"not on the PATH: {', '.join(missing)} (install samtools and bcftools)"
        )


def download(url: str, dest: Path) -> None:
    """Download a file with curl, five tries, into `dest` (through a `.part` file).

    The `.part` name holds the process id, so two preparations that share a folder do
    not write to one file. A failed download leaves no `.part` file.
    """
    part = dest.with_name(f"{dest.name}.{os.getpid()}.part")
    try:
        subprocess.run(
            ["curl", "-fsSL", "--retry", "5", "-o", str(part), url], check=True
        )
        part.rename(dest)
    finally:
        part.unlink(missing_ok=True)


def fetch_reference(ref: Path) -> None:
    """Download hs37d5 with its index, and check the size and SHA-256 of each file.

    A file that fails a check is removed, so that the next run downloads it again.
    """
    ref.mkdir(parents=True, exist_ok=True)
    for name in HG19_REF_SUMS:
        if not (ref / name).is_file():
            download(f"{HG19_REF_URL}/{name}", ref / name)
    fasta = ref / "hs37d5.fa.gz"
    if fasta.stat().st_size != HG19_REF_SIZE:
        fasta.unlink()
        sys.exit(f"hs37d5.fa.gz is not {HG19_REF_SIZE} bytes; removed, run again")
    for name, want in HG19_REF_SUMS.items():
        if sha256_file(ref / name) != want:
            (ref / name).unlink()
            sys.exit(f"{name} has a wrong SHA-256; removed, run again")


def fetch_annotation(release: str | None) -> Path:
    """The path of the GRCh37 release annotation; `annot fetch` checks its SHA-256."""
    argv = [sys.executable, "-c", MAIN, "annot", "fetch", HG19_ANNOT]
    if release:
        argv += ["--release", release]
    done = subprocess.run(argv, check=False, stdout=subprocess.PIPE, text=True)
    if done.returncode != 0 or not done.stdout.strip():
        sys.exit(f"`linkdatagen annot fetch {HG19_ANNOT}` failed; its message is above")
    return Path(done.stdout.strip().splitlines()[-1])


def windows(length: int, step: int = WINDOW) -> list[tuple[int, int]]:
    """The 1-based windows of `step` bases that cover a contig of `length` bases."""
    return [(a, min(a + step - 1, length)) for a in range(1, length + 1, step)]


def parse_test_region(text: str) -> tuple[str, int, int]:
    """A test region such as `22:20000000-20050000` as (contig, start, end)."""
    found = re.fullmatch(r"([0-9]+|X):(\d+)-(\d+)", text)
    if not found or int(found[2]) > int(found[3]):
        raise argparse.ArgumentTypeError(f"{text!r} is not CONTIG:START-END")
    return found[1], int(found[2]), int(found[3])


def read_windows(
    contig: str,
    length: int,
    limit: list[tuple[str, int, int]] | None,
    step: int = WINDOW,
) -> list[tuple[int, int]]:
    """The windows to read on a contig: all of it, or only those of the test regions."""
    if limit is None:
        return windows(length, step)
    return [
        (a + start - 1, b + start - 1)
        for c, start, end in limit
        if c == contig
        for a, b in windows(min(end, length) - start + 1, step)
    ]


def sort_test_regions(
    regions: list[tuple[str, int, int]] | None, contigs: tuple[str, ...]
) -> list[tuple[str, int, int]] | None:
    """Test regions in the order of `contigs` and of position.

    Stops on a region outside `contigs` and on two regions that overlap.
    """
    if regions is None:
        return None
    for region in regions:
        if region[0] not in contigs:
            sys.exit(
                f"the test region {region} is not on a contig of the suite ({', '.join(contigs)})"
            )
    ordered = sorted(regions, key=lambda r: (contigs.index(r[0]), r[1]))
    for first, second in itertools.pairwise(ordered):
        if first[0] == second[0] and second[1] <= first[2]:
            sys.exit(f"the test regions {first} and {second} overlap")
    return ordered


def used_contigs(
    suite: TrioSuite, limit: list[tuple[str, int, int]] | None
) -> tuple[str, ...]:
    """The contigs that a preparation covers: those of the suite, or of the test regions."""
    if limit is None:
        return suite.contigs
    return tuple(c for c in suite.contigs if any(r[0] == c for r in limit))


def keep_targets_in(path: Path, limit: list[tuple[str, int, int]]) -> int:
    """Keep only the target sites inside the test regions; return how many are left."""
    kept = [
        line
        for line in path.read_text().splitlines()
        if any(
            (f := line.split("\t"))[0] == c and start <= int(f[1]) <= end
            for c, start, end in limit
        )
    ]
    path.write_text("".join(f"{line}\n" for line in kept))
    return len(kept)


def contig_lengths(fai: Path) -> dict[str, int]:
    """Contig name and length from a FASTA index."""
    return {
        f[0]: int(f[1]) for f in (ln.split("\t") for ln in fai.read_text().splitlines())
    }


def check_bam_header(
    header: str, lengths: dict[str, int], wanted: tuple[str, ...]
) -> None:
    """Stop unless the BAM is on hs37d5: contigs without `chr`, lengths as the reference."""
    contigs = {
        m[1]: int(m[2])
        for m in re.finditer(r"^@SQ\tSN:(\S+)\tLN:(\d+)", header, re.MULTILINE)
    }
    if "hs37d5" not in contigs or any(c.startswith("chr") for c in contigs):
        sys.exit("the BAM is not on the hs37d5 reference")
    for contig in wanted:
        if contigs.get(contig) != lengths[contig]:
            sys.exit(
                f"contig {contig} differs: reference {lengths[contig]}, BAM {contigs.get(contig)}"
            )


def fetch_window(
    bam: str,
    index: Path,
    region: str,
    bounds: tuple[int, int],
    dest: Path,
    tries: int = 5,
) -> None:
    """Write every read that overlaps a window, trying again when the read fails."""
    start, end = bounds
    part = dest.with_name(dest.name + ".part")
    for attempt in range(1, tries + 1):
        read = subprocess.run(
            ["samtools", "view", "-b", "-o", str(part), "-X", bam, str(index),
             f"{region}:{start}-{end}"],
            check=False,
        )  # fmt: skip
        check = subprocess.run(["samtools", "quickcheck", str(part)], check=False)
        if read.returncode == 0 and check.returncode == 0:
            part.rename(dest)
            return
        print(f"window {region}:{start}-{end}: try {attempt} failed", file=sys.stderr)
        time.sleep(attempt * 30)
    sys.exit(f"window {region}:{start}-{end} failed {tries} times")


def window_targets(
    targets: Path, region: str, bounds: tuple[int, int], dest: Path
) -> int:
    """Write the target sites with start <= POS <= end to `dest`; return how many."""
    start, end = bounds
    found = subprocess.run(
        ["tabix", str(targets), f"{region}:{start}-{end}"],
        check=True, capture_output=True, text=True,
    )  # fmt: skip
    dest.write_text(found.stdout)
    return len(found.stdout.splitlines())


def call_bam(ref: Path, targets: Path, bam: Path, dest: Path) -> None:
    """Call every target site of a BAM, as `hg19_trio_calls.sbatch` does.

    `mpileup -I` skips indel calling, so no record carries INFO/INDEL. `call` has no `-v`,
    so homozygous reference sites stay, and ploidy stays diploid on X, because r997 stops
    on a one-allele GT.
    """
    mpileup = subprocess.Popen(
        ["bcftools", "mpileup", "-f", str(ref), "-T", str(targets),
         "-I", "-a", "FORMAT/DP", "-Ou", str(bam)],
        stdout=subprocess.PIPE,
    )  # fmt: skip
    call = subprocess.Popen(
        ["bcftools", "call", "-m", "-a", "GQ", "-Ov", "-o", str(dest)],
        stdin=mpileup.stdout,
    )
    # Close the parent's copy of the pipe, so that mpileup stops when call fails.
    assert mpileup.stdout is not None
    mpileup.stdout.close()
    if call.wait() != 0 or mpileup.wait() != 0:
        sys.exit(f"bcftools mpileup or call failed for {bam.name}")


def call_window(
    bam_url: str,
    index: Path,
    prep: Path,
    work: Path,
    region: str,
    bounds: tuple[int, int],
) -> Path | None:
    """Read one window, call its target sites, and delete the window BAM.

    A window VCF that is finished stays on disk, so a run that stopped goes on where it
    was. It is written under a temporary name and renamed when complete. A window with
    no target site makes no read and no call, and the result is None.
    """
    name = f"{region}_{bounds[0]:09d}"
    done = work / f"{name}.vcf"
    if done.is_file():
        return done
    targets = work / f"{name}.targets.tsv"
    count = window_targets(prep / "annot" / "targets.tsv.gz", region, bounds, targets)
    if count == 0:
        targets.unlink()
        return None
    window_bam = work / f"{name}.bam"
    fetch_window(bam_url, index, region, bounds, window_bam)
    subprocess.run(["samtools", "index", str(window_bam)], check=True)
    part = work / f"{name}.vcf.part"
    call_bam(reference_dir() / "hs37d5.fa.gz", targets, window_bam, part)
    part.rename(done)
    for path in (window_bam, Path(f"{window_bam}.bai"), targets):
        path.unlink()
    return done


def call_windows(
    sample: str,
    prep: Path,
    lengths: dict[str, int],
    contigs: tuple[str, ...],
    jobs: int = 4,
    limit: list[tuple[str, int, int]] | None = None,
    step: int = WINDOW,
) -> Path:
    """Call `contigs` of a public BAM window by window; return one raw VCF.

    Each window of `step` bases is read, called and deleted on its own, so the disk
    holds at most `jobs` window BAMs. Each target site is called in the one window that
    holds it, from every read that overlaps it. The window VCFs are joined in contig
    and position order. `prepare_vcf` deletes them when the sample is finished.
    """
    bam = f"{HG19_BAM_URL}/{sample}/high_coverage_alignment/{HG19_BAM_NAME.format(sample=sample)}"
    work = prep / "bam" / f"{sample}.windows"
    work.mkdir(parents=True, exist_ok=True)
    header = subprocess.run(
        ["samtools", "view", "-H", bam], check=True, capture_output=True, text=True
    ).stdout
    check_bam_header(header, lengths, contigs)
    index = prep / "bam" / f"{sample}.source.bai"
    download(f"{bam}.bai", index)
    todo = [(c, w) for c in contigs for w in read_windows(c, lengths[c], limit, step)]
    with ThreadPoolExecutor(jobs) as pool:
        found = list(
            pool.map(lambda t: call_window(bam, index, prep, work, t[0], t[1]), todo)
        )
    parts = [str(f) for f in found if f is not None]
    raw = prep / "vcf" / f"{sample}.raw.vcf"
    subprocess.run(["bcftools", "concat", "-Ov", "-o", str(raw), *parts], check=True)
    return raw


def finish_sample(sample: str, prep: Path, raw: Path) -> None:
    """Check, rename and index the joined calls, and write the table of fields.

    The result is one VCF with `chr` contigs, and a table of the fields that
    `scripts/hg19_reader_compare.py` explains calls with.
    """
    final = prep / "vcf" / f"{sample}.vcf.gz"
    part = final.with_name(final.name + ".part")
    query = subprocess.run(
        ["bcftools", "query", "-f", "%INFO/MQ\t[%DP]\n", str(raw)],
        check=True, capture_output=True, text=True,
    )  # fmt: skip
    check_mq_dp(query.stdout.splitlines()[:1000])
    subprocess.run(
        ["bcftools", "annotate", "--rename-chrs", str(prep / "annot" / "rename_chr.txt"),
         "-Oz", "-o", str(part), str(raw)],
        check=True,
    )  # fmt: skip
    table = subprocess.run(
        ["bcftools", "query", "-f", FIELDS_FORMAT, str(part)],
        check=True, capture_output=True,
    )  # fmt: skip
    fields = prep / "fields" / f"{sample}.tsv.gz"
    with gzip.open(fields.with_name(fields.name + ".part"), "wb") as handle:
        handle.write(table.stdout)
    fields.with_name(fields.name + ".part").rename(fields)
    part.rename(final)
    subprocess.run(["tabix", "-f", "-p", "vcf", str(final)], check=True)


FIELDS_FORMAT = (
    "%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/MQ\t%INFO/INDEL\t[%GT\t%DP\t%GQ]\n"
)


def check_mq_dp(lines: list[str]) -> None:
    """Stop when the first records carry no INFO/MQ or no FORMAT/DP: r997 would skip all."""
    fields = [ln.split("\t") for ln in lines]
    with_mq = sum(f[0] != "." for f in fields)
    with_dp = sum(len(f) > 1 and f[1] != "." for f in fields)
    if not fields or not with_mq or not with_dp:
        sys.exit(
            "the calls carry no INFO/MQ or no FORMAT/DP; r997 would skip every record"
        )


def cut_annotation(source: Path, dest: Path, contigs: tuple[str, ...]) -> int:
    """Write the rows of `contigs` of an annotation, with every header line as it was.

    The rows keep their text. The file is written under a temporary name and renamed.
    Returns the number of rows kept.
    """
    header = read_header(source)
    column = header.columns.index("chrom")
    part = dest.with_name(dest.name + ".part")
    kept = 0
    # No file name and a zero time in the gzip header: the bytes depend on the rows only.
    with (
        gzip.open(source, "rt") as src,
        part.open("wb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as out,
    ):
        for number, line in enumerate(src):
            if number < header.lines or line.split("\t", column + 1)[column] in contigs:
                out.write(line.encode())
                kept += number >= header.lines
    part.rename(dest)
    return kept


def prepare_targets(
    prep: Path,
    annotation: Path,
    contigs: tuple[str, ...],
    limit: list[tuple[str, int, int]] | None = None,
) -> None:
    """Write the annotations of both programs and the call targets for `contigs`.

    Everything goes into `annot.part`, which is renamed to `annot` at the end, so a
    folder `annot` is a finished one and a later preparation of the same request skips this.
    """
    done, work = prep / "annot", prep / "annot.part"
    if done.is_dir():
        return
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    # The cut comes first, so that no step holds the genome-wide annotation in memory.
    cut = work / cut_name(contigs)
    cut_annotation(annotation, cut, contigs)
    subprocess.run(
        ["uv", "run", str(ROOT / "scripts" / "oracle_vcf.py"), "annot",
         "--annot", str(cut), "--pop", "CEU",
         "--regions", ",".join(contigs), "--out", str(work)],
        check=True,
    )  # fmt: skip
    if limit is not None:
        sites = keep_targets_in(work / "targets.tsv", limit)
        if sites == 0:
            sys.exit("the test regions hold no target site of the annotation")
        print(f"{sites} target sites in the test regions")
    subprocess.run(["bgzip", "-f", str(work / "targets.tsv")], check=True)
    subprocess.run(
        ["tabix", "-f", "-s1", "-b2", "-e2", str(work / "targets.tsv.gz")], check=True
    )
    (work / "rename_chr.txt").write_text("".join(f"{c}\tchr{c}\n" for c in contigs))
    work.rename(done)


def write_atomic(path: Path, text: str) -> None:
    """Write a small file under a temporary name and rename it."""
    part = path.with_name(path.name + ".part")
    part.write_text(text)
    part.rename(path)


def check_request(prep: Path, request: dict) -> None:
    """Stop when the folder holds files of another preparation, or of an unmarked one.

    The marker `request.json` names the test regions and the annotation of the
    preparation that wrote the files. Nothing is deleted.
    """
    marker = prep / REQUEST
    earlier = [prep / VCF_MANIFEST, prep / "annot"] + [
        f for sub in ("vcf", "bam", "fields") for f in (prep / sub).glob("*")
    ]
    if marker.is_file():
        same = json.loads(marker.read_text()) == json.loads(json.dumps(request))
    else:
        same = not any(f.exists() for f in earlier)
    if not same:
        sys.exit(
            f"{prep} holds files of another preparation (other test regions or "
            "annotation, or none recorded). Delete the folder, or use another "
            "PYLINKDATAGEN_CACHE."
        )


def vcf_records_sha256(vcf: Path) -> str:
    """SHA-256 of the records of a VCF. The header holds paths and a date, so it is left out."""
    records = subprocess.run(
        ["bcftools", "view", "-H", str(vcf)], check=True, capture_output=True
    ).stdout
    return hashlib.sha256(records).hexdigest()


def prepare_trio(suite: TrioSuite, args: argparse.Namespace) -> None:
    """Make the inputs of a trio suite in the cache. A finished sample is not redone."""
    require_tools(VCF_TOOLS)
    limit = sort_test_regions(args.test_region or None, suite.contigs)
    contigs = used_contigs(suite, limit)
    prep = prep_dir(suite)
    annotation = fetch_annotation(args.annot_release)
    request = {"test_regions": limit, "annotation_sha256": sha256_file(annotation)}
    check_request(prep, request)
    for sub in ("bam", "vcf", "fields"):
        (prep / sub).mkdir(parents=True, exist_ok=True)
    (prep / VCF_MANIFEST).unlink(missing_ok=True)
    ref = reference_dir()
    fetch_reference(ref)
    prepare_targets(prep, annotation, contigs, limit)
    # The marker comes after the targets, so a request that they refuse locks nothing.
    write_atomic(prep / REQUEST, json.dumps(request, indent=1) + "\n")
    write_atomic(prep / "ceu_trio.ws", "1 2 3\n")
    lengths = contig_lengths(ref / "hs37d5.fa.gz.fai")
    for sample in HG19_SAMPLES:
        done = prep / "vcf" / f"{sample}.done"
        if not done.is_file():
            raw = call_windows(
                sample, prep, lengths, contigs, jobs=args.jobs, limit=limit
            )
            finish_sample(sample, prep, raw)
            done.touch()
        # The work files go after the mark, so a run that stopped before it reuses the
        # window calls, and a run that stopped after it still cleans up.
        (prep / "vcf" / f"{sample}.raw.vcf").unlink(missing_ok=True)
        shutil.rmtree(prep / "bam" / f"{sample}.windows", ignore_errors=True)
        (prep / "bam" / f"{sample}.source.bai").unlink(missing_ok=True)
    cut = finished_cut(prep, contigs)
    manifest = {
        "test_regions": limit,
        "contigs": list(contigs),
        "annotation": str(cut),
        "annotation_sha256": sha256_file(cut),
        "release_annotation": annotation.name,
        "release_annotation_sha256": request["annotation_sha256"],
        "vcf_sha256": {
            s: vcf_records_sha256(prep / "vcf" / f"{s}.vcf.gz") for s in HG19_SAMPLES
        },
    }
    write_atomic(prep / VCF_MANIFEST, json.dumps(manifest, indent=1) + "\n")
    print(f"prepared {prep}")


def trio_suite(suite: TrioSuite) -> list[Case]:
    """The CEU trio on hg19, on the contigs of `suite`, from the inputs of `prepare`."""
    prep = prep_dir(suite)
    manifest = prep / VCF_MANIFEST
    if not manifest.is_file():
        sys.exit(
            f"missing {manifest}; run `uv run scripts/benchmark.py prepare --suite {suite.name}`"
        )
    prepared = json.loads(manifest.read_text())
    contigs = tuple(prepared.get("contigs", suite.contigs))
    # A test-mode input gets its own name, so its report cannot pass for the full suite.
    name = "ceu_trio_test_regions" if prepared.get("test_regions") else suite.case_name
    return [
        Case(
            name,
            ORACLE / "pedigrees" / "ceu_trio.ped",
            prep / "ceu_trio.ws",
            "",
            prep / "vcf",
            finished_cut(prep, contigs),
            prep=prep,
            regions=contigs,
        )
    ]


def link_or_copy(src: str, dst: str) -> None:
    """A hard link of a file, or a copy on a file system that has no hard links."""
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def combine_measures(steps: list[Measure]) -> Measure:
    """One measure for steps that run one after the other: times add, memory is the largest."""
    return Measure(
        sum(m.wall_s for m in steps),
        sum(m.cpu_s for m in steps),
        max(m.max_rss_bytes for m in steps),
        all(m.ok for m in steps),
        next((m.exit_code for m in steps if m.exit_code), 0),
    )


def r997_vcf_reader_script(case: Case, variant: str) -> str:
    """Shell command of `vcf2linkdatagen.pl -vc ug` on plain-text VCFs."""
    return (
        f"perl /opt/ldg/{variant}/vcf2linkdatagen.pl "
        "-idlist ids.txt -annotfile annot/reader/annotHapMap2U.txt -vc ug -pop CEU "
        "> calls.reader.brlmm 2> vcf2linkdatagen.log"
    )


def r997_vcf_linkage_script(case: Case, variant: str) -> str:
    """Shell command of `linkdatagen.pl -data m` on the recoded calls."""
    return (
        f"perl /opt/ldg/{variant}/linkdatagen.pl "
        f"-data m -pedfile {case.ped.name} -whichSamplesFile {case.wsl.name} "
        "-callFile calls.brlmm -chip 1 -annotDir annot -pop CEU -prog me,pl "
        "-binsize 0.3 -MendelErrors removeSNPs -outputDir out > linkdatagen.log 2>&1"
    )


def prepare_vcf_case(case: Case, work: Path) -> Path:
    """Copy what r997 reads into the setup folder: plain-text VCFs and its annotation.

    r997 opens a `.gz` file with PerlIO::gzip, which stops at the end of the first bgzip
    block, so it needs the VCFs as plain text (not timed). Returns the port's annotation.
    """
    assert case.prep is not None
    setup = work / "setup" / case.name
    if setup.exists():
        shutil.rmtree(setup)
    (setup / "vcf").mkdir(parents=True)
    (setup / "annot").mkdir()
    shutil.copy(case.ped, setup / case.ped.name)
    shutil.copy(case.wsl, setup / case.wsl.name)
    shutil.copy(case.prep / "annot" / "annotHapMap2U.txt", setup / "annot")
    shutil.copytree(case.prep / "annot" / "reader", setup / "annot" / "reader")
    for sample in HG19_SAMPLES:
        with (
            gzip.open(case.calls / f"{sample}.vcf.gz", "rb") as src,
            (setup / "vcf" / f"{sample}.vcf").open("wb") as dst,
        ):
            shutil.copyfileobj(src, dst)
    (setup / "ids.txt").write_text(
        "".join(f"/work/vcf/{s}.vcf\n" for s in HG19_SAMPLES)
    )
    return case.source_annot


def read_time(path: Path) -> Measure:
    """The measure of a GNU time file, or a failed one when it is missing or broken."""
    try:
        return parse_gnu_time(path.read_text())
    except (OSError, ValueError):
        return Measure(0.0, 0.0, 0, ok=False)


def recode_calls(case: Case, run: Path) -> Measure:
    """Turn the reader's allele order into that of the run annotation (on the host, untimed)."""
    assert case.prep is not None
    done = subprocess.run(
        ["uv", "run", str(ROOT / "scripts" / "oracle_vcf.py"), "recode",
         "--brlmm", str(run / "calls.reader.brlmm"),
         "--flipped", str(case.prep / "annot" / "flipped.txt"),
         "--out", str(run / "calls.brlmm")],
        check=False, capture_output=True,
    )  # fmt: skip
    return Measure(0.0, 0.0, 0, done.returncode == 0, done.returncode)


def run_r997_vcf(
    case: Case,
    engine: str,
    memory: str | None,
    variant: str,
    work: Path,
    label: str,
    limit: float | None = None,
) -> tuple[Measure, Path]:
    """One r997 run on the VCFs: `vcf2linkdatagen.pl`, a recode, then `linkdatagen.pl`.

    The two Perl steps are timed and added. The recode (`oracle_vcf.py recode`) runs on the
    host between them and is not timed: it only turns the reader's allele order into the
    order of the run annotation, which the version-2 annotation needs. `limit` holds for
    the two Perl steps together; a step that is stopped ends the run.
    """
    run = work / "runs" / case.name / label
    if run.exists():
        shutil.rmtree(run)
    # Hard links and not copies: the plain-text VCFs of the genome suite take several
    # GB, and r997 only reads the files of the setup folder.
    shutil.copytree(work / "setup" / case.name, run, copy_function=link_or_copy)
    reader = run_in_container(
        engine, memory, run, r997_vcf_reader_script(case, variant), "reader", limit
    )
    if reader.stopped:
        return reader, run
    recode = recode_calls(case, run)
    left = None if limit is None else max(limit - reader.wall_s, 1.0)
    linkage = run_in_container(
        engine, memory, run, r997_vcf_linkage_script(case, variant), "linkage", left
    )
    measure = combine_measures([reader, linkage])
    if linkage.stopped:
        return measure, run
    return Measure(
        measure.wall_s,
        measure.cpu_s,
        measure.max_rss_bytes,
        measure.ok and recode.ok,
        measure.exit_code or recode.exit_code,
    ), run


def port_vcf_argv(case: Case, out: Path) -> list[str]:
    """The `linkdatagen run --vcf` command: one `--vcf` option for each file."""
    return [
        sys.executable, "-c", MAIN, "run",
        "--ped", str(case.ped),
        *[a for s in HG19_SAMPLES for a in ("--vcf", str(case.calls / f"{s}.vcf.gz"))],
        "--annot", str(case.source_annot),
        "--pop", "CEU",
        "--regions", ",".join(case.regions),
        "--sex-check", "off",
        "--out", str(out),
    ]  # fmt: skip


def count_output_lines(report: str) -> dict[str, int]:
    """Count the lines of the `oracle_vcf.py compare` report by their first words."""
    kinds = {
        "same after normalising": 0,
        "same": 0,
        "known divergence": 0,
        "DIFF": 0,
        "r997 only": 0,
    }
    for line in report.splitlines():
        for kind in kinds:
            if line.startswith(kind + ":"):
                kinds[kind] += 1
                break
    return kinds


def differing_genotypes(readers: Path) -> int:
    """The markers at which the two readers give different genotypes, from `readers.md`."""
    total = 0
    for line in readers.read_text().splitlines():
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if len(cells) == 5 and cells[1] == "both, different genotype":
            total += int(cells[4])
    return total


def compare_vcf_case(case: Case, tiebreak: Path, port_out: Path, work: Path) -> dict:
    """Compare the two readers and the two sets of outputs, as `hg19_trio_compare.sbatch` does.

    The reader comparison (`hg19_reader_compare.py`) must pass and must find no marker
    with different genotypes. The outputs follow from
    the calls, which differ at a few hundred markers (entries 20 and 40), so the count of
    each kind of line is information and does not decide the result.
    """
    assert case.prep is not None
    prep = case.prep
    folder = work / "reports" / case.name
    folder.mkdir(parents=True, exist_ok=True)
    scripts = ROOT / "scripts"
    (folder / "readers.md").unlink(missing_ok=True)
    reader = subprocess.run(
        ["uv", "run", str(scripts / "hg19_reader_compare.py"),
         "--brlmm", str(tiebreak / "calls.brlmm"),
         "--r997-annot", str(prep / "annot" / "annotHapMap2U.txt"),
         "--reader-annot", str(prep / "annot" / "reader" / "annotHapMap2U.txt"),
         "--fields", *[f"{s}={prep / 'fields' / f'{s}.tsv.gz'}" for s in HG19_SAMPLES],
         "--ped", str(case.ped),
         "--vcf", *[str(case.calls / f"{s}.vcf.gz") for s in HG19_SAMPLES],
         "--annot", str(case.source_annot), "--pop", "CEU",
         "--regions", ",".join(case.regions),
         "--out", str(folder / "readers.md"), "--details", str(folder / "details.tsv")],
        check=False,
    )  # fmt: skip
    outputs = subprocess.run(
        ["uv", "run", str(scripts / "oracle_vcf.py"), "compare",
         "--perl", str(tiebreak), "--port", str(port_out),
         "--names", str(prep / "annot" / "names.tsv")],
        check=False, stdout=subprocess.PIPE, text=True,
    )  # fmt: skip
    (folder / "outputs.txt").write_text(outputs.stdout)
    counts = count_output_lines(outputs.stdout)
    # `oracle_vcf.py compare` exits 1 when a file differs, so only another exit code,
    # or no line at all, means that it did not compare.
    outputs_ok = outputs.returncode in (0, 1) and any(counts.values())
    compared = reader.returncode == 0 and (folder / "readers.md").is_file()
    differing = differing_genotypes(folder / "readers.md") if compared else 0
    ok = compared and differing == 0 and outputs_ok
    return {
        "kind": "vcf",
        "status": "exempt" if ok else "unexpected",
        "unexpected": [] if ok else ["reader comparison or output comparison failed"],
        "readers_ok": compared and differing == 0,
        "genotypes_differ": differing,
        "outputs_ok": outputs_ok,
        "output_lines": counts,
        "report_folder": folder.relative_to(work).as_posix(),
    }


SUITES: dict[str, Callable[[], list[Case]]] = {
    "small": small_suite,
    **{name: partial(trio_suite, suite) for name, suite in TRIO_SUITES.items()},
}
"""Suites by name."""

PREPARE: dict[str, Callable[[argparse.Namespace], None]] = {
    name: partial(prepare_trio, suite) for name, suite in TRIO_SUITES.items()
}
"""Suites whose inputs need a slow preparation step, run once and cached."""


def prepare_case(case: Case, engine: str, work: Path) -> Path:
    """Make the annotation both programs read, outside the timed steps.

    r997 reads the annotation without the markers that `linkdatagen` drops, made by
    `tests/oracle/exact_annot.pl` from the family's FinalReports, so that both programs
    bin the same markers. `linkdatagen` reads the same file, as the oracle tests do.
    Returns that annotation.
    """
    if case.prep is not None:
        return prepare_vcf_case(case, work)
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
    limit: float | None = None,
) -> tuple[Measure, Path]:
    """One r997 run in a fresh folder, measured by `run_in_container`."""
    if case.prep is not None:
        return run_r997_vcf(case, engine, memory, variant, work, label, limit)
    run = work / "runs" / case.name / label
    if run.exists():
        shutil.rmtree(run)
    run.mkdir(parents=True)
    setup = work / "setup" / case.name
    shutil.copy(setup / case.ped.name, run)
    shutil.copy(setup / case.wsl.name, run)
    shutil.copytree(setup / "annot", run / "annot")
    measure = run_in_container(
        engine, memory, run, r997_script(case, variant), "r997", limit
    )
    return measure, run


def run_port(
    case: Case, annot: Path, work: Path, label: str, last_bin: bool = False
) -> tuple[Measure, Path]:
    """One `linkdatagen run --finalreport` run, measured as a child process.

    With `last_bin` the run uses r997's rule for the last marker of a chromosome
    (entry 4), set in the child process as the oracle tests set it. There is no option.
    """
    if case.prep is not None:
        run = work / "runs" / case.name / label
        if run.exists():
            shutil.rmtree(run)
        run.mkdir(parents=True)
        out = run / "out"
        return measure_command(
            port_vcf_argv(case, out), run, run / "linkdatagen.log"
        ), out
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


def ending_text(run: Measure) -> str:
    """How one r997 run ended, for the progress line and for the reason of no comparison."""
    if run.stopped:
        return "stopped at the limit"
    if not run.ok:
        return f"failed (exit code {run.exit_code})"
    return f"{run.wall_s:.1f}s"


def no_comparison(reason: str) -> dict:
    """The comparison of a case whose r997 run did not finish or failed: there is none."""
    return {"kind": "none", "status": "none", "reason": reason, "unexpected": []}


def run_case(
    case: Case,
    engine: str,
    memory: str | None,
    repeat: int,
    work: Path,
    limit: float | None = None,
) -> dict:
    """Run one case: r997 and `linkdatagen` alternately, then `r997-tiebreak` once.

    An r997 run stopped at `limit` stays in the results with its time and memory at the
    stop. r997 then runs no more repeats, and there is no comparison. The same holds
    for an r997 run that failed, and the case is then a failure. A VCF case whose
    untimed r997-tiebreak run failed is a failure with no comparison too.
    """
    annot = prepare_case(case, engine, work)
    r997_runs: list[Measure] = []
    port_runs: list[Measure] = []
    r997_dir = work
    for i in range(repeat):
        if all(r.ok for r in r997_runs):
            measure, r997_dir = run_r997(
                case, engine, memory, "r997", work, f"r997_{i}", limit
            )
            r997_runs.append(measure)
        port_measure, port_out = run_port(case, annot, work, f"port_{i}")
        port_runs.append(port_measure)
        r997_text = ending_text(r997_runs[-1])
        print(
            f"{case.name} repeat {i + 1}/{repeat}: r997 {r997_text}, linkdatagen {port_runs[-1].wall_s:.1f}s",
            flush=True,
        )
    ours = port_outputs(port_out)
    tiebreak_ok = True
    if any(r.stopped for r in r997_runs):
        comparison = no_comparison(f"r997 did not finish within {limit:.0f} s")
    elif not r997_runs[-1].ok:
        comparison = no_comparison(f"r997 {ending_text(r997_runs[-1])}")
    else:
        tiebreak, tiebreak_dir = run_r997(
            case, engine, memory, "r997-tiebreak", work, "r997-tiebreak", limit
        )
        if tiebreak.stopped:
            comparison = no_comparison(
                f"r997-tiebreak did not finish within {limit:.0f} s"
            )
        elif case.prep is not None and not tiebreak.ok:
            tiebreak_ok = False
            comparison = no_comparison(
                f"the untimed r997-tiebreak run {ending_text(tiebreak)}; see {tiebreak_dir}"
            )
        elif case.prep is not None:
            comparison = compare_vcf_case(case, tiebreak_dir, port_out, work)
        else:
            _, last_bin_out = run_port(
                case, annot, work, "port_last_bin", last_bin=True
            )
            theirs = r997_outputs(tiebreak_dir)
            comparison = compare_outputs(theirs, port_outputs(last_bin_out))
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
        "r997_limit_s": limit,
        "comparison": comparison,
        "output_digest": output_digest(ours),
        "ok": all(r.ok or r.stopped for r in r997_runs)
        and all(r.ok for r in port_runs)
        and tiebreak_ok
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
        if case.prep is not None:
            paths |= {case.source_annot, case.prep / "annot" / "annotHapMap2U.txt"}
        else:
            paths |= {case.calls / f"{case.typed}.FinalReport.txt"}
    sums = {
        (p.relative_to(work).as_posix() if work in p.parents else p.name): sha256_file(
            p
        )
        for p in sorted(paths)
        if p.is_file()
    }
    for case in cases:
        if case.prep is not None:
            prepared = json.loads((case.prep / VCF_MANIFEST).read_text())
            sums[f"{prepared['release_annotation']} (release file, before the cut)"] = (
                prepared["release_annotation_sha256"]
            )
            for sample, digest in prepared["vcf_sha256"].items():
                sums[f"{sample}.vcf.gz (records, without the header)"] = digest
    return sums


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
    if comparison.get("kind") == "none":
        return f"none: {comparison['reason']}"
    if comparison.get("kind") == "vcf":
        lines = comparison["output_lines"]
        if comparison["readers_ok"]:
            readers = "readers agree"
        elif comparison.get("genotypes_differ"):
            readers = f"READERS DIFFER at {comparison['genotypes_differ']} genotypes (see readers.md)"
        else:
            readers = "READER COMPARISON FAILED (readers.md and the messages of the run give the reason)"
        if not comparison.get("outputs_ok", True):
            return f"{readers}; OUTPUT COMPARISON FAILED (no result; see outputs.txt and the messages of the run)"
        return (
            f"{readers}; outputs: {lines['same']} same, {lines['same after normalising']} "
            f"same after normalising, {lines['known divergence']} known divergence, "
            f"{lines['DIFF']} DIFF"
        )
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


def vcf_lines(case: dict) -> list[str]:
    """The lines of the output comparison of a case that reads VCFs."""
    comparison = case["comparison"]
    return [
        f"- {case['name']}: details in `{comparison['report_folder']}`: `readers.md` (the two VCF readers on the same calls), `details.tsv` and `outputs.txt` (r997-tiebreak against `linkdatagen`, file by file)."
    ]


def comparison_section(cases: list[dict]) -> list[str]:
    """The `Output comparison` section, for the cases of the small suite and of the vcf suite."""
    lines = ["## Output comparison", ""]
    small = [c for c in cases if c["comparison"].get("kind") is None]
    vcf = [c for c in cases if c["comparison"].get("kind") == "vcf"]
    stopped = [c for c in cases if c["comparison"].get("kind") == "none"]
    if small:
        lines += [
            "r997-tiebreak against `linkdatagen` with r997's rule for the last marker of a chromosome (entry 4), in an untimed run. Files not listed are identical byte for byte.",
            "",
            *[line for c in small for line in exempt_lines(c)],
            "",
        ]
    if vcf:
        lines += [
            "r997-tiebreak, from `vcf2linkdatagen.pl` and `linkdatagen.pl`, against `linkdatagen run --vcf`, in an untimed run. The two programs read the VCFs differently (entries 20 and 40), so they call a few hundred markers differently and their outputs differ for that reason. The result is a failure only if the reader comparison fails.",
            "",
            *[line for c in vcf for line in vcf_lines(c)],
            "",
        ]
    if stopped:
        lines += [
            *[
                f"- {c['name']}: no comparison, because {c['comparison']['reason']}."
                for c in stopped
            ],
            "",
        ]
    return lines


def r997_stopped(case: dict) -> bool:
    """Whether an r997 run of a case of `results.json` was stopped at the time limit."""
    return any(was_stopped(r) for r in case["r997"].get("runs", []))


def not_compared(case: dict) -> bool:
    """Whether a case that passed has no output comparison though its timed r997 runs finished.

    This happens when only the untimed r997-tiebreak run was stopped at the limit. A
    case with a failed r997 run has no comparison either, but it is a failure.
    """
    return (
        case["comparison"].get("kind") == "none"
        and case["ok"]
        and not r997_stopped(case)
    )


def all_good(cases: list[dict]) -> bool:
    """Whether every case passed and every case with finished r997 runs was compared."""
    return all(c["ok"] and not not_compared(c) for c in cases)


def result_text(cases: list[dict]) -> str:
    """The result line of the report: failed, not compared or stopped cases, or all good."""
    failed = [c["name"] for c in cases if not c["ok"]]
    uncompared = [c["name"] for c in cases if not_compared(c)]
    stopped = [c["name"] for c in cases if r997_stopped(c)]
    if failed:
        return "FAILED for " + ", ".join(failed)
    if uncompared:
        return (
            f"NOT COMPARED for {', '.join(uncompared)}, because the untimed "
            "r997-tiebreak run did not finish"
        )
    if stopped:
        return (
            f"r997 did not finish for {', '.join(stopped)}; every other run finished "
            "and every output compared matches the known state"
        )
    return "every run finished and every output matches the known state"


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
        for key in ("r997", "linkdatagen"):
            r = case[key]
            label = key
            if key == "r997" and r997_stopped(case):
                label = f"r997, did not finish: stopped at the limit of {case['r997_limit_s']:.0f} s; no later repeat"
            elif key == "r997" and not_compared(case):
                label = f"r997, not compared: the untimed r997-tiebreak run was stopped at the limit of {case['r997_limit_s']:.0f} s"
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
        # The numbers of a stopped run are those at the stop, so a ratio is a lower bound.
        at_least = "at least " if r997_stopped(case) else ""
        lines.append(
            f"| {case['name']} | {at_least}{ratio(a['wall_s'], b['wall_s'])} | {at_least}{ratio(a['cpu_s'], b['cpu_s'])} | {at_least}{ratio(a['max_rss_bytes'], b['max_rss_bytes'])} | {comparison_text(case['comparison'])} |"
        )
    lines += ["", f"Result: {result_text(results['cases'])}.", ""]
    if box.get("r997_measured") == "outside":
        measured = "The r997 times above are measured from outside the container, so they include its start."
    else:
        measured = "The r997 times above are measured inside the container and do not include it."
    lines += [
        "## Container",
        "",
        f"- Engine: {box['engine_version']}",
        f"- Image: {box['image']}, {box.get('image_arch', 'unknown')}, id {box['image_id']}, digest {box['image_digest']}",
        f"- Memory limit: {box['memory_limit']}",
        f"- Time to start an empty container: {fmt_range(summarize(start), 1.0, 2)} s. {measured}",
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
        *comparison_section(results["cases"]),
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
    container = container_record(engine, args.memory, out)
    cases = SUITES[args.suite]()
    results = {
        "suite": args.suite,
        "repeat": args.repeat,
        "host": host_record(out),
        "container": container,
        "container_start_s": time_container_start(engine, max(args.repeat, 3), out),
        "cases": [
            run_case(c, engine, args.memory, args.repeat, out, args.r997_limit)
            for c in cases
        ],
    }
    results["inputs"] = input_checksums(cases, out)
    (out / "results.json").write_text(json.dumps(results, indent=1) + "\n")
    report = render_report(results)
    (out / "report.md").write_text(report)
    print(report)
    return 0 if all_good(results["cases"]) else 1


def report_command(args: argparse.Namespace) -> int:
    """Write `report.md` again from the `results.json` of a run."""
    folder = Path(args.folder)
    results = json.loads((folder / "results.json").read_text())
    report = render_report(results)
    (folder / "report.md").write_text(report)
    print(report)
    return 0 if all_good(results["cases"]) else 1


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
    p_run.add_argument(
        "--r997-limit",
        type=positive_int,
        metavar="SECONDS",
        help="Stop an r997 run after this many seconds and keep its row (default: no limit).",
    )
    p_prep = sub.add_parser(
        "prepare",
        help="Make and cache the inputs of a suite (slow, once).",
    )
    p_prep.add_argument("--suite", choices=sorted(PREPARE), required=True)
    p_prep.add_argument(
        "--annot-release",
        help="Release tag to fetch the annotation from (default: that of the installed version).",
    )
    p_prep.add_argument(
        "--jobs",
        type=positive_int,
        default=4,
        help="BAM windows read and called at a time (default 4).",
    )
    p_prep.add_argument(
        "--test-region",
        action="append",
        type=parse_test_region,
        metavar="CONTIG:START-END",
        help="Read and call only this region (repeatable, a contig of the suite), to test "
        "the preparation on a few megabytes. Use a cache folder of its own.",
    )
    p_rep = sub.add_parser("report", help="Write report.md from a results folder.")
    p_rep.add_argument("folder")
    args = parser.parse_args()
    if args.command == "prepare":
        PREPARE[args.suite](args)
        sys.exit(0)
    sys.exit(run_command(args) if args.command == "run" else report_command(args))


if __name__ == "__main__":
    main()
