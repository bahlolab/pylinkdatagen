# /// script
# requires-python = ">=3.12"
# dependencies = ["pylinkdatagen", "numpy>=2"]
#
# [tool.uv.sources]
# pylinkdatagen = { path = "..", editable = true }
# ///
"""Time `linkdatagen run`'s VCF reading, phase by phase, and record the environment.

  uv run scripts/time_read_vcf.py time --ped P --vcf V [--vcf V2 ...] --annot A \\
      --pop EUR [--regions 22] [--sample-names F] [--absent-as-ref] --label L \\
      --out results.jsonl
  uv run scripts/time_read_vcf.py report results.jsonl [--same LABEL_A,LABEL_B ...]

Runs the steps of `linkdatagen run` up to and including `read_vcf`, in four phases:
`open` (reading the VCF headers), `annotation` (reading the pedigree and the
annotation),
`markers` (matching the pedigree and choosing the annotation sites to read) and
`read_vcf`. For each phase it records wall and CPU seconds and the peak resident memory
so far, then appends one JSON line to `--out` with the VCF reader's counts, the input
file sizes, a SHA-256 digest of the returned call matrix and the host, versions and
git commit. Two reads of the same sites, such as a VCF read directly and the same VCF
after a `bcftools view` prefilter, must give the same digest.

`report` prints the timings as a markdown table and, for each `--same` pair, whether
their digests agree; it exits 1 if any pair differs.

`scripts/annotation/time_gvcf.sbatch` runs it on a Slurm cluster.
"""

import argparse
import dataclasses
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import time
from collections.abc import Callable
from contextlib import ExitStack
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path

import numpy as np

from pylinkdatagen.cli import parse_callable
from pylinkdatagen.io.annotation import parse_regions
from pylinkdatagen.io.genotypes.vcf import peek_vcfs, read_vcf
from pylinkdatagen.io.pedigree import read_sample_names
from pylinkdatagen.model import MISSING, Markers
from pylinkdatagen.run.pipeline import (
    PedigreeInput,
    RunConfig,
    check_population,
    drop_pseudoautosomal,
    filter_chromosomes,
    match_pedigree,
    read_inputs,
)

REPO = Path(__file__).resolve().parent.parent


def peak_rss_bytes() -> int:
    """Peak resident memory of this process so far (Linux reports KiB, macOS bytes)."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak if sys.platform == "darwin" else peak * 1024


def timed[T](phases: dict[str, dict], name: str, step: Callable[[], T]) -> T:
    """Run `step`, recording its wall and CPU seconds and the peak memory after it."""
    wall, cpu = time.perf_counter(), time.process_time()
    result = step()
    phases[name] = {
        "wall_s": round(time.perf_counter() - wall, 3),
        "cpu_s": round(time.process_time() - cpu, 3),
        "peak_rss_bytes": peak_rss_bytes(),
    }
    return result


def calls_digest(calls: np.ndarray) -> str:
    """SHA-256 of a call matrix's shape, type and values."""
    digest = hashlib.sha256(f"{calls.shape}{calls.dtype}".encode())
    digest.update(np.ascontiguousarray(calls).tobytes())
    return digest.hexdigest()


def cpu_model() -> str:
    """The CPU model name from /proc/cpuinfo, or what `platform` knows."""
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.is_file():
        for line in cpuinfo.read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    return platform.processor() or platform.machine()


def available_cpus() -> int:
    """CPUs this process may run on (the Slurm allocation on Linux)."""
    if hasattr(os, "sched_getaffinity"):
        return len(os.sched_getaffinity(0))
    return os.cpu_count() or 0


def git_commit() -> str:
    """The checkout's short commit, with `-dirty` if it has uncommitted changes."""
    result = subprocess.run(
        ["git", "-C", str(REPO), "describe", "--always", "--dirty", "--abbrev=7"],
        capture_output=True,
        text=True,
        check=False,
    )
    return result.stdout.strip() or "unknown"


def environment() -> dict[str, str | int]:
    """Host, CPU and software versions of this run."""
    return {
        "host": platform.node(),
        "cpu": cpu_model(),
        "cpus_available": available_cpus(),
        "python": platform.python_version(),
        "pylinkdatagen": version("pylinkdatagen"),
        "cyvcf2": version("cyvcf2"),
        "commit": git_commit(),
        "date": datetime.now(UTC).isoformat(timespec="seconds"),
    }


def run_config(args: argparse.Namespace) -> RunConfig:
    """The `linkdatagen run` options this timing reads with."""
    return RunConfig(
        ped=args.ped,
        vcfs=tuple(args.vcf),
        annotation=args.annot,
        pop=args.pop,
        absent_as_ref=args.absent_as_ref,
        callable_beds=parse_callable(args.callable),
        sample_names=read_sample_names(args.sample_names),
        regions=parse_regions(args.regions) if args.regions else None,
    )


def time_read(config: RunConfig) -> dict:
    """Phase timings, reader counts and the call digest of one read."""
    phases: dict[str, dict] = {}
    with ExitStack() as stack:
        file_samples, vcfs = timed(
            phases, "open", lambda: peek_vcfs(config.vcfs, stack)
        )
        raw = timed(phases, "annotation", lambda: read_inputs(config, file_samples))

        def choose_sites() -> tuple[PedigreeInput, Markers]:
            inputs = match_pedigree(raw.pedigree, raw.vcf_samples, config.sample_names)
            check_population(raw.header, config.pop)
            usable = filter_chromosomes(raw.markers, config.pop, config.regions)
            markers, _ = drop_pseudoautosomal(usable, raw.header.meta.get("build", ""))
            return inputs, markers

        inputs, markers = timed(phases, "markers", choose_sites)
        genotypes, report = timed(
            phases,
            "read_vcf",
            lambda: read_vcf(
                config.vcfs,
                markers,
                inputs.vcf_names,
                inputs.sample_ids,
                config.filters,
                config.absent_fill(inputs.vcf_names),
                handles=vcfs,
            ),
        )
    called = int((genotypes.calls != MISSING).any(axis=1).sum())
    return {
        "phases": phases,
        "sites": markers.frame.height,
        "sites_called": called,
        "samples": list(inputs.vcf_names),
        "calls_sha256": calls_digest(genotypes.calls),
        "vcf": dataclasses.asdict(report),
    }


def time_command(args: argparse.Namespace) -> None:
    """Time one read and append its record to `--out`."""
    result = time_read(run_config(args))
    record = {
        "label": args.label,
        "vcfs": {str(p): p.stat().st_size for p in args.vcf},
        "annotation": str(args.annot),
        "regions": args.regions,
        **result,
        "environment": environment(),
    }
    with args.out.open("a") as handle:
        handle.write(json.dumps(record) + "\n")
    read = result["phases"]["read_vcf"]
    print(
        f"{args.label}: read_vcf {read['wall_s']:.1f} s wall, {read['cpu_s']:.1f} s CPU, "
        f"peak {read['peak_rss_bytes'] / 1024**3:.2f} GB; {result['vcf']['records']:,} "
        f"records, {result['sites_called']:,} of {result['sites']:,} sites called"
    )


def report_row(record: dict) -> list[str]:
    """One timing as table cells."""
    phases = record["phases"]
    read = phases["read_vcf"]
    records = record["vcf"]["records"]
    rate = records / read["wall_s"] if read["wall_s"] else 0.0
    size = sum(record["vcfs"].values())
    return [
        record["label"],
        f"{size / 1024**2:,.0f}",
        f"{records:,}",
        f"{record['sites_called']:,} / {record['sites']:,}",
        f"{phases['open']['wall_s']:.1f}",
        f"{phases['annotation']['wall_s']:.1f}",
        f"{read['wall_s']:.1f}",
        f"{read['cpu_s']:.1f}",
        f"{rate:,.0f}",
        f"{read['peak_rss_bytes'] / 1024**3:.2f}",
        record["calls_sha256"][:12],
    ]


def same_calls(records: dict[str, dict], pair: str) -> bool:
    """Whether the two labels in `pair` (`A,B`) returned the same calls."""
    a, b = pair.split(",")
    missing = [x for x in (a, b) if x not in records]
    if missing:
        print(f"- {a} vs {b}: no timing for {', '.join(missing)}")
        return False
    same = records[a]["calls_sha256"] == records[b]["calls_sha256"]
    print(f"- {a} vs {b}: {'same calls' if same else 'DIFFERENT calls'}")
    return same


def report_command(args: argparse.Namespace) -> None:
    """Markdown table of the timings, then the `--same` checks."""
    lines = [line for line in args.results.read_text().splitlines() if line.strip()]
    records = [json.loads(line) for line in lines]
    env = records[0]["environment"] if records else {}
    print(
        f"Host {env.get('host')}, {env.get('cpu')}, {env.get('cpus_available')} CPUs; "
        f"pylinkdatagen {env.get('pylinkdatagen')} ({env.get('commit')}), "
        f"cyvcf2 {env.get('cyvcf2')}.\n"
    )
    header = [
        "label",
        "MB",
        "records",
        "sites called",
        "open s",
        "annotation s",
        "read_vcf s",
        "read_vcf CPU s",
        "records/s",
        "peak GB",
        "calls",
    ]
    print("| " + " | ".join(header) + " |")
    print("| --- |" + " ---: |" * (len(header) - 2) + " --- |")
    for record in records:
        print("| " + " | ".join(report_row(record)) + " |")
    print()
    by_label = {r["label"]: r for r in records}
    checks = [same_calls(by_label, pair) for pair in args.same]
    if not all(checks):
        sys.exit(1)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = parser.add_subparsers(dest="command", required=True)
    t = sub.add_parser("time", help="Time one read and append it to --out.")
    t.add_argument("--ped", type=Path, required=True)
    t.add_argument("--vcf", type=Path, action="append", required=True)
    t.add_argument("--annot", type=Path, required=True)
    t.add_argument("--pop", required=True)
    t.add_argument("--regions", help="e.g. 22,X; default all")
    t.add_argument("--sample-names", type=Path)
    t.add_argument("--absent-as-ref", action="store_true")
    t.add_argument("--callable", action="append", default=[])
    t.add_argument("--label", required=True, help="name of this timing")
    t.add_argument("--out", type=Path, required=True, help="JSON lines to append")
    t.set_defaults(func=time_command)
    r = sub.add_parser("report", help="Tabulate timings and compare call digests.")
    r.add_argument("results", type=Path)
    r.add_argument(
        "--same",
        action="append",
        default=[],
        metavar="LABEL_A,LABEL_B",
        help="two timings that must return the same calls",
    )
    r.set_defaults(func=report_command)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
