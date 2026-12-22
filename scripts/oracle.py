# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Run the Perl LINKDATAGEN oracle and manage its golden outputs.

  uv run scripts/oracle.py build [--platform P] [--tag T]
  uv run scripts/oracle.py run [--variant V ...] [--seed S] [--jobs N] [SCENARIO ...]
  uv run scripts/oracle.py compare RUN_A RUN_B
  uv run scripts/oracle.py golden [SCENARIO ...]
  uv run scripts/oracle.py lod [--tag T] [FAMILY ...]

Runs land in $PYLINKDATAGEN_CACHE/oracle/<variant>/seed<S>/<scenario>/ (default cache
~/.cache/pylinkdatagen), each with a manifest.json of output checksums. `golden` copies
the r997-tiebreak seed-0 manifests into tests/oracle/golden.json, which is committed.
`lod` runs MERLIN, built into the image, on the r997 and port outputs of families A and T
and checks that the LOD tables agree; it needs the `_exact` scenarios of `run`.
See tests/oracle/README.md.
"""

import argparse
import hashlib
import json
import os
import shlex
import shutil
import subprocess
import sys
import tomllib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ORACLE = ROOT / "tests" / "oracle"
IMAGE = "pylinkdatagen-oracle"
VARIANTS = ["r997", "r997-tiebreak", "main", "devel"]
GOLDEN_RUN = ("r997-tiebreak", 0)
# Files written by the runner itself, not by the Perl.
RUNNER_FILES = ("step", "time", "ids.txt")
# r997 bins the last marker of a chromosome alone (entry 4). The port does not, so the
# LOD tier patches the rule in, as `exact_runs` in tests/test_finalreport_oracle.py does.
LAST_BIN_MAIN = (
    "from functools import partial\n"
    "from pylinkdatagen.run import pipeline\n"
    "from pylinkdatagen.selection import select_markers\n"
    "pipeline.select_markers = partial(select_markers, last_marker_alone=True)\n"
    "from pylinkdatagen import main; main()"
)
LOD_INPUTS = {".dat", ".map", ".ped", ".freq"}
SMITH = "smith/smith_kr_et_al_2011_test_data"
# Family: (scenario, pedigree, typed sample file prefix, MERLIN model). The scenarios are
# the `_exact` ones, where r997 and the port bin the same markers.
LOD_FAMILIES = {
    "A": ("illumina_famA_610_exact", "famA.ped", "A-7", "recessive"),
    "T": ("illumina_famT_610_exact", "famT.ped", "T-1", "recessive"),
}


def cache_dir() -> Path:
    """The root cache directory for downloads, data and oracle outputs."""
    default = Path.home() / ".cache" / "pylinkdatagen"
    return Path(os.environ.get("PYLINKDATAGEN_CACHE", default))


def run_dir(variant: str, seed: int) -> Path:
    return cache_dir() / "oracle" / variant / f"seed{seed}"


def load_scenarios() -> dict[str, dict]:
    scenarios = tomllib.loads((ORACLE / "scenarios.toml").read_text())["scenario"]
    return {s["name"]: s for s in scenarios}


def build(platform: str | None = None, tag: str = IMAGE) -> None:
    option = ["--platform", platform] if platform else []
    subprocess.run(
        [
            "podman",
            "build",
            *option,
            "-t",
            tag,
            "--build-context",
            f"scripts={ROOT / 'scripts'}",
            "-f",
            str(ORACLE / "Containerfile"),
            str(ORACLE),
        ],
        check=True,
    )


def container_script(scenario: dict, variant: str) -> str:
    """The shell script run inside the container for one scenario."""
    tools = {
        "ldg": f"perl /opt/ldg/{variant}/linkdatagen.pl",
        "v2l": f"perl /opt/ldg/{variant}/vcf2linkdatagen.pl",
    }
    lines = ["set -u", f"cp {' '.join(map(shlex.quote, scenario.get('copy', [])))} ."]
    for i, step in enumerate(scenario["steps"], start=1):
        command = step.format(**tools)
        lines.append(
            f"/usr/bin/time -f '%e %M' -o time{i}.txt sh -c {shlex.quote(command)} "
            f"> step{i}.log 2>&1 || {{ echo $? > step{i}.failed; exit 1; }}"
        )
    return "\n".join(lines)


def run_scenario(scenario: dict, variant: str, seed: int) -> dict:
    """Run one scenario in a fresh directory and write its manifest."""
    out = run_dir(variant, seed) / scenario["name"]
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    copied = {Path(p).name for p in scenario.get("copy", [])}
    result = subprocess.run(
        [
            "podman",
            "run",
            "--rm",
            "-e",
            f"PERL_HASH_SEED={seed}",
            "-v",
            f"{cache_dir() / 'data'}:/data:ro",
            "-v",
            f"{ORACLE}:/oracle:ro",
            "-v",
            f"{out}:/work",
            IMAGE,
            "sh",
            "-c",
            container_script(scenario, variant),
        ],
        capture_output=True,
        text=True,
        check=False,  # a failing scenario is recorded in its manifest, not raised
    )
    steps = [timing(out / f"time{i}.txt") for i in range(1, len(scenario["steps"]) + 1)]
    manifest = {
        "scenario": scenario["name"],
        "variant": variant,
        "seed": seed,
        "ok": result.returncode == 0,
        "steps": steps,
        "files": file_manifest(out, exclude=copied),
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
    return manifest


def timing(path: Path) -> dict | None:
    """Wall seconds and peak RSS (KiB) recorded by GNU time, if the step ran."""
    if not path.exists():
        return None
    seconds, rss = path.read_text().split()[-2:]
    return {"seconds": float(seconds), "max_rss_kib": int(rss)}


def file_manifest(out: Path, exclude: set[str]) -> dict[str, dict]:
    """SHA-256 of each output file, raw and with lines sorted (for hash-ordered tables)."""
    files = {}
    for path in sorted(p for p in out.rglob("*") if p.is_file()):
        rel = path.relative_to(out).as_posix()
        if rel in exclude or rel == "manifest.json" or rel.startswith(RUNNER_FILES):
            continue
        data = path.read_bytes()
        lines = data.splitlines(keepends=True)
        files[rel] = {
            "sha256": hashlib.sha256(data).hexdigest(),
            "sha256_sorted": hashlib.sha256(b"".join(sorted(lines))).hexdigest(),
            "lines": len(lines),
        }
    return files


def run(variants: list[str], seed: int, jobs: int, names: list[str]) -> None:
    scenarios = load_scenarios()
    unknown = set(names) - set(scenarios)
    if unknown:
        sys.exit(f"unknown scenario(s): {', '.join(sorted(unknown))}")
    work = [(scenarios[n], v) for v in variants for n in (names or scenarios)]
    with ThreadPoolExecutor(jobs) as pool:
        for m in pool.map(lambda a: run_scenario(*a, seed), work):
            seconds = sum(s["seconds"] for s in m["steps"] if s)
            status = "ok" if m["ok"] else "FAILED"
            print(
                f"{m['variant']:14} {m['scenario']:24} {status:6} {len(m['files']):4} files {seconds:7.1f}s"
            )


def load_run(spec: str) -> dict[str, dict]:
    """Manifests for a run given as <variant>/seed<S>."""
    root = cache_dir() / "oracle" / spec
    return {
        p.parent.name: json.loads(p.read_text())
        for p in sorted(root.glob("*/manifest.json"))
    }


def compare(a: str, b: str) -> None:
    """Report output files that differ between two runs, raw and after sorting lines."""
    run_a, run_b = load_run(a), load_run(b)
    for name in sorted(set(run_a) | set(run_b)):
        if name not in run_a or name not in run_b:
            print(f"{name}: only in {a if name in run_a else b}")
            continue
        files_a, files_b = run_a[name]["files"], run_b[name]["files"]
        only = sorted(set(files_a) ^ set(files_b))
        raw = [
            f
            for f in sorted(set(files_a) & set(files_b))
            if files_a[f]["sha256"] != files_b[f]["sha256"]
        ]
        unsorted = [
            f for f in raw if files_a[f]["sha256_sorted"] == files_b[f]["sha256_sorted"]
        ]
        content = [f for f in raw if f not in unsorted]
        print(
            f"{name}: {len(files_a)} files, {len(only)} unmatched, {len(unsorted)} differ only in order, {len(content)} differ in content"
        )
        for f in only:
            print(f"  unmatched  {f}")
        for f in unsorted:
            print(f"  order      {f}")
        for f in content:
            print(f"  content    {f}")


def golden(names: list[str]) -> None:
    """Write the golden run's manifests to tests/oracle/golden.json.

    With `names`, only those scenarios are added (new ones at the end) or replaced, and
    every other entry is kept as it is.
    """
    variant, seed = GOLDEN_RUN
    manifests = load_run(f"{variant}/seed{seed}")
    path = ORACLE / "golden.json"
    kept: dict[str, dict] = {}
    if names:
        missing = [n for n in names if n not in manifests]
        if missing:
            sys.exit(f"no cached run for: {', '.join(missing)}")
        kept = json.loads(path.read_text())["scenarios"]
        manifests = {n: manifests[n] for n in names}
    failed = [n for n, m in manifests.items() if not m["ok"]]
    if not manifests or failed:
        sys.exit(f"golden run incomplete or failed: {failed or 'no manifests'}")
    data = kept | {
        name: {"files": m["files"], "steps": m["steps"]}
        for name, m in manifests.items()
    }
    path.write_text(
        json.dumps({"variant": variant, "seed": seed, "scenarios": data}, indent=1)
        + "\n"
    )
    print(f"wrote {path.relative_to(ROOT)} ({len(data)} scenarios)")


def lod_root() -> Path:
    """Where the LOD tier stages its inputs and writes its tables."""
    return cache_dir() / "oracle" / "lod"


def lod_family_names() -> list[str]:
    return list(LOD_FAMILIES)


def runner_command(root: Path, image: str = IMAGE) -> str:
    """The command put before `merlin` and `minx` to run them in the oracle image, with
    the folder `root` mounted at its own path so that the paths the scripts print work
    inside the container."""
    return shlex.join(
        [
            "podman",
            "run",
            "--rm",
            "-v",
            f"{root}:{root}",
            "-w",
            str(root),
            image,
        ]
    )


def differing_input_chromosomes(a: Path, b: Path) -> list[str]:
    """Chromosomes (1 to 22 and 23 for X) whose four MERLIN input files are not byte-identical in folders `a` and `b`.

    The port runs with r997's rule for the last marker of a chromosome, so the files
    must match on every chromosome. A missing file counts as a difference.
    """
    differing = []
    for chrom in (str(c) for c in range(1, 24)):
        names = [
            f.name
            for f in sorted(a.glob(f"merlin_{chrom}_*"))
            if f.suffix in LOD_INPUTS
        ]
        if not names or any(
            not (b / n).exists() or (b / n).read_bytes() != (a / n).read_bytes()
            for n in names
        ):
            differing.append(chrom)
    return differing


def lod_family(name: str, root: Path | None = None, image: str = IMAGE) -> bool:
    """Run MERLIN on the r997 and port outputs of one family and compare the LODs.

    Both programs read the `_exact` scenario's annotation, and the port uses r997's rule
    for the last marker of a chromosome, so the MERLIN input files must be identical on
    every chromosome, X included (otherwise this stops), and the LOD tables must agree.
    Files go to `root` (default the cache's `oracle/lod` folder). Returns whether the
    tables agree.
    """
    scenario, ped, typed, model = LOD_FAMILIES[name]
    run = run_dir(*GOLDEN_RUN) / scenario
    if not (run / "manifest.json").exists():
        sys.exit(f"{scenario} has not been run; run scripts/oracle.py run first")
    base = root or lod_root()
    root = base / f"fam{name}"
    if root.exists():
        shutil.rmtree(root)
    root.mkdir(parents=True)
    shutil.copytree(run / "out_merlin", root / "r997")
    subprocess.run(
        [
            "uv", "run", "--project", str(ROOT), "python", "-c", LAST_BIN_MAIN, "run",
            "--ped", str(run / ped),
            "--finalreport", str(cache_dir() / "data" / SMITH / typed),
            "--annot", str(run / "annot" / "annot610.txt"),
            "--pop", "CEU",
            "--out", str(root / "port"),
            "--sex-check", "off",
        ],
        check=True,
    )  # fmt: skip
    differing = differing_input_chromosomes(root / "r997", root / "port" / "merlin")
    if differing:
        sys.exit(
            f"family {name}: the MERLIN input files differ on chromosomes "
            f"{', '.join(differing)}"
        )
    tables = {}
    for source, merlin_dir in (
        ("r997", root / "r997"),
        ("port", root / "port" / "merlin"),
    ):
        tables[source] = root / f"lods_{source}.tsv"
        subprocess.run(
            [
                "uv", "run", str(ROOT / "scripts" / "lod_check.py"), "lods",
                "--merlin", str(merlin_dir),
                "--ped", str(run / ped),
                "--model", model,
                "--chromosomes", ",".join(str(c) for c in range(1, 24)),
                "--runner", runner_command(base, image),
                "--out", str(tables[source]),
            ],
            check=True,
        )  # fmt: skip
    same = subprocess.run(
        ["uv", "run", str(ROOT / "scripts" / "lod_check.py"), "same",
         str(tables["r997"]), str(tables["port"])],
        capture_output=True,
        text=True,
        check=False,
    )  # fmt: skip
    if same.stderr:
        print(same.stderr.strip(), file=sys.stderr)
    if same.returncode not in (0, 1):
        sys.exit(
            f"family {name}: lod_check.py same failed with status {same.returncode}"
        )
    print(
        f"family {name} ({model}), 23 of 23 chromosomes (X with MINX) with identical "
        f"MERLIN input files: {same.stdout.strip()}"
    )
    return same.returncode == 0


def lod(names: list[str], image: str = IMAGE) -> None:
    """The LOD tier: parametric MERLIN on the Smith families' r997 and port outputs."""
    unknown = set(names) - set(LOD_FAMILIES)
    if unknown:
        sys.exit(f"unknown family: {', '.join(sorted(unknown))}")
    found = subprocess.run(
        ["podman", "run", "--rm", image, "which", "merlin", "minx"],
        capture_output=True,
        check=False,
    )
    if found.returncode != 0:
        sys.exit(
            f"the image {image} has no MERLIN or MINX; rebuild it with scripts/oracle.py build"
        )
    lod_root().mkdir(parents=True, exist_ok=True)
    results = [lod_family(n, None, image) for n in names or lod_family_names()]
    if not all(results):
        sys.exit("the LOD tables of r997 and the port differ")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = parser.add_subparsers(dest="command", required=True)
    p_build = sub.add_parser("build", help="Build the oracle container image.")
    p_build.add_argument("--platform", help="For example linux/amd64 or linux/arm64.")
    p_build.add_argument("--tag", default=IMAGE, help=f"Image name (default {IMAGE}).")
    p_run = sub.add_parser("run", help="Run scenarios through the oracle.")
    p_run.add_argument(
        "--variant",
        action="append",
        choices=VARIANTS,
        help="Repeatable; default r997 and r997-tiebreak.",
    )
    p_run.add_argument(
        "--seed", type=int, default=0, help="PERL_HASH_SEED (default 0)."
    )
    p_run.add_argument(
        "--jobs", type=int, default=2, help="Concurrent containers (default 2)."
    )
    p_run.add_argument("scenarios", nargs="*")
    p_cmp = sub.add_parser(
        "compare", help="Compare two runs, e.g. r997/seed0 r997/seed1."
    )
    p_cmp.add_argument("a")
    p_cmp.add_argument("b")
    p_lod = sub.add_parser(
        "lod", help="Run MERLIN on the r997 and port outputs of the Smith families."
    )
    p_lod.add_argument("--tag", default=IMAGE, help=f"Image name (default {IMAGE}).")
    p_lod.add_argument("families", nargs="*", help="A and T by default.")
    p_gold = sub.add_parser(
        "golden",
        help="Write tests/oracle/golden.json from the r997-tiebreak seed-0 run.",
    )
    p_gold.add_argument(
        "scenarios", nargs="*", help="Add or replace only these, keeping the rest."
    )
    args = parser.parse_args()
    if args.command == "build":
        build(args.platform, args.tag)
    elif args.command == "run":
        run(
            args.variant or ["r997", "r997-tiebreak"],
            args.seed,
            args.jobs,
            args.scenarios,
        )
    elif args.command == "compare":
        compare(args.a, args.b)
    elif args.command == "lod":
        lod(args.families, args.tag)
    else:
        golden(args.scenarios)


if __name__ == "__main__":
    main()
