# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Check that PLINK 1.9 and plink2 read a run's `plink.ped` and `plink.map` as written.

The oracle tests compare these files with r997's byte for byte, which cannot catch a
fault that r997 shares. This script loads them into PLINK instead:

  uv run scripts/plink_check.py --plink RUN/plink --mendel --work RUN/plink_check

Each PLINK reads the text files (`plink --file ... --make-bed`, `plink2 --pedmap ...
--make-pgen`) and exports them back to `.ped`/`.map`. The check fails if PLINK exits
with an error or a warning, or if the export differs from the input in any family,
individual, parent, sex or affection field, any marker's chromosome, name, cM or bp,
or any call (alleles compared unordered). With `--mendel`, for a run that removed
Mendel-error SNPs, it also fails if PLINK 1.9 `--mendel` finds an error in a trio.

PLINK 1.9 and plink2 must be on PATH (on a cluster with modules,
`module load plink plink2`) or given with `--plink1` and `--plink2`. One Markdown
line per check goes to standard output; the exit status is 1 if any check fails.
"""

import argparse
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

X_CODES = {"23": "X", "X": "X"}
MISSING_STATUS = {"0", "-9"}


@dataclass(frozen=True)
class PedMap:
    """The fields of a `.ped`/`.map` pair that a PLINK round trip must keep."""

    samples: list[tuple[str, ...]]
    markers: list[tuple[str, str, float, int]]
    calls: list[list[tuple[str, str]]]


def read_map(path: Path) -> list[tuple[str, str, float, int]]:
    """Chromosome (X for 23), name, cM and bp of each marker."""
    rows = [line.split() for line in path.read_text().splitlines() if line.strip()]
    return [(X_CODES.get(c, c), name, float(cm), int(bp)) for c, name, cm, bp in rows]


def sample_fields(fields: list[str]) -> tuple[str, ...]:
    """The six pedigree fields, with a missing affection status written as 0."""
    status = "0" if fields[5] in MISSING_STATUS else fields[5]
    return (*fields[:5], status)


def unordered_calls(alleles: list[str]) -> list[tuple[str, str]]:
    """Allele pairs, each sorted, since PLINK may swap a heterozygote's order."""
    pairs = zip(alleles[::2], alleles[1::2], strict=True)
    return [(a, b) if a <= b else (b, a) for a, b in pairs]


def read_pedmap(prefix: Path) -> PedMap:
    """Read `<prefix>.ped` and `<prefix>.map`."""
    lines = prefix.with_suffix(".ped").read_text().splitlines()
    rows = [line.split() for line in lines if line.strip()]
    return PedMap(
        samples=[sample_fields(r) for r in rows],
        markers=read_map(prefix.with_suffix(".map")),
        calls=[unordered_calls(r[6:]) for r in rows],
    )


def differences(written: PedMap, read: PedMap) -> list[str]:
    """How a PLINK export differs from the files it read; empty if it does not."""
    found = []
    if read.samples != written.samples:
        changed = sum(a != b for a, b in zip(written.samples, read.samples))
        found.append(
            f"samples {len(written.samples)} -> {len(read.samples)}, "
            f"{changed} with changed fields"
        )
    if read.markers != written.markers:
        changed = sum(a != b for a, b in zip(written.markers, read.markers))
        found.append(
            f"markers {len(written.markers)} -> {len(read.markers)}, "
            f"{changed} with changed fields"
        )
    shape_ok = len(read.calls) == len(written.calls) and all(
        len(a) == len(b) for a, b in zip(written.calls, read.calls)
    )
    if not shape_ok:
        found.append("call matrix has a different shape")
    elif read.calls != written.calls:
        changed = sum(
            a != b
            for row_a, row_b in zip(written.calls, read.calls)
            for a, b in zip(row_a, row_b)
        )
        found.append(f"{changed} calls changed")
    return found


def run_plink(command: list[str], log: Path) -> list[str]:
    """Run one PLINK command; return its errors and warnings, empty if clean."""
    result = subprocess.run(command, check=False, capture_output=True, text=True)
    text = log.read_text() if log.exists() else result.stdout + result.stderr
    problems = [
        line.strip()
        for line in text.splitlines()
        if line.startswith(("Warning", "Error"))
    ]
    if result.returncode != 0 and not problems:
        problems.append(f"exit status {result.returncode}")
    return problems


def round_trip(name: str, commands: list[list[str]], logs: list[Path]) -> list[str]:
    """Run the import and export commands, stopping at the first that fails."""
    for command, log in zip(commands, logs, strict=True):
        problems = run_plink(command, log)
        if problems:
            return [f"{name} `{command[1]} ...`: " + "; ".join(problems)]
    return []


def plink1_commands(plink: str, source: Path, work: Path) -> list[list[str]]:
    """PLINK 1.9: text to binary, then binary back to text."""
    return [
        [plink, "--file", str(source), "--make-bed", "--keep-allele-order",
         "--out", str(work / "p1")],
        [plink, "--bfile", str(work / "p1"), "--recode", "--keep-allele-order",
         "--out", str(work / "p1_export")],
    ]  # fmt: skip


def plink2_commands(plink2: str, source: Path, work: Path) -> list[list[str]]:
    """plink2: text to pgen, then pgen back to text."""
    return [
        [plink2, "--pedmap", str(source), "--make-pgen", "--out", str(work / "p2")],
        [plink2, "--pfile", str(work / "p2"), "--export", "ped",
         "--out", str(work / "p2_export")],
    ]  # fmt: skip


def log_paths(commands: list[list[str]]) -> list[Path]:
    """The `.log` PLINK writes for each command (the value after `--out`)."""
    return [Path(c[c.index("--out") + 1] + ".log") for c in commands]


def mendel_errors(plink: str, work: Path) -> int | None:
    """Mendel errors PLINK 1.9 finds in the binary fileset; None without trios."""
    out = work / "p1_mendel"
    subprocess.run(
        [plink, "--bfile", str(work / "p1"), "--mendel", "--out", str(out)],
        capture_output=True,
        check=True,
    )
    table = out.with_suffix(".mendel")
    if not table.exists():
        return None
    return len(table.read_text().splitlines()) - 1


def check(args: argparse.Namespace, work: Path) -> list[tuple[bool, str]]:
    """Every check as (passed, Markdown description)."""
    source = args.plink / "plink"
    written = read_pedmap(source)
    size = f"{len(written.samples)} individuals, {len(written.markers):,} markers"
    results = []
    for name, commands in (
        ("PLINK 1.9", plink1_commands(args.plink1, source, work)),
        ("plink2", plink2_commands(args.plink2, source, work)),
    ):
        problems = round_trip(name, commands, log_paths(commands))
        if not problems:
            export = Path(commands[-1][-1])
            problems = [
                f"{name}: {d}" for d in differences(written, read_pedmap(export))
            ]
        text = "; ".join(problems) if problems else f"read as written ({size})"
        results.append((not problems, f"{name} load: {text}"))
    if args.mendel and results[0][0]:
        errors = mendel_errors(args.plink1, work)
        if errors is None:
            results.append((True, "PLINK 1.9 --mendel: no genotyped trios"))
        else:
            results.append((errors == 0, f"PLINK 1.9 --mendel: {errors} errors"))
    return results


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--plink",
        type=Path,
        required=True,
        help="directory holding plink.ped and plink.map",
    )
    parser.add_argument(
        "--mendel",
        action="store_true",
        help="the run removed Mendel-error SNPs; expect none",
    )
    parser.add_argument(
        "--work",
        type=Path,
        help="keep PLINK's files here (default: a temporary folder)",
    )
    parser.add_argument("--plink1", default="plink")
    parser.add_argument("--plink2", default="plink2")  # fmt: skip
    args = parser.parse_args()
    if args.work is not None:
        args.work.mkdir(parents=True, exist_ok=True)
        results = check(args, args.work)
    else:
        with tempfile.TemporaryDirectory() as work:
            results = check(args, Path(work))
    for passed, text in results:
        print(f"- {text}: {'PASS' if passed else 'FAIL'}.")
    sys.exit(0 if all(passed for passed, _ in results) else 1)


if __name__ == "__main__":
    main()
