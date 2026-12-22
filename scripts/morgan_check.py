# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Helpers to check the MORGAN files of `linkdatagen run --prog morgan` with `lm_markers`.

`scripts/annotation/morgan_check.sbatch` uses these on the CEPH 1463 Platinum Pedigree
with the planted traits of `scripts/family_check.py plant`:

  uv run scripts/morgan_check.py pedigree --ped family.ped --trait trait/dominant.ped \\
      --out family_dominant.ped
  uv run scripts/morgan_check.py lods --output lm_markers.out \\
      --map RUN/merlin/merlin_5_family_dominant.map --out lods.tsv

`pedigree` copies a six-column pedigree file with the affection status of the
individuals in a second pedigree file. An individual that the second file does not hold
gets the status 0 (unknown). It stops if a child comes before a parent, because
`lm_markers` reads only a pedigree in which each parent comes first.

`lods` reads the LOD scores that `lm_markers` of MORGAN 2.9 prints for one chromosome,
from its exact computation or from its Monte Carlo estimate.
`lm_markers` names the markers `marker-1`, `marker-2` and so on, in the order of the
`.mar` file. The MERLIN map of the same run lists the same markers in the same order, so
it gives each LOD its marker name and position. The result has the columns of
`scripts/lod_check.py lods` (`chrom`, `cm`, `marker`, `lod`), so
`scripts/family_check.py lodcheck` reads it.
"""

import argparse
import csv
import re
import sys
from pathlib import Path

# The column heading of the LOD table. The line above it differs between the exact
# computation of a small pedigree and the Monte Carlo estimate.
LOD_COLUMNS = re.compile(r"or marker\s+male\s+female\s+LodScore\s+StdErr")
MARKER_ROW = re.compile(r"^\s*marker-(\d+)\s+\S+\s+\S+\s+(\S+)\s+\S+\s*$")
UNKNOWN = "0"


class CheckError(Exception):
    """An input that the check cannot use."""


# --- pedigree -----------------------------------------------------------------------


def read_pedigree(path: Path) -> list[list[str]]:
    """The six fields of each line of a pedigree file."""
    rows = [line.split() for line in path.read_text().splitlines() if line.strip()]
    for row in rows:
        if len(row) != 6:
            raise CheckError(f"{path}: a line has {len(row)} fields, not 6")
    return rows


def require_parents_first(rows: list[list[str]], path: Path) -> None:
    """Stop if an individual comes before its father or mother."""
    seen: set[str] = set()
    for _, iid, father, mother, _, _ in rows:
        for parent in (father, mother):
            if parent != "0" and parent not in seen:
                raise CheckError(
                    f"{path}: {iid} comes before its parent {parent}, "
                    "and lm_markers needs each parent first"
                )
        seen.add(iid)


def with_affection(rows: list[list[str]], trait: list[list[str]]) -> list[list[str]]:
    """The rows with the affection of `trait`, and 0 for an individual not in it."""
    status = {(fid, iid): affection for fid, iid, _, _, _, affection in trait}
    return [[*row[:5], status.get((row[0], row[1]), UNKNOWN)] for row in rows]


def pedigree(args: argparse.Namespace) -> None:
    rows = read_pedigree(args.ped)
    require_parents_first(rows, args.ped)
    merged = with_affection(rows, read_pedigree(args.trait))
    args.out.write_text("".join(" ".join(row) + "\n" for row in merged))
    known = sum(row[5] != UNKNOWN for row in merged)
    print(
        f"{args.out}: {len(merged)} individuals, {known} with a known affection status"
    )


# --- LOD scores ---------------------------------------------------------------------


def marker_lods(text: str) -> list[float]:
    """The LOD at each marker, in marker order, from the output of one `lm_markers` run."""
    tables = LOD_COLUMNS.split(text)
    if len(tables) != 2:
        raise CheckError(
            f"expected one LOD table in the lm_markers output, found {len(tables) - 1}"
        )
    lods: list[float] = []
    for line in tables[1].splitlines():
        row = MARKER_ROW.match(line)
        if row is None:
            continue
        if int(row.group(1)) != len(lods) + 1:
            raise CheckError(f"marker-{row.group(1)} is out of order in the LOD table")
        lods.append(float(row.group(2)))
    if not lods:
        raise CheckError("the LOD table of the lm_markers output has no marker rows")
    return lods


def read_map(path: Path) -> list[tuple[str, str, str]]:
    """Chromosome, marker name and cM of each marker in a MERLIN map file."""
    with path.open(newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    if not rows or rows[0][:3] != ["CHROMOSOME", "MARKER", "POSITION"]:
        raise CheckError(f"{path} is not a MERLIN map with a header line")
    return [(chrom, marker, cm) for chrom, marker, cm, *_ in rows[1:]]


def lods(args: argparse.Namespace) -> None:
    scores = marker_lods(args.output.read_text())
    markers = read_map(args.map)
    if len(scores) != len(markers):
        raise CheckError(
            f"{args.output} has a LOD for {len(scores)} markers, "
            f"but {args.map} has {len(markers)} markers"
        )
    with args.out.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["chrom", "cm", "marker", "lod"])
        for (chrom, marker, cm), lod in zip(markers, scores, strict=True):
            writer.writerow([chrom, cm, marker, lod])
    print(f"{args.out}: {len(scores)} markers, maximum LOD {max(scores):.3f}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = parser.add_subparsers(required=True)
    p = sub.add_parser(
        "pedigree", help="A pedigree file with the affection of another."
    )
    p.add_argument("--ped", type=Path, required=True)
    p.add_argument("--trait", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.set_defaults(func=pedigree)
    lo = sub.add_parser("lods", help="The LOD at each marker from lm_markers output.")
    lo.add_argument("--output", type=Path, required=True)
    lo.add_argument("--map", type=Path, required=True)
    lo.add_argument("--out", type=Path, required=True)
    lo.set_defaults(func=lods)
    args = parser.parse_args()
    try:
        args.func(args)
    except CheckError as error:
        sys.exit(f"Error: {error}")


if __name__ == "__main__":
    main()
