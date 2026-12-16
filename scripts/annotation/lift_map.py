# /// script
# requires-python = ">=3.12"
# dependencies = ["liftover>=1.3", "numpy>=2", "polars>=1"]
# ///
"""Lift the deCODE 2019 GRCh38 genetic maps to GRCh37 with the UCSC chain file.

deCODE published its 2019 maps on GRCh38 only. This script moves each map point to
GRCh37 with the UCSC hg38ToHg19 chain and keeps its genetic position (cM). A point
is dropped when it

- does not map (`unmapped`),
- maps to more than one place (`multiple`; the UCSC chain gives at most one, so this
  count should be 0),
- maps to another chromosome, including alternative haplotypes (`other_chrom`),
- maps on the minus strand, so its segment is inverted between the builds
  (`inverted`),
- repeats the GRCh37 position and cM of an earlier point (`duplicate`; the first is
  kept), or
- breaks the order of position and cM on GRCh37 (`non_monotone`). The points kept
  are the largest set in which the cM never decreases as the GRCh37 position rises,
  and no two share a position. When a segment is moved, the larger side keeps its
  points and the others, which can be the stretch the segment jumps over, are dropped;
  interpolation then runs straight across the gap.

An inverted segment is dropped by strand, not by order, because its points fall in
reverse cM order and the largest ordered subset would keep one of them, flattening the
map across the segment and pushing its genetic length into the interval after it.

The rate column is recomputed from the kept points: the rate at a point is the cM
gained up to the next point, per Mb, and 0 at the last point of a chromosome.

    uv run scripts/annotation/lift_map.py MAP_DIR OUT_DIR [--chain-sha256 HEX]

reads MAP_DIR/decode2019_{avg,pat,mat}_hg38.txt.gz (from decode_map.py), downloads
the chain into OUT_DIR unless it is there, and stops unless its SHA-256 is
`CHAIN_SHA256` (the chain used for the GRCh37 annotation). Give `--chain-sha256` to
use a newer chain on purpose. It writes OUT_DIR/decode2019_{avg,pat,mat}_hg19.txt.gz in
the same Eagle format and OUT_DIR/decode2019_hg19_liftover_counts.tsv with the drop
counts per map and chromosome. It prints the counts and the SHA-256 of the chain.
"""

import argparse
import bisect
import gzip
import hashlib
import urllib.request
from collections.abc import Callable, Sequence
from pathlib import Path

import numpy as np
import polars as pl

CHAIN_URL = (
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz"
)
CHAIN_SHA256 = "14a712e8e147d9fc8e9d87d51977b46f6f8ddb93efbe5d0843d86b6205f587b1"
"""SHA-256 of the hg38ToHg19 chain downloaded in December 2026."""
MAPS = ("avg", "pat", "mat")
HEADER = "chr position COMBINED_rate(cM/Mb) Genetic_Map(cM)\n"
MAP_SCHEMA = {"chrom": pl.String, "pos": pl.Int64, "rate": pl.Float64, "cm": pl.Float64}
"""Columns of a lifted map, so that a chromosome with no point left still stacks."""
DROPS = ("unmapped", "multiple", "other_chrom", "inverted", "duplicate", "non_monotone")
"""Reasons a map point is dropped, in the order they are tested and reported."""

Lifter = Callable[[str, int], Sequence[tuple[str, int, str]]]
"""Maps a chromosome and 1-based position to its (chromosome, 1-based position,
strand) hits on the other build."""


def download(url: str, path: Path) -> Path:
    """Fetch `url` to `path` unless it is already there."""
    if not path.exists():
        part = path.with_suffix(path.suffix + ".part")
        urllib.request.urlretrieve(url, part)
        part.rename(path)
    return path


def sha256(path: Path) -> str:
    """Hex SHA-256 of a file."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def verify_chain(chain: Path, expected: str) -> None:
    """Stop unless the chain file's SHA-256 is `expected`."""
    found = sha256(chain)
    if found != expected.lower():
        raise SystemExit(
            f"{chain}: SHA-256 {found} is not the expected {expected}. Delete the file "
            "to download it again, or give --chain-sha256 to use this chain on purpose."
        )


def chain_lifter(chain: Path) -> Lifter:
    """A `Lifter` reading a UCSC chain file with the `liftover` package."""
    from liftover import ChainFile

    lifter = ChainFile(str(chain), one_based=True)
    return lambda chrom, pos: lifter.convert_coordinate(f"chr{chrom}", pos)


def read_map(path: Path) -> pl.DataFrame:
    """An Eagle-format map as chrom (bare name), pos and cm, in file order."""
    frame = pl.read_csv(
        path, separator=" ", schema_overrides={"chr": pl.String, "position": pl.Int64}
    )
    return frame.select(
        pl.col("chr").str.strip_prefix("chr").alias("chrom"),
        pl.col("position").alias("pos"),
        pl.col("Genetic_Map(cM)").cast(pl.Float64).alias("cm"),
    )


def lift_points(
    chrom: str, positions: Sequence[int], lift: Lifter
) -> tuple[np.ndarray, np.ndarray]:
    """GRCh37 positions of one chromosome's points, and why each unusable one fails.

    The reason is "" for a point that maps once to the same chromosome on the plus
    strand, otherwise one of the first four `DROPS`; its position is then 0.
    """
    lifted = np.zeros(len(positions), dtype=np.int64)
    reasons = np.full(len(positions), "", dtype=object)
    for i, pos in enumerate(positions):
        hits = lift(chrom, int(pos))
        if not hits:
            reasons[i] = "unmapped"
        elif len(hits) > 1:
            reasons[i] = "multiple"
        elif hits[0][0].removeprefix("chr") != chrom:
            reasons[i] = "other_chrom"
        elif hits[0][2] == "-":
            reasons[i] = "inverted"
        else:
            lifted[i] = hits[0][1]
    return lifted, reasons


def first_pairs(pos: np.ndarray, cm: np.ndarray) -> np.ndarray:
    """Mask of the first point of each distinct (position, cM) pair."""
    first = np.zeros(len(pos), dtype=bool)
    if len(pos):
        pairs = np.stack([pos.astype(np.float64), cm.astype(np.float64)], axis=1)
        first[np.unique(pairs, axis=0, return_index=True)[1]] = True
    return first


def monotone_subset(pos: np.ndarray, cm: np.ndarray) -> np.ndarray:
    """Mask of the largest subset whose cM never decreases as position rises.

    Positions in the subset are distinct. Repeated (position, cM) pairs are dropped
    first, keeping the first of each. The rest are taken in order of position, and
    of cM from high to low within a position, so a run whose cM never decreases can
    hold at most one point per position.
    """
    index = np.flatnonzero(first_pairs(pos, cm))
    order = index[np.lexsort((-cm[index], pos[index]))]
    tails: list[float] = []  # smallest last cM of a kept run of each length
    tail_index: list[int] = []
    parent = np.full(len(order), -1, dtype=np.int64)
    for rank, i in enumerate(order):
        length = bisect.bisect_right(tails, cm[i])
        if length:
            parent[rank] = tail_index[length - 1]
        if length == len(tails):
            tails.append(cm[i])
            tail_index.append(rank)
        else:
            tails[length] = cm[i]
            tail_index[length] = rank
    keep = np.zeros(len(pos), dtype=bool)
    rank = tail_index[-1] if tail_index else -1
    while rank >= 0:
        keep[order[rank]] = True
        rank = parent[rank]
    return keep


def rates(pos: np.ndarray, cm: np.ndarray) -> np.ndarray:
    """cM/Mb from each point to the next, 0 at the last point."""
    out = np.zeros(len(pos))
    if len(pos) > 1:
        out[:-1] = np.diff(cm) / np.diff(pos) * 1e6
    return out


def lift_chromosome(
    chrom: str, pos: np.ndarray, cm: np.ndarray, lift: Lifter
) -> tuple[pl.DataFrame, dict[str, int]]:
    """One chromosome's lifted map (chrom, pos, rate, cm) and its drop counts."""
    lifted, reasons = lift_points(chrom, pos, lift)
    mapped = reasons == ""
    unique = np.zeros(len(pos), dtype=bool)
    unique[mapped] = first_pairs(lifted[mapped], cm[mapped])
    reasons[mapped & ~unique] = "duplicate"
    keep = np.zeros(len(pos), dtype=bool)
    keep[unique] = monotone_subset(lifted[unique], cm[unique])
    reasons[unique & ~keep] = "non_monotone"
    counts = {"input": len(pos)}
    counts |= {reason: int(np.sum(reasons == reason)) for reason in DROPS}
    counts["kept"] = int(keep.sum())
    order = np.argsort(lifted[keep], kind="stable")
    new_pos, new_cm = lifted[keep][order], cm[keep][order]
    frame = pl.DataFrame(
        {
            "chrom": [chrom] * len(new_pos),
            "pos": new_pos,
            "rate": rates(new_pos, new_cm),
            "cm": new_cm,
        },
        schema=MAP_SCHEMA,
    )
    return frame, counts


def lift_map(
    genetic_map: pl.DataFrame, lift: Lifter
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """A whole lifted map, and a table of drop counts with one row per chromosome."""
    parts, rows = [], []
    for (chrom,), part in genetic_map.group_by("chrom", maintain_order=True):
        frame, counts = lift_chromosome(
            str(chrom), part["pos"].to_numpy(), part["cm"].to_numpy(), lift
        )
        parts.append(frame)
        rows.append({"chrom": str(chrom), **counts})
    return pl.concat(parts), pl.DataFrame(rows)


def write_map(path: Path, lifted: pl.DataFrame) -> None:
    """Write a lifted map in Eagle's text format, as decode_map.py does."""
    with gzip.open(path, "wt") as handle:
        handle.write(HEADER)
        handle.writelines(
            f"{c} {p} {r:.6f} {m:.9f}\n" for c, p, r, m in lifted.iter_rows()
        )


def main(map_dir: Path, out_dir: Path, chain_sha256: str = CHAIN_SHA256) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    chain = download(CHAIN_URL, out_dir / Path(CHAIN_URL).name)
    verify_chain(chain, chain_sha256)
    print(f"chain {chain.name} sha256 {sha256(chain)}")
    lift = chain_lifter(chain)
    tables = []
    for name in MAPS:
        lifted, counts = lift_map(
            read_map(map_dir / f"decode2019_{name}_hg38.txt.gz"), lift
        )
        write_map(out_dir / f"decode2019_{name}_hg19.txt.gz", lifted)
        counts = counts.select(pl.lit(name).alias("map"), pl.all())
        tables.append(counts)
        total = counts.drop("map", "chrom").sum().row(0, named=True)
        print(f"decode2019_{name}: " + ", ".join(f"{k} {v}" for k, v in total.items()))
    pl.concat(tables).write_csv(
        out_dir / "decode2019_hg19_liftover_counts.tsv", separator="\t"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("map_dir", type=Path)
    parser.add_argument("out_dir", type=Path)
    parser.add_argument("--chain-sha256", default=CHAIN_SHA256)
    args = parser.parse_args()
    main(args.map_dir, args.out_dir, args.chain_sha256)
