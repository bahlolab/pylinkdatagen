# /// script
# requires-python = ">=3.12"
# dependencies = ["pybigwig>=0.3.22", "numpy>=2"]
# ///
"""Write the deCODE 2019 GRCh38 genetic maps in Eagle's text format.

UCSC hosts the deCODE maps (Halldorsson et al. 2019, Science 363:eaau1043) as
bigWigs of the recombination rate in cM/Mb over each map interval, built from the
paper's supplementary data S1 (paternal), S2 (maternal) and S3 (sex-averaged; on X
this is the female rate). Integrating rate times interval width gives the cumulative
map exactly. Gaps between intervals (centromeres, unmapped sequence) get no
recombination.

    uv run scripts/annotation/decode_map.py OUT_DIR

writes OUT_DIR/decode2019_{avg,pat,mat}_hg38.txt.gz with the header
`chr position COMBINED_rate(cM/Mb) Genetic_Map(cM)`, positions 1-based.
"""

import gzip
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pyBigWig

BASE = "https://hgdownload.soe.ucsc.edu/gbdb/hg38/recombRate"
MAPS = {"avg": "recombAvg.bw", "pat": "recombPat.bw", "mat": "recombMat.bw"}
CHROMOSOMES = [f"chr{c}" for c in range(1, 23)] + ["chrX"]


def download(url: str, path: Path) -> Path:
    """Fetch `url` to `path` unless it is already there."""
    if not path.exists():
        part = path.with_suffix(path.suffix + ".part")
        urllib.request.urlretrieve(url, part)
        part.rename(path)
    return path


def map_points(
    intervals: list[tuple[int, int, float]],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Positions (1-based), rates and cumulative cM at each interval's start and end."""
    iv = np.array(intervals, dtype=np.float64)
    start, end, rate = iv[:, 0], iv[:, 1], iv[:, 2]
    after = np.cumsum(rate * (end - start) / 1e6)
    before = np.concatenate([[0.0], after[:-1]])
    pos = np.empty(2 * len(iv), dtype=np.int64)
    pos[0::2], pos[1::2] = start + 1, end
    cm = np.empty(2 * len(iv))
    cm[0::2], cm[1::2] = before, after
    rates = np.repeat(rate, 2)
    keep = np.concatenate([[True], np.diff(pos) > 0])
    return pos[keep], rates[keep], cm[keep]


def write_map(bigwig: Path, out: Path) -> None:
    """Integrate one rate bigWig into an Eagle-format map."""
    bw = pyBigWig.open(str(bigwig))
    lengths = bw.chroms()
    with gzip.open(out, "wt") as handle:
        handle.write("chr position COMBINED_rate(cM/Mb) Genetic_Map(cM)\n")
        for chrom in CHROMOSOMES:
            if chrom not in lengths:
                continue
            intervals = bw.intervals(chrom)
            if not intervals:
                continue
            pos, rate, cm = map_points(intervals)
            name = chrom.removeprefix("chr")
            handle.writelines(
                f"{name} {p} {r:.6f} {c:.9f}\n"
                for p, r, c in zip(pos, rate, cm, strict=True)
            )
            print(f"{out.name} {chrom}: {cm[-1]:.2f} cM, {len(intervals)} intervals")
    bw.close()


def main(out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    for name, file in MAPS.items():
        bigwig = download(f"{BASE}/{file}", out_dir / file)
        write_map(bigwig, out_dir / f"decode2019_{name}_hg38.txt.gz")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
