# /// script
# requires-python = ">=3.12"
# dependencies = ["polars>=1", "numpy>=2", "liftover>=1.3"]
# ///
"""Explain, region by region, where two MERLIN LOD curves differ outside the peaks.

Texts say "r997" and "the port", because the port's build is GRCh38 or, with a GRCh37
annotation, hg19. Column and file names keep the names `hg19` and `grch38`.

The input is one family folder of `scripts/annotation/lod_check_smith.sbatch`: r997 on
hg19 (`perl/`) against `linkdatagen run` on the same calls lifted to GRCh38 (`port/`):

  uv run scripts/lod_regions.py --family-dir lod_smith/famA --family A --out regions/famA

The folder holds `lods_hg19.tsv`, `lods_grch38.tsv`, `lifted.tsv`, `famA.grch38.vcf`,
`perl/{calls.brlmm,famA.ws,famA.ped,out_merlin/,out_tables/}` and `port/{merlin/,
orderedSNPs.txt,MendelErrors.txt}`.

1. Curves. Both curves are put on GRCh38 positions and interpolated onto a common grid
   (`--grid`, default 50,000 bp) over the autosomes. A grid point is compared only
   between the first and last marker that both curves have on its chromosome (no
   extrapolation). Each curve gets a floor of `--floor` (default -2) before the
   comparison, because a LOD below -2 excludes linkage whatever its value is. The
   report gives the share of compared points where the curves are more than
   `--threshold` LOD apart, the same share without the floor, and the Pearson
   correlation. A LOD of minus infinity is read as -1000, far below the floor, so it is
   interpolated like any finite value and clipped afterwards, also in the share
   without the floor; a null, NaN or plus infinity LOD stops the script.
2. Regions. Adjacent grid points that are more than the threshold apart form a region.
   Each point stands for the window of one grid width centred on it. Regions are ranked
   by the largest difference times the length, ties by chromosome and start. Every region gets the marker table and a
   cause, or the `--top` highest when that option is given. The report lists the first
   20 regions.
3. Markers. For each of those regions, the selected markers of each pipeline inside it
   and the nearest selected marker on each side are listed side by side, matched by
   GRCh38 position. An r997 marker without a GRCh38 position is not in the table. Selected
   markers of either pipeline within 500 kb outside each end of the region are listed
   as flanks, or the nearest one on that side when none is that close. A position that
   one pipeline's list lacks is looked up in the other pipeline's whole selected table
   before it gets a fate. An r997 marker and a port marker at one position are one row
   only when the ID of the VCF row there is the r997 marker's name; otherwise they are
   two rows, and the r997 marker's fate in the port is not_in_annotation. The report
   counts the distinct markers that both selected among the rows and those whose
   genotypes differ. Genotypes of the hg19 markers are turned to the port's allele
   order when both pipelines have the marker. Allele 1 of the port is the first of REF
   and ALT in alphabetical order, which is the rule of the panel annotations that
   `linkdatagen annot` builds.
   The rs name of a site in the evidence is the ID of the VCF row at that site, which
   names the marker that the port's genotype came from.
   A marker that only one pipeline selected gets a fate in the other pipeline:
   not_in_annotation (no site with the same position and alleles in the GRCh38 VCF,
   port only), no_call (every genotyped member missing), removed_mendel,
   ordered_not_selected, or not_ordered (called, but not among the markers available
   for selection).
4. Cause. Each region gets the first rule that holds, from its inside markers. A marker
   shows the pattern of another when every member with a call in the first has a call in
   the other and the two genotypes of those members are alike, whichever allele is
   called 1. A missing genotype is never part of a pattern:
   (a) marker_one_side: a marker that only one pipeline selected has at least one call
   and at least one marker of the other pipeline lies within 500 kb of it, but none of
   them shows its pattern. The other pipeline therefore does not see that pattern at
   that place;
   (a2) marker_gap: such a marker has at least one call and no marker of the other
   pipeline lies within 500 kb of it;
   (b) frequency: markers selected by both have the same genotypes, and the frequency
   of allele 1 differs by more than 0.1 at one or more of them;
   (c) map: markers selected by both have the same genotypes and frequencies, and the
   cM distance between consecutive shared markers differs by more than 0.1 cM;
   (d) unexplained.
   The rules are a first pass: read `markers.tsv` to confirm them.

Outputs in `--out`: `regions.tsv`, `markers.tsv` and `report.md`.
"""

import argparse
import sys
from collections import Counter
from dataclasses import dataclass
from itertools import pairwise
from pathlib import Path

import numpy as np
import polars as pl
from lod_check import AUTOSOMES, grch38_positions, read_calls

FREQ_DIFF = 0.1
CM_DIFF = 0.1
NEAR_BP = 500_000
REPORT_ROWS = 20
CAUSES = ["marker_one_side", "marker_gap", "frequency", "map", "unexplained"]
MISSING_GT = "0/0"
REGION_COLUMNS = [
    "rank",
    "chrom",
    "start",
    "end",
    "length",
    "mean_lod_hg19",
    "mean_lod_grch38",
    "max_diff",
    "score",
    "cause",
    "detail",
]
MARKER_COLUMNS = [
    "region",
    "chrom",
    "pos38",
    "role",
    "marker_hg19",
    "marker_grch38",
    "cm_hg19",
    "cm_grch38",
    "freq1_hg19",
    "freq1_grch38",
    "gt_hg19",
    "gt_grch38",
    "fate_in_hg19",
    "fate_in_grch38",
]


# Curves


MINUS_INFINITY_LOD = -1000.0


def read_curve(path: Path, lifted: pl.DataFrame | None) -> pl.DataFrame:
    """Autosomal LOD curve on GRCh38 positions: chrom, pos38, lod, sorted, one row per position.

    A LOD of minus infinity is read as `MINUS_INFINITY_LOD`, far below any floor, so it
    is interpolated like a finite value and clipped later by `apply_floor`. Stops when an autosomal marker has a
    null, NaN or plus infinity LOD.
    """
    table = pl.read_csv(path, separator="\t", schema_overrides={"chrom": pl.String})
    curve = grch38_positions(table, lifted).filter(pl.col("chrom").is_in(AUTOSOMES))
    lod = pl.col("lod")
    bad = curve.filter(lod.is_null() | lod.is_nan() | (lod == float("inf"))).height
    if bad:
        raise SystemExit(f"{path}: {bad} autosomal markers have no usable LOD value")
    curve = curve.with_columns(
        pl.when(lod == float("-inf"))
        .then(MINUS_INFINITY_LOD)
        .otherwise(lod)
        .alias("lod")
    )
    return (
        curve.select("chrom", "pos38", "lod")
        .unique(["chrom", "pos38"], keep="last")
        .sort(pl.col("chrom").cast(pl.Int32), "pos38")
    )


def interpolate(pos: np.ndarray, lod: np.ndarray, grid_pos: np.ndarray) -> np.ndarray:
    """Linear interpolation of a curve; NaN outside its first and last position."""
    out = np.interp(grid_pos, pos, lod)
    outside = (grid_pos < pos[0]) | (grid_pos > pos[-1])
    return np.where(outside, np.nan, out)


def common_grid(first: pl.DataFrame, second: pl.DataFrame, grid: int) -> pl.DataFrame:
    """Both curves interpolated at every multiple of `grid` that both span, per chromosome."""
    rows: list[pl.DataFrame] = []
    for chrom in AUTOSOMES:
        a = first.filter(pl.col("chrom") == chrom)
        b = second.filter(pl.col("chrom") == chrom)
        if a.is_empty() or b.is_empty():
            continue
        low = max(a["pos38"].min(), b["pos38"].min())  # ty: ignore[no-matching-overload]
        high = min(a["pos38"].max(), b["pos38"].max())  # ty: ignore[no-matching-overload]
        points = np.arange(-(-low // grid) * grid, high + 1, grid)
        if points.size == 0:
            continue
        rows.append(
            pl.DataFrame(
                {
                    "chrom": [chrom] * points.size,
                    "pos": points,
                    "lod_hg19": interpolate(
                        a["pos38"].to_numpy(), a["lod"].to_numpy(), points
                    ),
                    "lod_grch38": interpolate(
                        b["pos38"].to_numpy(), b["lod"].to_numpy(), points
                    ),
                }
            )
        )
    if not rows:
        return pl.DataFrame(
            schema={
                "chrom": pl.String,
                "pos": pl.Int64,
                "lod_hg19": pl.Float64,
                "lod_grch38": pl.Float64,
            }
        )
    return pl.concat(rows).with_columns(pl.col("pos").cast(pl.Int64))


def apply_floor(points: pl.DataFrame, floor: float) -> pl.DataFrame:
    """Both curves with every value below `floor` raised to it."""
    return points.with_columns(pl.col("lod_hg19", "lod_grch38").clip(lower_bound=floor))


def agreement(points: pl.DataFrame, threshold: float) -> tuple[float, float]:
    """Share of grid points more than `threshold` apart, and the Pearson correlation."""
    if points.is_empty():
        return float("nan"), float("nan")
    diff = (points["lod_hg19"] - points["lod_grch38"]).abs()
    share = float((diff > threshold).mean())  # ty: ignore[invalid-argument-type]
    a, b = points["lod_hg19"].to_numpy(), points["lod_grch38"].to_numpy()
    if points.height < 2 or np.std(a) == 0 or np.std(b) == 0:
        return share, float("nan")
    return share, float(np.corrcoef(a, b)[0, 1])


# Regions


def find_regions(points: pl.DataFrame, threshold: float, grid: int) -> pl.DataFrame:
    """Runs of adjacent grid points that are more than `threshold` apart, best first."""
    schema = {
        "chrom": pl.String,
        "start": pl.Int64,
        "end": pl.Int64,
        "length": pl.Int64,
        "mean_lod_hg19": pl.Float64,
        "mean_lod_grch38": pl.Float64,
        "max_diff": pl.Float64,
        "score": pl.Float64,
    }
    far = points.with_columns(
        diff=(pl.col("lod_hg19") - pl.col("lod_grch38")).abs()
    ).filter(pl.col("diff") > threshold)
    if far.is_empty():
        return pl.DataFrame(schema=schema)
    far = far.sort(pl.col("chrom").cast(pl.Int32), "pos").with_columns(
        run=(
            (pl.col("chrom") != pl.col("chrom").shift())
            | (pl.col("pos") - pl.col("pos").shift() != grid)
        )
        .fill_null(True)
        .cum_sum()
    )
    half = grid // 2
    regions = (
        far.group_by("run", maintain_order=True)
        .agg(
            chrom=pl.col("chrom").first(),
            first=pl.col("pos").min(),
            last=pl.col("pos").max(),
            mean_lod_hg19=pl.col("lod_hg19").mean(),
            mean_lod_grch38=pl.col("lod_grch38").mean(),
            max_diff=pl.col("diff").max(),
        )
        .with_columns(
            start=(pl.col("first") - half).clip(lower_bound=0),
            end=pl.col("last") + half,
        )
        .with_columns(length=pl.col("end") - pl.col("start"))
        .with_columns(score=pl.col("max_diff") * pl.col("length"))
    )
    return regions.select(list(schema)).sort(
        pl.col("score"),
        pl.col("chrom").cast(pl.Int32),
        pl.col("start"),
        descending=[True, False, False],
    )


# MERLIN files


def canonical_gt(token: str) -> str:
    """A MERLIN genotype `a/b` with the smaller allele first."""
    a, b = token.split("/")
    return "/".join(sorted([a, b]))


def flip_gt(gt: str) -> str:
    """Swap alleles 1 and 2 in a genotype string `IID=a/b;IID=a/b`."""
    swap = {"1": "2", "2": "1", "0": "0"}
    out = []
    for item in gt.split(";"):
        iid, token = item.split("=")
        a, b = token.split("/")
        out.append(f"{iid}={canonical_gt(swap[a] + '/' + swap[b])}")
    return ";".join(out)


def pattern(gt: str) -> str:
    """A genotype string that does not depend on which allele is called 1.

    Two members who are homozygous for the same allele keep a pattern that differs
    from two members who are homozygous for different alleles.
    """
    return min(gt, flip_gt(gt))


def calls_of(gt: str) -> dict[str, str]:
    """The genotype of each member in a string `IID=a/b;IID=a/b`."""
    return dict(item.split("=") for item in gt.split(";"))


def has_call(gt: str) -> bool:
    """True when at least one member has a genotype that is not missing."""
    return any(token != MISSING_GT for token in calls_of(gt).values())


def has_pattern(marker_gt: str, other_gt: str) -> bool:
    """True when the other marker shows the pattern of the marker.

    Only the members with a call in the marker count. A missing call of the other
    marker for any of them means no pattern. Which allele is called 1 does not matter.
    """
    own, other = calls_of(marker_gt), calls_of(other_gt)
    called = [iid for iid, token in own.items() if token != MISSING_GT]
    if not called or any(other.get(iid, MISSING_GT) == MISSING_GT for iid in called):
        return False

    def restrict(calls: dict[str, str]) -> str:
        return ";".join(f"{iid}={calls[iid]}" for iid in called)

    return pattern(restrict(own)) == pattern(restrict(other))


def merlin_files(merlin: Path, chrom: str) -> tuple[Path, Path, Path]:
    """The .map, .ped and .freq of one chromosome."""
    found = sorted(merlin.glob(f"merlin_{chrom}_*.map"))
    if len(found) != 1:
        raise SystemExit(
            f"expected one merlin_{chrom}_*.map in {merlin}, found {found}"
        )
    stem = found[0].with_suffix("")
    return stem.with_suffix(".map"), stem.with_suffix(".ped"), stem.with_suffix(".freq")


def read_merlin(merlin: Path, chrom: str) -> pl.DataFrame:
    """Markers of one chromosome in map order: marker, cm, freq1, freq2, gt.

    `gt` lists the genotype `a/b` of each member with at least one call, as
    `IID=a/b;IID=a/b`. A missing genotype is `0/0`.
    """
    map_path, ped_path, freq_path = merlin_files(merlin, chrom)
    rows = [line.split("\t") for line in map_path.read_text().splitlines()[1:] if line]
    names = [r[1] for r in rows]
    cms = [float(r[2]) for r in rows]
    freqs = [
        line.split()[1:3]
        for line in freq_path.read_text().splitlines()
        if line.startswith("F ")
    ]
    n = len(names)
    people = [
        line.rstrip("\n").split("\t")[: 5 + n]
        for line in ped_path.read_text().splitlines()
        if line.strip()
    ]
    typed = [p for p in people if any(canonical_gt(t) != MISSING_GT for t in p[5:])]
    gts = [
        ";".join(f"{p[1]}={canonical_gt(p[5 + i])}" for p in typed)
        for i in range(len(names))
    ]
    return pl.DataFrame(
        {
            "marker": names,
            "cm": cms,
            "freq1": [float(f[0]) for f in freqs],
            "freq2": [float(f[1]) for f in freqs],
            "gt": gts,
        }
    )


def selected_hg19(merlin: Path, chrom: str, lifted: pl.DataFrame) -> pl.DataFrame:
    """r997's selected markers on one chromosome with GRCh38 position and allele 1.

    Markers that did not lift have no position and are dropped. Allele 1 is the A
    allele on the GRCh38 forward strand.
    """
    table = lifted.select(
        marker="rs",
        pos38=pl.col("pos38").cast(pl.Int64),
        allele1=pl.col("a38"),
    ).unique("marker")
    return (
        read_merlin(merlin, chrom)
        .join(table, on="marker", how="inner")
        .unique("pos38", keep="first", maintain_order=True)
        .sort("pos38")
    )


def selected_port(merlin: Path, chrom: str) -> pl.DataFrame:
    """The port's selected markers with position and allele 1, from `chr:pos:ref:alt`.

    Allele 1 (A) is the first of REF and ALT in alphabetical order, as in a panel
    annotation that `linkdatagen annot` built.
    """
    markers = read_merlin(merlin, chrom)
    parts = pl.col("marker").str.split(":")
    return (
        markers.with_columns(
            pos38=parts.list.get(1).cast(pl.Int64),
            allele1=pl.min_horizontal(parts.list.get(2), parts.list.get(3)),
        )
        .unique("pos38", keep="first", maintain_order=True)
        .sort("pos38")
    )


# Evidence for the fate of a marker that one pipeline did not select


@dataclass
class Evidence:
    """What the files of each pipeline show about single markers."""

    rs_at: dict[tuple[str, int], str]
    hg19_no_call: set[str]
    hg19_mendel: set[str]
    hg19_ordered: set[str]
    vcf_sites: set[tuple[str, int]]
    vcf_no_call: set[tuple[str, int]]
    port_mendel: set[tuple[str, int]]
    port_ordered: set[tuple[str, int]]


def table_rows(path: Path, width: int) -> list[list[str]]:
    """Tab-separated lines of at least `width` fields whose first field is a number."""
    rows = [line.split("\t") for line in path.read_text().splitlines()]
    return [r for r in rows if len(r) >= width and (r[0].isdigit() or r[0] == "X")]


def ordered_names(path: Path) -> set[str]:
    """Marker names in r997's `orderedSNPs.txt`."""
    return {r[1] for r in table_rows(path, 9)}


def ordered_positions(path: Path) -> set[tuple[str, int]]:
    """(chrom, bp) pairs in the port's `orderedSNPs.txt`."""
    return {(r[0], int(r[8])) for r in table_rows(path, 9)}


def read_vcf_sites(path: Path) -> tuple[set[tuple[str, int]], set[tuple[str, int]]]:
    """Sites of the GRCh38 VCF, and the sites where every genotype is missing."""
    vcf = pl.read_csv(
        path, separator="\t", comment_prefix="##", infer_schema=False
    ).rename({"#CHROM": "chrom"})
    samples = vcf.columns[9:]
    missing = pl.all_horizontal([pl.col(s).str.starts_with(".") for s in samples])
    sites = vcf.with_columns(
        chrom=pl.col("chrom").str.strip_prefix("chr"), pos=pl.col("POS").cast(pl.Int64)
    )
    every = set(zip(sites["chrom"], sites["pos"]))
    none = sites.filter(missing)
    return every, set(zip(none["chrom"], none["pos"]))


def read_vcf_ids(path: Path) -> dict[tuple[str, int], str]:
    """The ID (the r997 marker name) of each site of the GRCh38 VCF, by (chrom, bp)."""
    vcf = pl.read_csv(
        path, separator="\t", comment_prefix="##", infer_schema=False
    ).rename({"#CHROM": "chrom"})
    chrom = vcf["chrom"].str.strip_prefix("chr")
    return dict(zip(zip(chrom, vcf["POS"].cast(pl.Int64)), vcf["ID"]))


def read_evidence(family_dir: Path, family: str) -> Evidence:
    """Read the files that tell what happened to a marker in each pipeline."""
    perl, port = family_dir / "perl", family_dir / "port"
    calls = read_calls(
        perl / "calls.brlmm", perl / f"fam{family}.ws", perl / f"fam{family}.ped"
    )
    samples = calls.columns[1:]
    empty = calls.filter(pl.all_horizontal([pl.col(s) < 0 for s in samples]))
    vcf_path = family_dir / f"fam{family}.grch38.vcf"
    vcf_sites, vcf_no_call = read_vcf_sites(vcf_path)
    hg19_mendel = {r[3] for r in table_rows(perl / "out_tables/MendelErrors.txt", 4)}
    port_mendel = {(r[0], int(r[2])) for r in table_rows(port / "MendelErrors.txt", 4)}
    return Evidence(
        rs_at=read_vcf_ids(vcf_path),
        hg19_no_call=set(empty["rs"]),
        hg19_mendel=hg19_mendel,
        hg19_ordered=ordered_names(perl / "out_tables/orderedSNPs.txt"),
        vcf_sites=vcf_sites,
        vcf_no_call=vcf_no_call,
        port_mendel=port_mendel,
        port_ordered=ordered_positions(port / "orderedSNPs.txt"),
    )


def fate_in_port(site: tuple[str, int], ev: Evidence) -> str:
    """What happened in the port to a marker that r997 selected."""
    if site not in ev.vcf_sites:
        return "not_in_annotation"
    if site in ev.vcf_no_call:
        return "no_call"
    if site in ev.port_mendel:
        return "removed_mendel"
    if site in ev.port_ordered:
        return "ordered_not_selected"
    return "not_ordered"


def fate_in_hg19(site: tuple[str, int], ev: Evidence) -> str:
    """What happened in r997 to a marker that the port selected."""
    rs = ev.rs_at[site]
    if rs in ev.hg19_no_call:
        return "no_call"
    if rs in ev.hg19_mendel:
        return "removed_mendel"
    if rs in ev.hg19_ordered:
        return "ordered_not_selected"
    return "not_ordered"


# Markers of a region


def pick_markers(selected: pl.DataFrame, start: int, end: int) -> pl.DataFrame:
    """Selected markers inside [start, end] and the flanks on each side.

    A flank is every marker within `NEAR_BP` outside the region, or the nearest one on
    that side when none is that close.
    """
    inside = selected.filter(pl.col("pos38").is_between(start, end))
    before = selected.filter(pl.col("pos38") < start)
    after = selected.filter(pl.col("pos38") > end)
    left = before.filter(pl.col("pos38") >= start - NEAR_BP)
    right = after.filter(pl.col("pos38") <= end + NEAR_BP)
    if left.is_empty():
        left = before.tail(1)
    if right.is_empty():
        right = after.head(1)
    return pl.concat(
        [
            left.with_columns(role=pl.lit("left_flank")),
            inside.with_columns(role=pl.lit("inside")),
            right.with_columns(role=pl.lit("right_flank")),
        ]
    )


def to_port_order(row: dict, port_allele1: str) -> dict:
    """The hg19 marker's genotype and frequencies with the port's allele 1."""
    if row["allele1"] == port_allele1:
        return row
    return {
        **row,
        "gt": flip_gt(row["gt"]),
        "freq1": row["freq2"],
        "freq2": row["freq1"],
    }


def find_marker(selected: pl.DataFrame, pos: int, role: str) -> dict | None:
    """The selected marker at `pos` with the given role, or None when there is none."""
    found = selected.filter(pl.col("pos38") == pos).head(1)
    if found.is_empty():
        return None
    return {**found.row(0, named=True), "role": role}


def region_markers(
    region: int,
    chrom: str,
    start: int,
    end: int,
    hg19: pl.DataFrame,
    port: pl.DataFrame,
    ev: Evidence,
) -> list[dict]:
    """Rows of `markers.tsv` for one region: both pipelines side by side by position."""
    h = {r["pos38"]: r for r in pick_markers(hg19, start, end).iter_rows(named=True)}
    p = {r["pos38"]: r for r in pick_markers(port, start, end).iter_rows(named=True)}
    rows = []
    for pos in sorted(h.keys() | p.keys()):
        hr, pr = h.get(pos), p.get(pos)
        if hr is None and pr is not None:
            hr = find_marker(hg19, pos, pr["role"])
        elif pr is None and hr is not None:
            pr = find_marker(port, pos, hr["role"])
        if hr is not None and pr is not None and not same_marker(hr, chrom, pos, ev):
            rows.append(marker_row(region, chrom, pos, hr, None, ev))
            rows.append(marker_row(region, chrom, pos, None, pr, ev))
        else:
            rows.append(marker_row(region, chrom, pos, hr, pr, ev))
    return rows


def same_marker(hg19_row: dict, chrom: str, pos: int, ev: Evidence) -> bool:
    """True when the VCF row at the site, which the port's genotype came from, is r997's."""
    return ev.rs_at.get((chrom, pos)) == hg19_row["marker"]


def fate_of_hg19_marker(hr: dict, chrom: str, pos: int, ev: Evidence) -> str:
    """The fate in the port of an r997 marker that the port did not select."""
    if ev.rs_at.get((chrom, pos), hr["marker"]) != hr["marker"]:
        return "not_in_annotation"
    return fate_in_port((chrom, pos), ev)


def marker_row(
    region: int,
    chrom: str,
    pos: int,
    hr: dict | None,
    pr: dict | None,
    ev: Evidence,
) -> dict:
    """One row of `markers.tsv`; a pair is turned to the port's allele order."""
    if hr is not None and pr is not None:
        hr = to_port_order(hr, pr["allele1"])
    roles = [r["role"] for r in (hr, pr) if r is not None]
    return {
        "region": region,
        "chrom": chrom,
        "pos38": pos,
        "role": "inside" if "inside" in roles else roles[0],
        "marker_hg19": hr["marker"] if hr else None,
        "marker_grch38": pr["marker"] if pr else None,
        "cm_hg19": hr["cm"] if hr else None,
        "cm_grch38": pr["cm"] if pr else None,
        "freq1_hg19": hr["freq1"] if hr else None,
        "freq1_grch38": pr["freq1"] if pr else None,
        "gt_hg19": hr["gt"] if hr else None,
        "gt_grch38": pr["gt"] if pr else None,
        "fate_in_hg19": "selected" if hr else fate_in_hg19((chrom, pos), ev),
        "fate_in_grch38": (
            "selected" if pr else fate_of_hg19_marker(hr, chrom, pos, ev)
        ),
    }


# Cause


def near_genotypes(rows: list[dict], index: int, column: str) -> list[str]:
    """Genotypes in `column` of every other row within `NEAR_BP` of row `index`."""
    pos = rows[index]["pos38"]
    return [
        r[column]
        for i, r in enumerate(rows)
        if i != index and r[column] and abs(r["pos38"] - pos) <= NEAR_BP
    ]


def one_sided_markers(rows: list[dict]) -> tuple[list[dict], list[dict]]:
    """Inside markers of one pipeline that the other pipeline lacks, as (one side, gap).

    `rows` are in position order. A marker with a call is on one side when markers of
    the other pipeline lie within `NEAR_BP` and none shows its pattern, and in a gap
    when none lies that close.
    """
    one_side, gap = [], []
    for index, r in enumerate(rows):
        if r["role"] != "inside" or (r["marker_hg19"] and r["marker_grch38"]):
            continue
        own, other = "gt_hg19", "gt_grch38"
        if r["marker_hg19"] is None:
            own, other = other, own
        if not has_call(r[own]):
            continue
        near = near_genotypes(rows, index, other)
        if not near:
            gap.append(r)
        elif not any(has_pattern(r[own], gt) for gt in near):
            one_side.append(r)
    return one_side, gap


def describe_one_sided(found: list[dict], gap: bool = False) -> str:
    """The detail text of a region whose cause is marker_one_side or marker_gap."""
    r = found[0]
    if r["marker_grch38"] is None:
        text = (
            f"{r['marker_hg19']} at {r['pos38']} ({r['gt_hg19']}) selected only by "
            f"r997; in the other pipeline: {r['fate_in_grch38']}"
        )
    else:
        text = (
            f"{r['marker_grch38']} at {r['pos38']} ({r['gt_grch38']}) selected only "
            f"by the port; in the other pipeline: {r['fate_in_hg19']}"
        )
    if gap:
        text += "; no marker of the other pipeline within 500 kb"
    if len(found) == 1:
        return text
    by_r997 = sum(r["marker_grch38"] is None for r in found)
    return f"{text}; {len(found)} such markers, {by_r997} of them only in r997"


def classify_region(rows: list[dict]) -> tuple[str, str]:
    """The cause of one region and a sentence of detail, by the rules in the docstring."""
    one_side, gap = one_sided_markers(rows)
    if one_side:
        return "marker_one_side", describe_one_sided(one_side)
    if gap:
        return "marker_gap", describe_one_sided(gap, gap=True)
    inside = [r for r in rows if r["role"] == "inside"]
    both = [r for r in inside if r["marker_hg19"] and r["marker_grch38"]]
    if not both:
        return "unexplained", "no marker selected by both pipelines"
    differ = [r for r in both if r["gt_hg19"] != r["gt_grch38"]]
    if differ:
        return (
            "unexplained",
            f"{differ[0]['marker_grch38']} has different genotypes in the two pipelines",
        )
    far = [r for r in both if abs(r["freq1_hg19"] - r["freq1_grch38"]) > FREQ_DIFF]
    if far:
        r = far[0]
        return (
            "frequency",
            (
                f"{r['marker_grch38']}: allele 1 frequency {r['freq1_hg19']} (r997) "
                f"against {r['freq1_grch38']} (port)"
            ),
        )
    for a, b in pairwise(both):
        gap_h = b["cm_hg19"] - a["cm_hg19"]
        gap_p = b["cm_grch38"] - a["cm_grch38"]
        if abs(gap_h - gap_p) > CM_DIFF:
            return (
                "map",
                (
                    f"{a['pos38']} to {b['pos38']}: {gap_h:.3f} cM (r997) against "
                    f"{gap_p:.3f} cM (port)"
                ),
            )
    return "unexplained", "shared markers agree in genotype, frequency and spacing"


# Output


def classify_regions(
    regions: pl.DataFrame,
    top: int | None,
    family_dir: Path,
    family: str,
    lifted: pl.DataFrame,
) -> tuple[list[dict], list[dict]]:
    """Give the `top` highest regions (all when None) a cause; return regions and marker rows."""
    ev = read_evidence(family_dir, family)
    perl_merlin = family_dir / "perl" / "out_merlin"
    port_merlin = family_dir / "port" / "merlin"
    cache: dict[str, tuple[pl.DataFrame, pl.DataFrame]] = {}
    described, marker_rows = [], []
    for rank, r in enumerate(regions.iter_rows(named=True), start=1):
        cause, detail = "not_examined", ""
        if top is None or rank <= top:
            chrom = r["chrom"]
            if chrom not in cache:
                cache[chrom] = (
                    selected_hg19(perl_merlin, chrom, lifted),
                    selected_port(port_merlin, chrom),
                )
            rows = region_markers(rank, chrom, r["start"], r["end"], *cache[chrom], ev)
            cause, detail = classify_region(rows)
            marker_rows += rows
        described.append({"rank": rank, **r, "cause": cause, "detail": detail})
    return described, marker_rows


def region_frames(
    described: list[dict], marker_rows: list[dict]
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """The tables of `regions.tsv` and `markers.tsv`."""
    if described:
        regions = pl.DataFrame(
            described, schema_overrides={"detail": pl.String}
        ).select(REGION_COLUMNS)
    else:
        regions = pl.DataFrame(schema={c: pl.String for c in REGION_COLUMNS})
    markers = pl.DataFrame(marker_rows, schema=marker_schema()).select(MARKER_COLUMNS)
    return regions, markers


def marker_schema() -> dict[str, type[pl.DataType]]:
    """Types of `markers.tsv`, so that an empty or all-null column keeps its type."""
    text = {"chrom", "role", "marker_hg19", "marker_grch38", "gt_hg19", "gt_grch38"}
    text |= {"fate_in_hg19", "fate_in_grch38"}
    return {c: pl.String if c in text else pl.Float64 for c in MARKER_COLUMNS} | {
        "region": pl.Int64,
        "pos38": pl.Int64,
    }


def shared_genotype_counts(markers: pl.DataFrame) -> tuple[int, int]:
    """Distinct markers that both pipelines selected, and how many differ in genotype.

    Markers are distinct by chromosome and position; the rows of different regions can
    repeat a marker. The genotypes are those after the turn to the port's allele order.
    """
    both = markers.filter(
        pl.col("marker_hg19").is_not_null() & pl.col("marker_grch38").is_not_null()
    ).unique(["chrom", "pos38"])
    return both.height, both.filter(pl.col("gt_hg19") != pl.col("gt_grch38")).height


def format_report(
    family: str,
    args: argparse.Namespace,
    points: pl.DataFrame,
    share: float,
    raw_share: float,
    corr: float,
    regions: pl.DataFrame,
    markers: pl.DataFrame,
) -> str:
    """The Markdown summary of one family."""
    n_shared, n_differ = shared_genotype_counts(markers)
    counts = Counter(regions["cause"])
    n_caused = regions.filter(pl.col("cause") != "not_examined").height
    lines = [
        f"## Family {family}: LOD curves outside the peaks",
        "",
        (
            f"Grid {args.grid:,} bp, {points.height:,} points on the autosomes where both "
            f"curves are defined. Each curve has a floor of {args.floor:g}. The curves "
            f"are more than {args.threshold} LOD apart at {share:.1%} of the points "
            f"({raw_share:.1%} without the floor). Pearson correlation {corr:.3f}. "
            f"{regions.height} regions; {n_caused} have a marker table and a cause. "
            f"The table shows the first {min(REPORT_ROWS, regions.height)} by largest "
            "difference times length. "
            f"Both programs selected {n_shared} distinct markers among the listed rows; "
            f"the genotypes differ at {n_differ} of them."
        ),
        "",
        (
            "| rank | chrom | start | end | mean LOD r997 | mean LOD port "
            "| max diff | cause | detail |"
        ),
        "| ---: | --- | ---: | ---: | ---: | ---: | ---: | --- | --- |",
    ]
    for r in regions.head(REPORT_ROWS).iter_rows(named=True):
        lines.append(
            f"| {r['rank']} | {r['chrom']} | {r['start']:,} | {r['end']:,} | "
            f"{r['mean_lod_hg19']:.2f} | {r['mean_lod_grch38']:.2f} | "
            f"{r['max_diff']:.2f} | {r['cause']} | {r['detail']} |"
        )
    lines += ["", "Regions by cause (those with a marker table):", ""]
    lengths = dict(
        regions.group_by("cause").agg(pl.col("length").cast(pl.Int64).sum()).iter_rows()
    )
    lines += [
        f"- {cause}: {counts.get(cause, 0)} regions, {lengths.get(cause, 0) / 1e6:.1f} Mb"
        for cause in CAUSES
    ]
    return "\n".join(lines) + "\n"


def read_lifted(path: Path) -> pl.DataFrame:
    """The lift table of the job; stops when it has no `a38` column."""
    lifted = pl.read_csv(path, separator="\t", infer_schema=False)
    if "a38" not in lifted.columns:
        raise SystemExit(
            f"{path} has no a38 column; run lod_check_smith.sbatch again with MODE=all"
        )
    return lifted


def run(args: argparse.Namespace) -> None:
    """Write `regions.tsv`, `markers.tsv` and `report.md` for one family."""
    fam = args.family_dir
    lifted = read_lifted(fam / "lifted.tsv")
    curve_h = read_curve(fam / "lods_hg19.tsv", lifted)
    curve_p = read_curve(fam / "lods_grch38.tsv", None)
    raw_points = common_grid(curve_h, curve_p, args.grid)
    raw_share, _ = agreement(raw_points, args.threshold)
    points = apply_floor(raw_points, args.floor)
    share, corr = agreement(points, args.threshold)
    regions = find_regions(points, args.threshold, args.grid)
    described, marker_rows = classify_regions(
        regions, args.top, fam, args.family, lifted
    )
    described, markers = region_frames(described, marker_rows)
    args.out.mkdir(parents=True, exist_ok=True)
    described.write_csv(args.out / "regions.tsv", separator="\t")
    markers.write_csv(args.out / "markers.tsv", separator="\t")
    report = format_report(
        args.family, args, points, share, raw_share, corr, described, markers
    )
    (args.out / "report.md").write_text(report)
    print(report)


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--family-dir", type=Path, required=True)
    parser.add_argument("--family", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threshold", type=float, default=0.5)
    parser.add_argument("--floor", type=float, default=-2.0)
    parser.add_argument("--grid", type=int, default=50_000)
    parser.add_argument("--top", type=int, default=None)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    run(parse_args(argv))
    return 0


if __name__ == "__main__":
    sys.exit(main())
