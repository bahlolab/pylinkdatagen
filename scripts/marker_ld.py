#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=2", "polars>=1", "cyvcf2>=0.30", "pylinkdatagen"]
#
# [tool.uv.sources]
# pylinkdatagen = { path = "..", editable = true }
# ///
"""Linkage disequilibrium between adjacent markers that `linkdatagen run` selects.

Multipoint linkage assumes that markers are in linkage equilibrium in founders. This
script selects markers from a version-2 annotation exactly as a whole-genome run does
(every annotation marker called), then measures r-squared between each pair of
adjacent selected markers in the unrelated samples of the same 1000 Genomes
population. Subcommands, run in this order:

    select     annotation -> selected markers per population and setting
    samples    sample table -> unrelated sample IDs of the populations
    r2         selected markers + genotypes -> r-squared of each adjacent pair
    summarise  pairs -> per population, setting and chromosome statistics
    report     summary -> one Markdown report

Selection reuses the package: `filter_chromosomes`, `drop_pseudoautosomal`,
`sort_markers` and `select_markers`, the functions that `run_pipeline` calls between
reading the annotation and choosing markers. As in a run, chromosomes other than 1 to
22 and X, markers without a frequency in the population and X markers in the
pseudoautosomal regions are dropped first, and the annotation must be in map order.
A real run also drops markers with no call and Mendel errors, which a whole-genome
run changes little.

R-squared is the squared Pearson correlation of allele dosages (0, 1 or 2 copies of
the ALT allele) over samples called at both markers. A pair needs at least three such
samples and variation at both markers; otherwise its r-squared is undefined (NaN in
the pair table), and the pair is counted as undefined and left out of the shares.
On X only females are used, so that dosages are on the same scale as the autosomes.
Samples are the unrelated members (no parent in the sample table) of the population.
"""

import argparse
import io
import json
import sys
from collections.abc import Iterable, Sequence
from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.io.annotation_v2 import AnnotationHeader, read_annotation_v2
from pylinkdatagen.map_order import require_map_order
from pylinkdatagen.model import Markers
from pylinkdatagen.run.pipeline import drop_pseudoautosomal, filter_chromosomes
from pylinkdatagen.selection import (
    OrderedMarkers,
    default_min_dist,
    select_markers,
    sort_markers,
)

POPULATIONS = [
    "EUR",
    "CEU",
    "GBR",
    "TSI",
    "IBS",
    "FIN",
    "SAS",
    "AFR",
    "EAS",
    "AMR",
    "CHS",
    "MXL",
    "YRI",
]
"""Populations to test, if the annotation has them."""

SETTINGS: dict[str, tuple[float, float | None]] = {
    "default": (0.3, None),
    "binsize0.5": (0.5, None),
    "mindist0.3": (0.3, 0.3),
}
"""Setting name -> (bin size in cM, minimum distance in cM or None for the default)."""

THRESHOLDS = (0.1, 0.2, 0.5)
CRITERION_THRESHOLD = 0.1
CRITERION_SHARE = 0.01
MIN_SAMPLES = 3
ABSENT = {"", "0", ".", "NA", "na"}
CHROMOSOMES = [str(i) for i in range(1, 23)] + ["X"]
PAIR_COLUMNS = ["chrom", "pos1", "pos2", "cm1", "cm2", "r2"]


# --- selection ----------------------------------------------------------------------


def setting_min_dist(binsize: float, min_dist: float | None) -> float:
    """The minimum distance a run uses: the given one, else the package default."""
    return default_min_dist(binsize) if min_dist is None else min_dist


def read_run_annotation(annotation: Path) -> tuple[Markers, AnnotationHeader]:
    """Read the annotation as a run does, with numbers only (no text copies)."""
    return read_annotation_v2(annotation, ())


def candidate_markers(markers: Markers, header: AnnotationHeader, pop: str) -> Markers:
    """The markers a whole-genome run could select from for `pop`."""
    usable = filter_chromosomes(markers, pop, None)
    kept, _ = drop_pseudoautosomal(usable, header.meta.get("build", ""))
    require_map_order(kept.frame, "annotation")
    return kept


def select_for_setting(
    ordered: OrderedMarkers, pop: str, binsize: float, min_dist: float | None
) -> pl.DataFrame:
    """The markers `select_markers` picks, in selection (map) order, as a table."""
    chosen = select_markers(ordered, pop, binsize, setting_min_dist(binsize, min_dist))
    frame = ordered.markers.frame
    keep = frame[chosen.rows].select(
        "chrom",
        pl.col("pos").cast(pl.Int64),
        "id",
        "ref",
        "alt",
        pl.col("cm").cast(pl.Float64),
        pl.col(pop).cast(pl.Float64).alias("freq"),
    )
    return keep


def write_selection(
    annotation: Path, pops: Sequence[str], out_dir: Path
) -> dict[str, list[str]]:
    """Select for every setting and population; write tables, union sites, pop list."""
    markers, header = read_run_annotation(annotation)
    held = [p for p in pops if p in header.populations]
    missing = [p for p in pops if p not in header.populations]
    unions: list[pl.DataFrame] = []
    for pop in held:
        ordered = sort_markers(candidate_markers(markers, header, pop), None)
        for name, (binsize, min_dist) in SETTINGS.items():
            table = select_for_setting(ordered, pop, binsize, min_dist)
            target = out_dir / name
            target.mkdir(parents=True, exist_ok=True)
            table.write_csv(target / f"{pop}.tsv", separator="\t")
            unions.append(table.select("chrom", "pos"))
            print(f"{name} {pop}: {table.height} selected", file=sys.stderr)
    sites = (
        pl.concat(unions)
        .unique()
        .sort(
            pl.col("chrom").replace_strict(
                {c: i for i, c in enumerate(CHROMOSOMES)}, default=99
            ),
            "pos",
        )
    )
    sites.write_csv(out_dir / "sites.tsv", separator="\t")
    (out_dir / "populations.txt").write_text("".join(f"{p}\n" for p in held))
    (out_dir / "build.json").write_text(
        json.dumps(
            {
                "annotation_populations": list(header.populations),
                "missing": missing,
                "meta": header.meta,
            }
        )
    )
    return {"held": held, "missing": missing}


# --- samples ------------------------------------------------------------------------


def read_sample_table(path: Path) -> pl.DataFrame:
    """The 1000 Genomes sample table as sample, father, mother, sex, pop, superpop.

    Columns are positional, as in `20130606_g1k_3202_samples_ped_population.txt`:
    family, sample, father, mother, sex (1 male, 2 female), population, superpopulation.
    """
    rows = [ln.split() for ln in path.read_text().splitlines() if ln.strip()]
    names = ["family", "sample", "father", "mother", "sex", "pop", "superpop"]
    body = [r[:7] for r in rows[1:] if len(r) >= 7]
    return pl.DataFrame(body, schema=names, orient="row")


def unrelated_samples(
    table: pl.DataFrame, population: str, females_only: bool = False
) -> list[str]:
    """Samples of a population or superpopulation with neither parent in the table."""
    keep = (
        ((pl.col("pop") == population) | (pl.col("superpop") == population))
        & pl.col("father").is_in(ABSENT)
        & pl.col("mother").is_in(ABSENT)
    )
    if females_only:
        keep &= pl.col("sex") == "2"
    return table.filter(keep)["sample"].to_list()


# --- r-squared ----------------------------------------------------------------------


def adjacent_r2(dosage: np.ndarray) -> np.ndarray:
    """Squared correlation between each row and the next, over samples called in both.

    `dosage` is sites by samples, NaN where a call is missing. The result has one value
    per adjacent pair; NaN where fewer than `MIN_SAMPLES` samples are called in both or
    either marker does not vary among them.
    """
    first, second = dosage[:-1], dosage[1:]
    ok = ~(np.isnan(first) | np.isnan(second))
    count = ok.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        a = np.where(ok, first, 0.0)
        b = np.where(ok, second, 0.0)
        a = np.where(ok, a - (a.sum(axis=1) / count)[:, None], 0.0)
        b = np.where(ok, b - (b.sum(axis=1) / count)[:, None], 0.0)
        cov, var_a, var_b = (a * b).sum(1), (a * a).sum(1), (b * b).sum(1)
        r2 = cov**2 / (var_a * var_b)
    undefined = (count < MIN_SAMPLES) | (var_a <= 1e-12) | (var_b <= 1e-12)
    return np.where(undefined, np.nan, r2)


def pair_table(selected: pl.DataFrame, dosage: np.ndarray) -> pl.DataFrame:
    """Adjacent pairs of one chromosome's markers with their r-squared.

    `selected` has `chrom`, `pos` and `cm` in map order, one row per row of `dosage`.
    """
    r2 = adjacent_r2(dosage)
    return pl.DataFrame(
        {
            "chrom": selected["chrom"][:-1],
            "pos1": selected["pos"][:-1],
            "pos2": selected["pos"][1:],
            "cm1": selected["cm"][:-1],
            "cm2": selected["cm"][1:],
            "r2": r2,
        },
        schema={
            "chrom": pl.String,
            "pos1": pl.Int64,
            "pos2": pl.Int64,
            "cm1": pl.Float64,
            "cm2": pl.Float64,
            "r2": pl.Float64,
        },
    )


def read_dosages(
    path: str, samples: Sequence[str], keys: set[tuple[int, str, str]]
) -> dict[tuple[int, str, str], np.ndarray]:
    """ALT dosages (NaN if missing) of the wanted (pos, ref, alt) records.

    Only biallelic records are used. Samples are in the order given.
    """
    from cyvcf2 import VCF

    vcf = VCF(path, samples=list(samples))
    if len(vcf.samples) != len(samples):
        raise SystemExit(
            f"{path}: {len(samples)} samples wanted, found {len(vcf.samples)}"
        )
    order = [vcf.samples.index(s) for s in samples]
    found: dict[tuple[int, str, str], np.ndarray] = {}
    for rec in vcf:
        if len(rec.ALT) != 1:
            continue
        key = (rec.POS, rec.REF, rec.ALT[0])
        if key not in keys:
            continue
        gt = rec.genotype.array()[order]
        dose = (gt[:, 0] + gt[:, 1]).astype(float)
        dose[(gt[:, 0] < 0) | (gt[:, 1] < 0)] = np.nan
        found[key] = dose
    return found


def chromosome_pairs(
    selected: pl.DataFrame, dosages: dict[tuple[int, str, str], np.ndarray]
) -> tuple[pl.DataFrame, int]:
    """Pairs of one chromosome's found markers, and how many selected were not found."""
    keys = list(zip(selected["pos"], selected["ref"], selected["alt"], strict=True))
    have = [i for i, k in enumerate(keys) if k in dosages]
    if len(have) < 2:
        return pl.DataFrame(
            schema={c: pl.Float64 for c in PAIR_COLUMNS}
        ), selected.height - len(have)
    kept = selected[have]
    matrix = np.stack([dosages[keys[i]] for i in have])
    return pair_table(kept, matrix), selected.height - len(have)


def measure_population(
    selected: dict[str, pl.DataFrame],
    genotypes: str,
    table: pl.DataFrame,
    pop: str,
) -> tuple[dict[str, pl.DataFrame], pl.DataFrame]:
    """Pairs and coverage of every setting of one population.

    `selected` maps a setting name to its selected markers; `genotypes` is a path
    template with `{chrom}` (a BCF or VCF with an index is not needed).
    """
    pairs = {name: [] for name in selected}
    coverage: list[dict[str, object]] = []
    for chrom in CHROMOSOMES:
        samples = unrelated_samples(table, pop, females_only=chrom == "X")
        parts = {n: t.filter(pl.col("chrom") == chrom) for n, t in selected.items()}
        keys = {
            (p, r, a)
            for t in parts.values()
            for p, r, a in zip(t["pos"], t["ref"], t["alt"], strict=True)
        }
        if not keys:
            continue
        dosages = read_dosages(genotypes.format(chrom=chrom), samples, keys)
        for name, part in parts.items():
            result, missing = chromosome_pairs(part, dosages)
            pairs[name].append(result)
            coverage.append(
                {
                    "setting": name,
                    "pop": pop,
                    "chrom": chrom,
                    "n_samples": len(samples),
                    "n_selected": part.height,
                    "n_missing": missing,
                }
            )
    return (
        {
            n: pl.concat(p)
            if p
            else pl.DataFrame(schema={c: pl.Float64 for c in PAIR_COLUMNS})
            for n, p in pairs.items()
        },
        pl.DataFrame(coverage),
    )


# --- summaries ----------------------------------------------------------------------


def chrom_rank() -> pl.Expr:
    """Sort key putting chromosomes 1 to 22, X, then `all`."""
    order = {c: i for i, c in enumerate([*CHROMOSOMES, "all"])}
    return pl.col("chrom").replace_strict(order, default=99)


def summary_row(pairs: pl.DataFrame) -> dict[str, float | int | None]:
    """Counts, quantiles and shares above each threshold for a set of pairs."""
    r2 = pairs["r2"].drop_nans().drop_nulls()
    n = r2.len()
    row: dict[str, float | int | None] = {
        "n_pairs": pairs.height,
        "n_undefined": pairs.height - n,
        "median": r2.median() if n else None,
        "q90": r2.quantile(0.9) if n else None,
        "q99": r2.quantile(0.99) if n else None,
        "max": r2.max() if n else None,
    }
    for t in THRESHOLDS:
        row[f"share_gt_{t}"] = float((r2 > t).sum() / n) if n else None
    return row


def summarise_pairs(pairs: pl.DataFrame) -> pl.DataFrame:
    """Per chromosome and overall summary of one population and setting."""
    rows = [
        {"chrom": chrom, **summary_row(pairs.filter(pl.col("chrom") == chrom))}
        for chrom in CHROMOSOMES
        if (pairs["chrom"] == chrom).any()
    ]
    rows.append({"chrom": "all", **summary_row(pairs)})
    return pl.DataFrame(rows).sort(chrom_rank())


def worst_pairs(pairs: pl.DataFrame, n: int = 10) -> pl.DataFrame:
    """The `n` pairs with the highest r-squared."""
    return pairs.drop_nulls("r2").sort("r2", descending=True).head(n)


def worst_runs(
    pairs: pl.DataFrame, threshold: float = CRITERION_THRESHOLD, n: int = 10
) -> pl.DataFrame:
    """Runs of at least two consecutive pairs above `threshold`, longest first.

    Positions are the first and last marker of the run, in bp and cM.
    """
    flagged = pairs.with_columns(
        (pl.col("r2") > threshold).fill_null(False).alias("hot")
    ).with_columns(
        (pl.col("hot") != pl.col("hot").shift(1).over("chrom"))
        .fill_null(True)
        .cum_sum()
        .over("chrom")
        .alias("run")
    )
    return (
        flagged.filter(pl.col("hot"))
        .group_by("chrom", "run", maintain_order=True)
        .agg(
            pl.len().alias("n_pairs"),
            pl.col("pos1").first().alias("start_bp"),
            pl.col("pos2").last().alias("end_bp"),
            pl.col("cm1").first().alias("start_cm"),
            pl.col("cm2").last().alias("end_cm"),
            pl.col("r2").max().alias("max_r2"),
        )
        .filter(pl.col("n_pairs") >= 2)
        .drop("run")
        .sort("n_pairs", "max_r2", descending=True)
        .head(n)
    )


def verdict(summary: pl.DataFrame) -> pl.DataFrame:
    """One row per setting and population: share above 0.1 and PASS or FAIL.

    FAIL when the share of defined adjacent pairs with r-squared above 0.1 is 1 percent
    or more.
    """
    key = f"share_gt_{CRITERION_THRESHOLD}"
    return (
        summary.filter(pl.col("chrom") == "all")
        .select("setting", "pop", "n_pairs", key)
        .with_columns(
            pl.when(pl.col(key) < CRITERION_SHARE)
            .then(pl.lit("PASS"))
            .otherwise(pl.lit("FAIL"))
            .alias("verdict")
        )
    )


# --- files and commands -------------------------------------------------------------


def read_pairs(path: Path) -> pl.DataFrame:
    """A pair table written by `r2`."""
    return pl.read_csv(path, separator="\t", schema_overrides={"chrom": pl.String})


def cmd_select(args: argparse.Namespace) -> None:
    pops = args.pops.split(",") if args.pops else list(POPULATIONS)
    result = write_selection(Path(args.annotation), pops, Path(args.out))
    print(f"populations held: {' '.join(result['held'])}")
    print(f"populations missing: {' '.join(result['missing']) or 'none'}")


def cmd_samples(args: argparse.Namespace) -> None:
    table = read_sample_table(Path(args.table))
    ids = sorted({s for p in args.pops.split(",") for s in unrelated_samples(table, p)})
    Path(args.out).write_text("".join(f"{s}\n" for s in ids))
    print(f"{len(ids)} unrelated samples")


def cmd_r2(args: argparse.Namespace) -> None:
    table = read_sample_table(Path(args.samples))
    selected = {
        d.name: pl.read_csv(
            d / f"{args.pop}.tsv", separator="\t", schema_overrides={"chrom": pl.String}
        )
        for d in sorted(Path(args.selected_dir).iterdir())
        if (d / f"{args.pop}.tsv").exists()
    }
    pairs, coverage = measure_population(selected, args.genotypes, table, args.pop)
    out = Path(args.out)
    for name, frame in pairs.items():
        (out / name).mkdir(parents=True, exist_ok=True)
        frame.write_csv(out / name / f"{args.pop}.pairs.tsv", separator="\t")
    coverage.write_csv(out / f"{args.pop}.coverage.tsv", separator="\t")


def cmd_summarise(args: argparse.Namespace) -> None:
    root = Path(args.pairs_dir)
    summaries, pair_tops, run_tops = [], [], []
    for path in sorted(root.glob("*/*.pairs.tsv")):
        name, pop = path.parent.name, path.name.removesuffix(".pairs.tsv")
        pairs = read_pairs(path)
        tag = {"setting": name, "pop": pop}
        summaries.append(
            summarise_pairs(pairs).with_columns(
                **{k: pl.lit(v) for k, v in tag.items()}
            )
        )
        pair_tops.append(
            worst_pairs(pairs).with_columns(**{k: pl.lit(v) for k, v in tag.items()})
        )
        run_tops.append(
            worst_runs(pairs).with_columns(**{k: pl.lit(v) for k, v in tag.items()})
        )
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    summary = pl.concat(summaries).select(
        "setting", "pop", pl.exclude("setting", "pop")
    )
    summary.write_csv(out / "summary.tsv", separator="\t")
    pl.concat(pair_tops).write_csv(out / "worst_pairs.tsv", separator="\t")
    pl.concat(run_tops, how="vertical_relaxed").write_csv(
        out / "worst_runs.tsv", separator="\t"
    )
    coverage = [
        pl.read_csv(p, separator="\t", schema_overrides={"chrom": pl.String})
        for p in sorted(root.glob("*.coverage.tsv"))
    ]
    if coverage:
        pl.concat(coverage).write_csv(out / "coverage.tsv", separator="\t")
    verdict(summary).write_csv(out / "verdict.tsv", separator="\t")


def markdown_table(frame: pl.DataFrame) -> str:
    """A GitHub Markdown table of a frame, floats to three significant digits."""

    def cell(value: object) -> str:
        if isinstance(value, float):
            return "" if np.isnan(value) else f"{value:.3g}"
        return "" if value is None else str(value)

    head = "| " + " | ".join(frame.columns) + " |\n"
    rule = "|" + " --- |" * len(frame.columns) + "\n"
    body = "".join(
        "| " + " | ".join(cell(v) for v in row) + " |\n" for row in frame.iter_rows()
    )
    return head + rule + body


def report_text(
    summary: pl.DataFrame,
    runs: pl.DataFrame,
    coverage: pl.DataFrame | None,
) -> str:
    """The Markdown report over all populations and settings."""
    out = io.StringIO()
    out.write("# Linkage disequilibrium between adjacent selected markers\n\n")
    out.write(
        "Pass criterion: fewer than 1 percent of adjacent selected pairs have "
        "r-squared above 0.1 in every population tested. Pairs with undefined "
        "r-squared are left out of the shares and counted separately.\n\n"
    )
    table = verdict(summary)
    for setting in summary["setting"].unique(maintain_order=True):
        part = table.filter(pl.col("setting") == setting)
        overall = "PASS" if (part["verdict"] == "PASS").all() else "FAIL"
        out.write(f"## Setting {setting}: {overall}\n\n")
        wide = (
            summary.filter((pl.col("setting") == setting) & (pl.col("chrom") == "all"))
            .select(
                "pop",
                "n_pairs",
                "n_undefined",
                "median",
                "q99",
                "max",
                *[f"share_gt_{t}" for t in THRESHOLDS],
            )
            .join(part.select("pop", "verdict"), on="pop")
        )
        out.write(markdown_table(wide) + "\n")
        hot = runs.filter(pl.col("setting") == setting)
        if hot.height:
            out.write(
                "Longest runs of pairs above 0.1 (up to three per population):\n\n"
            )
            top = hot.group_by("pop", maintain_order=True).head(3)
            out.write(
                markdown_table(
                    top.select(
                        "pop",
                        "chrom",
                        "n_pairs",
                        "start_bp",
                        "end_bp",
                        "start_cm",
                        "end_cm",
                        "max_r2",
                    )
                )
                + "\n"
            )
    if coverage is not None:
        gone = coverage.group_by("setting", "pop").agg(
            pl.col("n_selected").sum(), pl.col("n_missing").sum()
        )
        out.write("## Selected markers not found in the genotypes\n\n")
        out.write(markdown_table(gone.sort("setting", "pop")) + "\n")
    return out.getvalue()


def cmd_report(args: argparse.Namespace) -> None:
    root = Path(args.summary_dir)
    read = lambda name: pl.read_csv(
        root / name, separator="\t", schema_overrides={"chrom": pl.String}
    )
    coverage = read("coverage.tsv") if (root / "coverage.tsv").exists() else None
    text = report_text(read("summary.tsv"), read("worst_runs.tsv"), coverage)
    Path(args.out).write_text(text)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("select", help="select markers per population and setting")
    p.add_argument("--annotation", required=True)
    p.add_argument("--pops", help="comma-separated; default the full list")
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_select)

    p = sub.add_parser("samples", help="unrelated sample IDs of the populations")
    p.add_argument("--table", required=True)
    p.add_argument("--pops", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_samples)

    p = sub.add_parser("r2", help="r-squared of adjacent pairs for one population")
    p.add_argument("--selected-dir", required=True)
    p.add_argument("--pop", required=True)
    p.add_argument("--genotypes", required=True, help="path template with {chrom}")
    p.add_argument("--samples", required=True, help="1000 Genomes sample table")
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_r2)

    p = sub.add_parser("summarise", help="statistics and worst regions")
    p.add_argument("--pairs-dir", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_summarise)

    p = sub.add_parser("report", help="Markdown report")
    p.add_argument("--summary-dir", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_report)
    return parser


def main(argv: Iterable[str] | None = None) -> None:
    args = build_parser().parse_args(None if argv is None else list(argv))
    args.func(args)


if __name__ == "__main__":
    main()
