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
    plink-prep selected markers -> sample and record lists for a PLINK 1.9 run
    crosscheck pairs + PLINK `--r2` tables -> agreement table

`plink-prep` and `crosscheck` are optional: PLINK 1.9 computes the same r-squared for
the default setting, and `crosscheck` compares the two.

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
Samples are the members of the population on the list of the 2,504 unrelated samples
(1000G_2504_high_coverage.sequence.index). The null is the r-squared after permuting the
samples of the second marker of each pair once, with a fixed seed. Markers selected for a
single population are also measured in the samples of the larger population that holds
it (`LARGER`).
"""

import argparse
import io
import json
import sys
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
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
UNRELATED_TOTAL = 2504
SAMPLE_NAME_COLUMN = 9
NULL_SEED = 77
"""Seed of the permutation null; each chromosome adds its index."""
LARGER = {
    "CEU": "EUR",
    "GBR": "EUR",
    "TSI": "EUR",
    "IBS": "EUR",
    "FIN": "EUR",
    "CHS": "EAS",
    "YRI": "AFR",
    "MXL": "AMR",
}
"""Population -> the superpopulation whose samples give a second, larger evaluation."""
CHROMOSOMES = [str(i) for i in range(1, 23)] + ["X"]
PAIR_SCHEMA = {
    "chrom": pl.String,
    "pos1": pl.Int64,
    "pos2": pl.Int64,
    "cm1": pl.Float64,
    "cm2": pl.Float64,
    "r2": pl.Float64,
    "r2_null": pl.Float64,
}
SUMMARY_SCHEMA = {
    "chrom": pl.String,
    "n_pairs": pl.Int64,
    "n_undefined": pl.Int64,
    **{
        name: pl.Float64
        for name in ("median", "q90", "q99", "max", "null_median")
        + tuple(
            f"{kind}_gt_{t}" for t in THRESHOLDS for kind in ("share", "null", "excess")
        )
    },
}
PLINK_TOLERANCE = 1e-4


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


@dataclass(frozen=True)
class Selected:
    """Selected markers of every setting and population, and what the annotation held."""

    tables: dict[tuple[str, str], pl.DataFrame]
    """Keyed by (setting, population)."""
    held: list[str]
    missing: list[str]
    annotation_populations: list[str]
    meta: dict[str, str]


def select_all(annotation: Path, pops: Sequence[str]) -> Selected:
    """Select for every setting and every requested population the annotation holds."""
    markers, header = read_run_annotation(annotation)
    held = [p for p in pops if p in header.populations]
    missing = [p for p in pops if p not in header.populations]
    if not held:
        raise SystemExit(
            f"{annotation}: none of the populations {' '.join(pops)} is a column of "
            f"the annotation (it holds {' '.join(header.populations)})"
        )
    tables: dict[tuple[str, str], pl.DataFrame] = {}
    for pop in held:
        ordered = sort_markers(candidate_markers(markers, header, pop), None)
        for name, (binsize, min_dist) in SETTINGS.items():
            tables[(name, pop)] = select_for_setting(ordered, pop, binsize, min_dist)
    return Selected(tables, held, missing, list(header.populations), header.meta)


def union_sites(selected: Selected) -> pl.DataFrame:
    """Every site selected in any setting or population, in chromosome and position order."""
    return (
        pl.concat([t.select("chrom", "pos") for t in selected.tables.values()])
        .unique()
        .sort(
            pl.col("chrom").replace_strict(
                {c: i for i, c in enumerate(CHROMOSOMES)}, default=99
            ),
            "pos",
        )
    )


def write_selected_tables(selected: Selected, out_dir: Path) -> None:
    """Write `<setting>/<pop>.tsv` for every table."""
    for (name, pop), table in selected.tables.items():
        target = out_dir / name
        target.mkdir(parents=True, exist_ok=True)
        table.write_csv(target / f"{pop}.tsv", separator="\t")
        print(f"{name} {pop}: {table.height} selected", file=sys.stderr)


def write_selection_lists(selected: Selected, out_dir: Path) -> None:
    """Write the union sites, the held populations and `build.json`."""
    union_sites(selected).write_csv(out_dir / "sites.tsv", separator="\t")
    (out_dir / "populations.txt").write_text("".join(f"{p}\n" for p in selected.held))
    (out_dir / "build.json").write_text(
        json.dumps(
            {
                "annotation_populations": selected.annotation_populations,
                "missing": selected.missing,
                "meta": selected.meta,
            }
        )
    )


def write_selection(
    annotation: Path, pops: Sequence[str], out_dir: Path
) -> dict[str, list[str]]:
    """Select, then write the tables and lists; returns the populations held and missing."""
    selected = select_all(annotation, pops)
    write_selected_tables(selected, out_dir)
    write_selection_lists(selected, out_dir)
    return {"held": selected.held, "missing": selected.missing}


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


def read_unrelated_list(path: Path) -> set[str]:
    """Sample names of the 2,504 unrelated samples, from the 30x sequence index.

    The file is `1000G_2504_high_coverage.sequence.index`; `SAMPLE_NAME` is its tenth
    tab-separated column and a sample can appear on more than one line. Three names in
    the public file end with a space, so each name is stripped.
    """
    names = set()
    for line in path.read_text().splitlines():
        fields = line.split("\t")
        if not line.startswith("#") and len(fields) > SAMPLE_NAME_COLUMN:
            names.add(fields[SAMPLE_NAME_COLUMN].strip())
    return names


def unrelated_samples(
    table: pl.DataFrame,
    population: str,
    unrelated: set[str],
    females_only: bool = False,
) -> list[str]:
    """Samples of a population or superpopulation that are in the unrelated list."""
    keep = ((pl.col("pop") == population) | (pl.col("superpop") == population)) & (
        pl.col("sample").is_in(sorted(unrelated))
    )
    if females_only:
        keep &= pl.col("sex") == "2"
    return table.filter(keep)["sample"].to_list()


def check_unrelated_total(table: pl.DataFrame, unrelated: set[str]) -> int:
    """The number of listed samples in the table; stop unless it is 2,504."""
    found = table.filter(pl.col("sample").is_in(sorted(unrelated))).height
    if found != UNRELATED_TOTAL or len(unrelated) != UNRELATED_TOTAL:
        raise SystemExit(
            f"expected {UNRELATED_TOTAL} unrelated samples, the list has "
            f"{len(unrelated)} and {found} are in the sample table"
        )
    return found


# --- r-squared ----------------------------------------------------------------------


def pairwise_r2(first: np.ndarray, second: np.ndarray) -> np.ndarray:
    """Squared correlation of each row of `first` with the same row of `second`.

    Both are sites by samples, NaN where a call is missing; only samples called in
    both rows count. NaN where fewer than `MIN_SAMPLES` samples are called in both or
    either row does not vary among them.
    """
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


def adjacent_r2(dosage: np.ndarray) -> np.ndarray:
    """Squared correlation between each row and the next, over samples called in both.

    `dosage` is sites by samples, NaN where a call is missing. The result has one value
    per adjacent pair.
    """
    return pairwise_r2(dosage[:-1], dosage[1:])


def null_r2(dosage: np.ndarray, seed: int) -> np.ndarray:
    """R-squared of each adjacent pair after permuting the samples of the second marker.

    One permutation per pair, drawn from a generator with the given seed. This is what
    independent markers give at this sample count, with the same calls and missing
    values.
    """
    rng = np.random.default_rng(seed)
    return pairwise_r2(dosage[:-1], rng.permuted(dosage[1:], axis=1))


def pair_table(
    selected: pl.DataFrame, dosage: np.ndarray, seed: int = NULL_SEED
) -> pl.DataFrame:
    """Adjacent pairs of one chromosome's markers with observed and null r-squared.

    `selected` has `chrom`, `pos` and `cm` in map order, one row per row of `dosage`.
    """
    return pl.DataFrame(
        {
            "chrom": selected["chrom"][:-1],
            "pos1": selected["pos"][:-1],
            "pos2": selected["pos"][1:],
            "cm1": selected["cm"][:-1],
            "cm2": selected["cm"][1:],
            "r2": adjacent_r2(dosage),
            "r2_null": null_r2(dosage, seed),
        },
        schema=PAIR_SCHEMA,
    )


def read_dosages(
    path: str, samples: Sequence[str], keys: set[tuple[int, str, str]]
) -> dict[tuple[int, str, str], np.ndarray]:
    """ALT dosages (NaN if missing) of the wanted (pos, ref, alt) records.

    Only biallelic records are used. Samples are in the order given, and may be any
    subset of the file's samples.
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


def empty_pairs() -> pl.DataFrame:
    """A pair table with no rows."""
    return pl.DataFrame(schema=PAIR_SCHEMA)


def chromosome_pairs(
    selected: pl.DataFrame,
    dosages: dict[tuple[int, str, str], np.ndarray],
    seed: int = NULL_SEED,
) -> tuple[pl.DataFrame, int]:
    """Adjacent pairs of one chromosome's selected markers, and how many were not found.

    A selected marker missing from the genotypes keeps its place as a row of NaN, so
    its two pairs are undefined and its neighbours are not paired with each other.
    """
    keys = list(zip(selected["pos"], selected["ref"], selected["alt"], strict=True))
    found = [dosages[k] for k in keys if k in dosages]
    missing = selected.height - len(found)
    if selected.height < 2:
        return empty_pairs(), missing
    width = len(found[0]) if found else 1
    gap = np.full(width, np.nan)
    matrix = np.stack([dosages.get(k, gap) for k in keys])
    return pair_table(selected, matrix, seed), missing


def measure_population(
    selected: dict[str, pl.DataFrame],
    genotypes: str,
    table: pl.DataFrame,
    unrelated: set[str],
    eval_pop: str,
) -> tuple[dict[str, pl.DataFrame], pl.DataFrame]:
    """Pairs and coverage of every setting, measured in the samples of `eval_pop`.

    `selected` maps a setting name to its selected markers; `genotypes` is a path
    template with `{chrom}`. The null uses the seed `NULL_SEED` plus the chromosome's
    index, so a rerun gives the same numbers.
    """
    pairs: dict[str, list[pl.DataFrame]] = {name: [] for name in selected}
    coverage: list[dict[str, object]] = []
    for index, chrom in enumerate(CHROMOSOMES):
        samples = unrelated_samples(
            table, eval_pop, unrelated, females_only=chrom == "X"
        )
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
            result, missing = chromosome_pairs(part, dosages, NULL_SEED + index)
            pairs[name].append(result)
            coverage.append(
                {
                    "setting": name,
                    "eval_pop": eval_pop,
                    "chrom": chrom,
                    "n_samples": len(samples),
                    "n_selected": part.height,
                    "n_missing": missing,
                }
            )
    return (
        {n: pl.concat(p) if p else empty_pairs() for n, p in pairs.items()},
        pl.DataFrame(coverage),
    )


# --- summaries ----------------------------------------------------------------------


def chrom_rank() -> pl.Expr:
    """Sort key putting chromosomes 1 to 22, X, then `all`."""
    order = {c: i for i, c in enumerate([*CHROMOSOMES, "all"])}
    return pl.col("chrom").replace_strict(order, default=99)


def share_above(values: pl.Series, threshold: float) -> float | None:
    """Share of the defined values above a threshold; None when none is defined."""
    defined = values.drop_nans().drop_nulls()
    return float((defined > threshold).sum() / defined.len()) if defined.len() else None


def summary_row(pairs: pl.DataFrame) -> dict[str, float | int | None]:
    """Counts, quantiles, shares above each threshold, the null shares and the excess."""
    r2 = pairs["r2"].drop_nans().drop_nulls()
    n = r2.len()
    row: dict[str, float | int | None] = {
        "n_pairs": pairs.height,
        "n_undefined": pairs.height - n,
        "median": r2.median() if n else None,
        "q90": r2.quantile(0.9) if n else None,
        "q99": r2.quantile(0.99) if n else None,
        "max": r2.max() if n else None,
        "null_median": pairs["r2_null"].drop_nans().drop_nulls().median()
        if pairs["r2_null"].drop_nans().drop_nulls().len()
        else None,
    }
    for t in THRESHOLDS:
        observed = share_above(pairs["r2"], t)
        null = share_above(pairs["r2_null"], t)
        row[f"share_gt_{t}"] = observed
        row[f"null_gt_{t}"] = null
        row[f"excess_gt_{t}"] = (
            None if observed is None or null is None else observed - null
        )
    return row


def summarise_pairs(pairs: pl.DataFrame) -> pl.DataFrame:
    """Per chromosome and overall summary of one population and setting."""
    rows = [
        {"chrom": chrom, **summary_row(pairs.filter(pl.col("chrom") == chrom))}
        for chrom in CHROMOSOMES
        if (pairs["chrom"] == chrom).any()
    ]
    rows.append({"chrom": "all", **summary_row(pairs)})
    return pl.DataFrame(rows, schema=SUMMARY_SCHEMA).sort(chrom_rank())


def defined(column: str) -> pl.Expr:
    """True where a column holds a number: neither null nor NaN."""
    return pl.col(column).is_not_null() & pl.col(column).is_not_nan()


def worst_pairs(pairs: pl.DataFrame, n: int = 10) -> pl.DataFrame:
    """The `n` pairs with the highest defined r-squared."""
    return pairs.filter(defined("r2")).sort("r2", descending=True).head(n)


def worst_runs(
    pairs: pl.DataFrame, threshold: float = CRITERION_THRESHOLD, n: int = 10
) -> pl.DataFrame:
    """Runs of at least two consecutive pairs above `threshold`, longest first.

    Positions are the first and last marker of the run, in bp and cM.
    """
    flagged = pairs.with_columns(
        (defined("r2") & (pl.col("r2") > threshold)).alias("hot")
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
    """One row per setting, population and evaluation population.

    `verdict` is PASS when the observed share of defined adjacent pairs with r-squared
    above 0.1 is under 1 percent (the issue's criterion). `verdict_excess` applies the
    same bar to the observed share minus the share that permuted markers give.
    """
    key = f"share_gt_{CRITERION_THRESHOLD}"
    null = f"null_gt_{CRITERION_THRESHOLD}"
    excess = f"excess_gt_{CRITERION_THRESHOLD}"

    def grade(column: str) -> pl.Expr:
        return (
            pl.when(pl.col(column) < CRITERION_SHARE)
            .then(pl.lit("PASS"))
            .otherwise(pl.lit("FAIL"))
        )

    return (
        summary.filter(pl.col("chrom") == "all")
        .select("setting", "pop", "eval_pop", "n_samples", "n_pairs", key, null, excess)
        .with_columns(
            grade(key).alias("verdict"), grade(excess).alias("verdict_excess")
        )
    )


# --- files and commands -------------------------------------------------------------


def read_pairs(path: Path) -> pl.DataFrame:
    """A pair table written by `r2`."""
    return pl.read_csv(path, separator="\t", schema_overrides=PAIR_SCHEMA)


def pairs_file_names(path: Path) -> tuple[str, str, str]:
    """Setting, population and evaluation population of a pair file's name.

    `<setting>/<pop>.pairs.tsv` is measured in the population's own samples;
    `<setting>/<pop>.in_<EVAL>.pairs.tsv` in the samples of EVAL.
    """
    pop, _, evaluated = path.name.removesuffix(".pairs.tsv").partition(".in_")
    return path.parent.name, pop, evaluated or pop


def add_sample_counts(summary: pl.DataFrame, coverage: pl.DataFrame) -> pl.DataFrame:
    """Add `n_samples`: per chromosome from the coverage table, `all` as chromosome 1."""
    counts = coverage.select("pop", "eval_pop", "chrom", "n_samples").unique()
    keyed = summary.with_columns(
        pl.when(pl.col("chrom") == "all")
        .then(pl.lit("1"))
        .otherwise(pl.col("chrom"))
        .alias("count_chrom")
    )
    return keyed.join(
        counts.rename({"chrom": "count_chrom"}),
        on=["pop", "eval_pop", "count_chrom"],
        how="left",
    ).drop("count_chrom")


def cmd_select(args: argparse.Namespace) -> None:
    pops = args.pops.split(",") if args.pops else list(POPULATIONS)
    result = write_selection(Path(args.annotation), pops, Path(args.out))
    print(f"populations held: {' '.join(result['held'])}")
    print(f"populations missing: {' '.join(result['missing']) or 'none'}")


def cmd_samples(args: argparse.Namespace) -> None:
    table = read_sample_table(Path(args.table))
    unrelated = read_unrelated_list(Path(args.unrelated))
    total = check_unrelated_total(table, unrelated)
    pops = args.pops.split(",")
    counts = {p: len(unrelated_samples(table, p, unrelated)) for p in pops}
    ids = sorted({s for p in pops for s in unrelated_samples(table, p, unrelated)})
    Path(args.out).write_text("".join(f"{s}\n" for s in ids))
    pl.DataFrame({"pop": list(counts), "n_unrelated": list(counts.values())}).write_csv(
        Path(args.out).with_name("sample_counts.tsv"), separator="\t"
    )
    print(f"{total} unrelated samples in the list; {len(ids)} in the populations")
    for pop, n in counts.items():
        print(f"{pop}: {n}")


def read_selected(selected_dir: Path, pop: str) -> dict[str, pl.DataFrame]:
    """The selected markers of every setting for one population."""
    return {
        d.name: pl.read_csv(
            d / f"{pop}.tsv", separator="\t", schema_overrides={"chrom": pl.String}
        )
        for d in sorted(selected_dir.iterdir())
        if (d / f"{pop}.tsv").exists()
    }


def held_populations(selected_dir: Path) -> list[str] | None:
    """The populations `select` wrote, or None when the list is not there."""
    listing = selected_dir / "populations.txt"
    return listing.read_text().split() if listing.exists() else None


def evaluation_populations(pop: str, held: Sequence[str] | None) -> list[str]:
    """`pop` and, when its samples were extracted, the larger population that holds it."""
    larger = LARGER.get(pop)
    if larger is None:
        return [pop]
    if held is not None and larger not in held:
        print(f"{pop}: no larger-sample evaluation, {larger} is not in populations.txt")
        return [pop]
    return [pop, larger]


def cmd_r2(args: argparse.Namespace) -> None:
    table = read_sample_table(Path(args.samples))
    unrelated = read_unrelated_list(Path(args.unrelated))
    check_unrelated_total(table, unrelated)
    selected = read_selected(Path(args.selected_dir), args.pop)
    out = Path(args.out)
    coverage = []
    evaluations = evaluation_populations(
        args.pop, held_populations(Path(args.selected_dir))
    )
    for evaluated in evaluations:
        pairs, cover = measure_population(
            selected, args.genotypes, table, unrelated, evaluated
        )
        suffix = "" if evaluated == args.pop else f".in_{evaluated}"
        for name, frame in pairs.items():
            (out / name).mkdir(parents=True, exist_ok=True)
            frame.write_csv(
                out / name / f"{args.pop}{suffix}.pairs.tsv", separator="\t"
            )
        coverage.append(cover.with_columns(pop=pl.lit(args.pop)))
    pl.concat(coverage).write_csv(out / f"{args.pop}.coverage.tsv", separator="\t")


def tagged(frame: pl.DataFrame, setting: str, pop: str, evaluated: str) -> pl.DataFrame:
    """The frame with its setting, population and evaluation population as columns."""
    return frame.with_columns(
        setting=pl.lit(setting), pop=pl.lit(pop), eval_pop=pl.lit(evaluated)
    )


def cmd_summarise(args: argparse.Namespace) -> None:
    root = Path(args.pairs_dir)
    coverage = pl.concat(
        [
            pl.read_csv(p, separator="\t", schema_overrides={"chrom": pl.String})
            for p in sorted(root.glob("*.coverage.tsv"))
        ]
    )
    summaries, pair_tops, run_tops = [], [], []
    for path in sorted(root.glob("*/*.pairs.tsv")):
        tag = pairs_file_names(path)
        pairs = read_pairs(path)
        summaries.append(tagged(summarise_pairs(pairs), *tag))
        pair_tops.append(tagged(worst_pairs(pairs), *tag))
        run_tops.append(tagged(worst_runs(pairs), *tag))
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "crosscheck.tsv").unlink(missing_ok=True)
    first = ["setting", "pop", "eval_pop"]
    summary = add_sample_counts(
        pl.concat(summaries, how="vertical_relaxed"), coverage
    ).select(*first, "n_samples", pl.exclude(*first, "n_samples"))
    summary.write_csv(out / "summary.tsv", separator="\t")
    pl.concat(pair_tops, how="vertical_relaxed").write_csv(
        out / "worst_pairs.tsv", separator="\t"
    )
    pl.concat(run_tops, how="vertical_relaxed").write_csv(
        out / "worst_runs.tsv", separator="\t"
    )
    coverage.write_csv(out / "coverage.tsv", separator="\t")
    verdict(summary).write_csv(out / "verdict.tsv", separator="\t")
    (out / "null_seed.txt").write_text(
        f"{NULL_SEED} plus the index of the chromosome (0 for chromosome 1, 22 for X)\n"
    )


def format_cell(value: object, column: str) -> str:
    """One table cell: cM with two decimals, bp as an integer, other floats to 3 digits."""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return ""
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        if column.endswith("_cm"):
            return f"{value:.2f}"
        if column.endswith("_bp"):
            return str(int(value))
        if isinstance(value, float):
            return f"{value:.3g}"
    return str(value)


def markdown_table(frame: pl.DataFrame) -> str:
    """A GitHub Markdown table of a frame (see `format_cell` for the number formats)."""
    head = "| " + " | ".join(frame.columns) + " |\n"
    rule = "|" + " --- |" * len(frame.columns) + "\n"
    body = "".join(
        "| "
        + " | ".join(format_cell(v, c) for v, c in zip(row, frame.columns, strict=True))
        + " |\n"
        for row in frame.iter_rows()
    )
    return head + rule + body


COLUMN_NOTES = (
    "Each row is one population, with the markers that `linkdatagen run` selects for "
    "it. `n_samples` is the number of unrelated samples used (females only on X), "
    "`n_pairs` the number of adjacent pairs and `n_undefined` how many of them have no "
    "r-squared (a marker that does not vary, too few shared calls, or a marker missing "
    "from the genotypes). `share_gt_t` is the share of the other pairs with r-squared "
    "above t, "
    "`null_gt_t` is the same share after permuting the samples of the second marker of "
    "each pair once (seed {seed} plus the index of the chromosome, 0 for chromosome 1), and `excess_gt_t` is `share_gt_t` minus `null_gt_t`.\n\n"
    "`verdict` is PASS when `share_gt_0.1` is below 0.01, which is the criterion of the "
    "issue. `verdict_excess` is PASS when `excess_gt_0.1` is below 0.01. "
    "`eval_pop` is the population whose samples the r-squared comes from.\n\n"
)

REPORT_COLUMNS = [
    "pop",
    "eval_pop",
    "n_samples",
    "n_pairs",
    "n_undefined",
    "median",
    "q99",
    "max",
    *[f"{kind}_gt_{t}" for t in THRESHOLDS for kind in ("share", "null", "excess")],
]


def report_table(summary: pl.DataFrame, setting: str, within: bool) -> pl.DataFrame:
    """Overall rows of one setting, measured within the population or in a larger one."""
    same = pl.col("pop") == pl.col("eval_pop")
    rows = summary.filter(
        (pl.col("setting") == setting)
        & (pl.col("chrom") == "all")
        & (same if within else ~same)
    )
    grades = verdict(summary).select(
        "setting", "pop", "eval_pop", "verdict", "verdict_excess"
    )
    return rows.join(grades, on=["setting", "pop", "eval_pop"]).select(
        *REPORT_COLUMNS, "verdict", "verdict_excess"
    )


def report_text(
    summary: pl.DataFrame,
    runs: pl.DataFrame,
    coverage: pl.DataFrame | None,
    crosscheck: pl.DataFrame | None = None,
) -> str:
    """The Markdown report over all populations and settings."""
    out = io.StringIO()
    out.write("# Linkage disequilibrium between adjacent selected markers\n\n")
    out.write(
        "Pass criterion: fewer than 1 percent of adjacent selected pairs have "
        "r-squared above 0.1 in every population tested.\n\n"
    )
    out.write(COLUMN_NOTES.format(seed=NULL_SEED))
    for setting in summary["setting"].unique(maintain_order=True):
        own = report_table(summary, setting, within=True)
        overall = "PASS" if (own["verdict"] == "PASS").all() else "FAIL"
        out.write(f"## Setting {setting}: {overall}\n\n")
        out.write("Measured in the population's own unrelated samples:\n\n")
        out.write(markdown_table(own) + "\n")
        larger = report_table(summary, setting, within=False)
        if larger.height:
            out.write(
                "The same selected markers measured in the unrelated samples of a "
                "larger population:\n\n"
            )
            out.write(markdown_table(larger) + "\n")
        hot = runs.filter(
            (pl.col("setting") == setting) & (pl.col("pop") == pl.col("eval_pop"))
        )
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
        gone = coverage.group_by("setting", "pop", "eval_pop").agg(
            pl.col("n_selected").sum(), pl.col("n_missing").sum()
        )
        out.write("## Selected markers not found in the genotypes\n\n")
        out.write(markdown_table(gone.sort("setting", "pop", "eval_pop")) + "\n")
    if crosscheck is not None:
        out.write("## Cross-check with PLINK 1.9 `--r2`\n\n")
        out.write(
            "Each population's adjacent pairs of the default setting, in its own "
            "samples, were also computed by PLINK and joined on chromosome and the two "
            "positions. `n_both` pairs are in both tables, `n_only_script` and "
            "`n_only_plink` in one. `n_undefined_mismatch` counts pairs in both that "
            "are defined in only one, and `max_abs_diff` is the largest difference "
            "between the two r-squared values of a pair defined in both.\n\n"
        )
        out.write(markdown_table(crosscheck) + "\n")
    return out.getvalue()


def read_summary_file(root: Path, name: str) -> pl.DataFrame:
    """A table that `summarise` wrote."""
    return pl.read_csv(
        root / name, separator="\t", schema_overrides={"chrom": pl.String}
    )


def cmd_report(args: argparse.Namespace) -> None:
    root = Path(args.summary_dir)
    coverage = read_summary_file(root, "coverage.tsv")
    summary = read_summary_file(root, "summary.tsv")
    check = root / "crosscheck.tsv"
    text = report_text(
        summary,
        read_summary_file(root, "worst_runs.tsv"),
        coverage,
        read_summary_file(root, "crosscheck.tsv") if check.exists() else None,
    )
    Path(args.out).write_text(text)
    own = report_table(summary, "default", within=True)
    if (own["verdict"] != "PASS").any():
        sys.exit(1)


# --- cross-check with PLINK ---------------------------------------------------------


def plink_variant_id(chrom: str, pos: int, ref: str, alt: str) -> str:
    """The record ID the PLINK job sets: contig, position and alleles, as the panel."""
    return f"chr{chrom}:{pos}:{ref}:{alt}"


def write_plink_inputs(
    selected: pl.DataFrame,
    table: pl.DataFrame,
    unrelated: set[str],
    pop: str,
    out_dir: Path,
) -> list[str]:
    """Per chromosome, the sample, record-ID and (X) sex files for the PLINK job.

    The records are the selected markers of `selected` (matched on position and
    alleles, as `r2` does) and the samples those of the population, females only on X.
    Returns the chromosomes that have a selected marker.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    chroms = []
    for chrom in CHROMOSOMES:
        part = selected.filter(pl.col("chrom") == chrom)
        if part.is_empty():
            continue
        samples = unrelated_samples(table, pop, unrelated, females_only=chrom == "X")
        ids = (
            plink_variant_id(chrom, p, r, a)
            for p, r, a in zip(part["pos"], part["ref"], part["alt"], strict=True)
        )
        (out_dir / f"chr{chrom}.samples.txt").write_text(
            "".join(f"{s}\n" for s in samples)
        )
        (out_dir / f"chr{chrom}.ids.txt").write_text("".join(f"{i}\n" for i in ids))
        if chrom == "X":
            (out_dir / "chrX.sex.txt").write_text(
                "".join(f"{s} {s} 2\n" for s in samples)
            )
        chroms.append(chrom)
    return chroms


def plink_chrom(code: str) -> str:
    """A chromosome as the pair tables name it: no `chr` prefix, 23 as X."""
    bare = code.removeprefix("chr")
    return "X" if bare in ("23", "X") else bare


def read_plink_ld(path: Path) -> pl.DataFrame:
    """Pairs of a PLINK 1.9 `--r2` table (`.ld`): chrom, pos1, pos2, r2.

    Columns are CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2, padded with spaces. `nan` (or
    `NA`) is an undefined r-squared and becomes NaN. Pairs across chromosomes are
    left out.
    """
    rows = []
    for line in path.read_text().splitlines():
        fields = line.split()
        if len(fields) < 7 or fields[0] == "CHR_A":
            continue
        if plink_chrom(fields[0]) != plink_chrom(fields[3]):
            continue
        value = float("nan") if fields[6].lower() in ("nan", "na") else float(fields[6])
        rows.append((plink_chrom(fields[0]), int(fields[1]), int(fields[4]), value))
    return pl.DataFrame(
        rows,
        schema={
            "chrom": pl.String,
            "pos1": pl.Int64,
            "pos2": pl.Int64,
            "r2": pl.Float64,
        },
        orient="row",
    )


def spans_script_position(script: pl.DataFrame, plink: pl.DataFrame) -> pl.Series:
    """True for each PLINK pair with a position of the script's table strictly between.

    Such a pair joins the neighbours of a selected marker that was missing from the
    genotypes, which the script leaves as a gap.
    """
    flags = np.zeros(plink.height, dtype=bool)
    for chrom in plink["chrom"].unique():
        listed = np.unique(
            script.filter(pl.col("chrom") == chrom)
            .select(pl.concat_list("pos1", "pos2").explode())
            .to_series()
            .to_numpy()
        )
        rows = np.flatnonzero((plink["chrom"] == chrom).to_numpy())
        first = np.searchsorted(listed, plink["pos1"].to_numpy()[rows], side="right")
        last = np.searchsorted(listed, plink["pos2"].to_numpy()[rows], side="left")
        flags[rows] = last > first
    return pl.Series(flags)


def crosscheck_pairs(
    script: pl.DataFrame, plink: pl.DataFrame, tolerance: float = PLINK_TOLERANCE
) -> dict[str, float | int | None]:
    """Compare the script's r-squared with PLINK's, joining on chromosome and positions.

    A pair is undefined when its r-squared is null or NaN. `n_missing_defined` counts
    defined pairs that the other table does not list at all; `n_undefined_mismatch`
    counts pairs in both tables that are defined in only one. PLINK pairs that span a
    position of the script's table are left out of the comparison and counted in
    `n_plink_spanning`.
    """
    keys = ["chrom", "pos1", "pos2"]
    spanning = spans_script_position(script, plink)
    plink = plink.filter(~spanning)
    left = script.select(
        *keys, pl.col("r2").alias("r2_script"), pl.lit(True).alias("in_s")
    )
    right = plink.select(
        *keys, pl.col("r2").alias("r2_plink"), pl.lit(True).alias("in_p")
    )
    both = left.join(right, on=keys, how="full", coalesce=True).with_columns(
        pl.col("in_s").fill_null(False),
        pl.col("in_p").fill_null(False),
    )
    both = both.with_columns(
        defined("r2_script").alias("s_def"), defined("r2_plink").alias("p_def")
    )
    joined = both.filter(pl.col("in_s") & pl.col("in_p"))
    diff = joined.filter(pl.col("s_def") & pl.col("p_def")).select(
        (pl.col("r2_script") - pl.col("r2_plink")).abs().alias("d")
    )["d"]
    return {
        "n_plink_spanning": int(spanning.sum()),
        "n_both": joined.height,
        "n_only_script": both.filter(pl.col("in_s") & ~pl.col("in_p")).height,
        "n_only_plink": both.filter(pl.col("in_p") & ~pl.col("in_s")).height,
        "n_undefined_mismatch": joined.filter(
            pl.col("s_def") != pl.col("p_def")
        ).height,
        "n_missing_defined": both.filter(
            (pl.col("in_s") & ~pl.col("in_p") & pl.col("s_def"))
            | (pl.col("in_p") & ~pl.col("in_s") & pl.col("p_def"))
        ).height,
        "max_abs_diff": float(diff.max()) if diff.len() else None,
        "n_over_tolerance": int((diff > tolerance).sum()) if diff.len() else 0,
        "share_gt_0.1_script": share_above(
            both.filter(pl.col("in_s"))["r2_script"], 0.1
        ),
        "share_gt_0.1_plink": share_above(both.filter(pl.col("in_p"))["r2_plink"], 0.1),
    }


def crosscheck_failed(row: dict[str, float | int | None]) -> bool:
    """True when any pair differs beyond the tolerance or a defined value is missing."""
    return bool(
        row["n_over_tolerance"]
        or row["n_missing_defined"]
        or row["n_undefined_mismatch"]
    )


def cmd_plink_prep(args: argparse.Namespace) -> None:
    table = read_sample_table(Path(args.samples))
    unrelated = read_unrelated_list(Path(args.unrelated))
    check_unrelated_total(table, unrelated)
    selected = read_selected(Path(args.selected_dir), args.pop)["default"]
    chroms = write_plink_inputs(selected, table, unrelated, args.pop, Path(args.out))
    Path(args.out, "chromosomes.txt").write_text("".join(f"{c}\n" for c in chroms))


def cmd_crosscheck(args: argparse.Namespace) -> None:
    plink_root = Path(args.plink_dir)
    pair_files = sorted((Path(args.pairs_dir) / "default").glob("*.pairs.tsv"))
    own = [f for f in pair_files if ".in_" not in f.name]
    rows = []
    for path in own:
        pop = path.name.removesuffix(".pairs.tsv")
        files = sorted((plink_root / pop).glob("chr*.ld"))
        if not files:
            raise SystemExit(f"{plink_root / pop}: no PLINK .ld files for {pop}")
        plink = pl.concat([read_plink_ld(f) for f in files])
        rows.append({"pop": pop, **crosscheck_pairs(read_pairs(path), plink)})
    if not rows:
        raise SystemExit(f"{args.pairs_dir}/default: no pair files")
    result = pl.DataFrame(rows, infer_schema_length=None).with_columns(
        pl.Series("status", ["FAIL" if crosscheck_failed(r) else "PASS" for r in rows])
    )
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    result.write_csv(args.out, separator="\t")
    if (result["status"] == "FAIL").any():
        sys.exit(1)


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
    p.add_argument("--unrelated", required=True, help="1000G_2504 sequence index")
    p.add_argument("--pops", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_samples)

    p = sub.add_parser("r2", help="r-squared of adjacent pairs for one population")
    p.add_argument("--selected-dir", required=True)
    p.add_argument("--pop", required=True)
    p.add_argument("--genotypes", required=True, help="path template with {chrom}")
    p.add_argument("--samples", required=True, help="1000 Genomes sample table")
    p.add_argument("--unrelated", required=True, help="1000G_2504 sequence index")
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
    p = sub.add_parser("plink-prep", help="sample and record lists for the PLINK job")
    p.add_argument("--selected-dir", required=True)
    p.add_argument("--pop", required=True)
    p.add_argument("--samples", required=True, help="1000 Genomes sample table")
    p.add_argument("--unrelated", required=True, help="1000G_2504 sequence index")
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_plink_prep)

    p = sub.add_parser("crosscheck", help="compare r-squared with PLINK 1.9 --r2")
    p.add_argument("--pairs-dir", required=True)
    p.add_argument("--plink-dir", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_crosscheck)

    return parser


def main(argv: Iterable[str] | None = None) -> None:
    args = build_parser().parse_args(None if argv is None else list(argv))
    args.func(args)


if __name__ == "__main__":
    main()
