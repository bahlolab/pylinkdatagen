"""Aggregate gene-drop results into rates, a verdict, a TSV and a Markdown report.

Reads the per-unit files that `gene_drop.py run` writes (`*.linkage.tsv` and
`*.fault.tsv`) and the plan, and writes `report.md` and `summary.tsv`. The functions
take and return Polars frames, so they are tested without running anything.

Pass criteria (issue 78), applied to the true model and no planted faults:

- false exclusion (LOD below -2 at the true locus) in under 1 percent of replicates
  of every alternative scenario;
- a genome-wide maximum LOD above 3 in under 5 percent of null replicates of each
  family, for the true and the fully penetrant model;
- every planted sample swap or sex error caught by the relatedness or sex check,
  by the run's own per-sample Mendel counts, or by MERLIN's error check. The three
  routes are reported separately.

Power and null shares count a LOD that exceeds the threshold (strictly above it).
"""

from pathlib import Path

import polars as pl
from scipy.stats import binomtest

EXCLUSION_LOD = -2.0
LOD_THRESHOLDS = (1.5, 3.0)
MAX_FALSE_EXCLUSION = 0.01
MAX_NULL_ABOVE_3 = 0.05
PARAMETRIC = ("parametric_true", "parametric_full")
ANALYSES = (*PARAMETRIC, "npl_pairs")
NUMERIC = ("locus_cm", "lod_at_locus", "max_lod", "max_cm")
COUNTS = ("n_reruns", "n_gt15", "n_gt3")
CHROMOSOMES = 23


def read_linkage(results: Path) -> pl.DataFrame:
    """All per-unit linkage rows, with numbers parsed (`-inf` is kept)."""
    files = sorted(results.glob("**/*.linkage.tsv"))
    if not files:
        return pl.DataFrame()
    frames = [pl.read_csv(f, separator="\t", infer_schema=False) for f in files]
    return pl.concat(frames, how="diagonal").with_columns(
        pl.col(*NUMERIC).cast(pl.Float64, strict=False),
        pl.col(*COUNTS).cast(pl.Int64, strict=False),
        pl.col("rep").cast(pl.Int64),
    )


def read_faults(results: Path) -> pl.DataFrame:
    """All per-replicate fault rows."""
    files = sorted(results.glob("**/*.fault.tsv"))
    if not files:
        return pl.DataFrame()
    frames = [pl.read_csv(f, separator="\t", infer_schema=False) for f in files]
    return pl.concat(frames).with_columns(
        pl.col("rep").cast(pl.Int64),
        pl.col("run_flag").str.to_lowercase() == "true",
        pl.col("mendel_flag").str.to_lowercase() == "true",
        pl.col(
            "relatedness_pairs",
            "sex_flags",
            "merlin_errors",
            "mendel_target",
            "mendel_control",
        ).cast(pl.Int64),
    )


def wilson_upper(events: int, n: int) -> float:
    """Upper end of the 95 percent Wilson interval for a proportion (NaN for n = 0)."""
    if n == 0:
        return float("nan")
    return binomtest(events, n).proportion_ci(method="wilson").high


def with_interval(frame: pl.DataFrame, events: str, n: str, name: str) -> pl.DataFrame:
    """Add `<name>` (events over n) and `<name>_upper` (95 percent Wilson bound)."""
    return frame.with_columns(
        (pl.col(events) / pl.col(n)).alias(name),
        pl.struct(events, n)
        .map_elements(lambda s: wilson_upper(s[events], s[n]), return_dtype=pl.Float64)
        .alias(f"{name}_upper"),
    )


def exclusion_table(rows: pl.DataFrame) -> pl.DataFrame:
    """Per alt scenario and analysis: LOD at the locus, false exclusion and power."""
    alt = rows.filter((pl.col("kind") == "alt") & pl.col("analysis").is_in(ANALYSES))
    if alt.is_empty():
        return pl.DataFrame()
    read = pl.col("lod_at_locus").is_not_null()
    table = alt.group_by("scenario", "family", "analysis", maintain_order=True).agg(
        pl.len().alias("reps"),
        read.sum().alias("read"),
        pl.col("lod_at_locus").median().alias("median_lod"),
        (pl.col("lod_at_locus") < EXCLUSION_LOD).sum().alias("excluded"),
        *(
            (pl.col("lod_at_locus") > t).sum().alias(f"above_{t:g}")
            for t in LOD_THRESHOLDS
        ),
    )
    table = with_interval(table, "excluded", "read", "false_exclusion")
    for t in LOD_THRESHOLDS:
        # Unread replicates count as not reaching the threshold.
        table = with_interval(table, f"above_{t:g}", "reps", f"power_{t:g}")
    # A replicate with no grid point near the locus has no LOD to judge. Those are
    # shown as `unread`, and a scenario with none readable fails instead of passing
    # or failing by NaN.
    return table.with_columns(
        unread=pl.col("reps") - pl.col("read"),
        pass_=pl.when(pl.col("analysis") != "parametric_true")
        .then(None)
        .when(pl.col("read") == 0)
        .then(False)
        .otherwise(pl.col("false_exclusion") < MAX_FALSE_EXCLUSION),
    ).rename({"pass_": "pass"})


def merlin_simulation_table(rows: pl.DataFrame) -> pl.DataFrame:
    """Share of `merlin --simulate` reruns whose maximum LOD passes each threshold."""
    sims = rows.filter(pl.col("analysis").str.starts_with("merlin_sim_"))
    if sims.is_empty():
        return pl.DataFrame()
    table = sims.group_by("scenario", "analysis", maintain_order=True).agg(
        pl.col("n_reruns").sum().alias("reruns"),
        pl.col("n_gt15").sum().alias("above_1.5"),
        pl.col("n_gt3").sum().alias("above_3"),
    )
    return table.with_columns(
        (pl.col("above_1.5") / pl.col("reruns")).alias("share_above_1.5"),
        (pl.col("above_3") / pl.col("reruns")).alias("share_above_3"),
    )


def null_table(rows: pl.DataFrame) -> pl.DataFrame:
    """Genome-wide maximum LOD of each null replicate, then the shares above 3 and 1.5.

    A replicate counts only when all 23 chromosomes are present.
    """
    null = rows.filter((pl.col("kind") == "null") & pl.col("analysis").is_in(ANALYSES))
    if null.is_empty():
        return pl.DataFrame()
    pooled = null.group_by("scenario", "family", "analysis", "rep").agg(
        pl.col("chrom").n_unique().alias("chromosomes"),
        pl.col("max_lod").max().alias("genome_max"),
    )
    complete = pooled.filter(pl.col("chromosomes") == CHROMOSOMES)
    table = pooled.group_by("scenario", "family", "analysis", maintain_order=True).agg(
        pl.len().alias("started"),
        (pl.col("chromosomes") == CHROMOSOMES).sum().alias("reps"),
    )
    shares = complete.group_by("scenario", "analysis").agg(
        pl.col("genome_max").median().alias("median_max"),
        pl.col("genome_max").max().alias("highest"),
        *(
            (pl.col("genome_max") > t).sum().alias(f"above_{t:g}")
            for t in LOD_THRESHOLDS
        ),
    )
    table = table.join(shares, on=["scenario", "analysis"], how="left").with_columns(
        pl.col("above_1.5", "above_3").fill_null(0)
    )
    for t in LOD_THRESHOLDS:
        table = with_interval(table, f"above_{t:g}", "reps", f"share_{t:g}")
    return table.with_columns(
        pass_=pl.when(pl.col("analysis").is_in(PARAMETRIC))
        .then(pl.col("share_3") < MAX_NULL_ABOVE_3)
        .otherwise(None)
    ).rename({"pass_": "pass"})


def fault_table(faults: pl.DataFrame) -> pl.DataFrame:
    """Per fault condition: caught by each route, or by any.

    The routes are the relatedness and sex checks, the run's own Mendel counts (see
    `gene_drop.mendel_outcome`) and MERLIN's error check, reported separately.
    MERLIN sees only the genotypes left after the run removes Mendel-error SNPs. It catches a fault when `--error` flags more unlikely genotypes than in the
    fault-free run of the same replicate. For the `none` condition the run-check
    column is the false-alarm rate.
    """
    if faults.is_empty():
        return pl.DataFrame()
    control = faults.filter(pl.col("condition") == "none").select(
        "scenario", "rep", control_errors=pl.col("merlin_errors")
    )
    joined = faults.join(control, on=["scenario", "rep"], how="left").with_columns(
        merlin_flag=pl.col("merlin_errors") > pl.col("control_errors")
    )
    table = joined.group_by("scenario", "condition", maintain_order=True).agg(
        pl.len().alias("reps"),
        pl.col("run_flag").sum().alias("relatedness_or_sex"),
        pl.col("mendel_flag").sum().alias("mendel"),
        pl.col("merlin_flag").sum().alias("merlin"),
        (pl.col("run_flag") | pl.col("mendel_flag") | pl.col("merlin_flag"))
        .sum()
        .alias("either"),
        pl.col("mendel_target").median().alias("median_mendel_target"),
        pl.col("mendel_control").median().alias("median_mendel_control"),
        pl.col("merlin_errors").median().alias("median_merlin_errors"),
    )
    return table.with_columns(
        pass_=pl.when(pl.col("condition") == "none")
        .then(None)
        .otherwise(pl.col("either") == pl.col("reps"))
    ).rename({"pass_": "pass"})


def completeness(
    plan: pl.DataFrame, rows: pl.DataFrame, faults: pl.DataFrame
) -> pl.DataFrame:
    """Planned and finished units per scenario."""
    done = []
    if not rows.is_empty():
        done.append(rows.select("scenario", "rep", "chrom").unique())
    if not faults.is_empty():
        done.append(
            faults.select("scenario", "rep").unique().with_columns(chrom=pl.lit("all"))
        )
    finished = (
        pl.concat(done).with_columns(done=pl.lit(1))
        if done
        else pl.DataFrame(
            schema={
                "scenario": pl.String,
                "rep": pl.Int64,
                "chrom": pl.String,
                "done": pl.Int32,
            }
        )
    )
    joined = plan.join(finished, on=["scenario", "rep", "chrom"], how="left")
    table = joined.group_by("scenario", maintain_order=True).agg(
        pl.len().alias("planned"), pl.col("done").is_not_null().sum().alias("finished")
    )
    return table.with_columns(complete=pl.col("finished") == pl.col("planned"))


def verdict(*tables: pl.DataFrame) -> bool | None:
    """True when every checked row passes, False on any failure, None with no rows."""
    flags = [
        f
        for t in tables
        if not t.is_empty() and "pass" in t.columns
        for f in t["pass"].to_list()
        if f is not None
    ]
    return all(flags) if flags else None


def overall(outcome: bool | None, complete: bool) -> str:
    """PASS only when every planned unit finished and every criterion passed."""
    if not complete:
        return "INCOMPLETE (FAIL as well)" if outcome is False else "INCOMPLETE"
    return {True: "PASS", False: "FAIL", None: "no checks ran"}[outcome]


def markdown_table(frame: pl.DataFrame, floats: int = 3) -> str:
    """A GitHub Markdown table; floats are rounded and nulls shown as `na`."""
    if frame.is_empty():
        return "No rows.\n"

    def cell(value: object) -> str:
        if value is None:
            return "na"
        if isinstance(value, bool):
            return "PASS" if value else "FAIL"
        if isinstance(value, float):
            return f"{value:.{floats}f}"
        return str(value)

    lines = [
        "| " + " | ".join(frame.columns) + " |",
        "| " + " | ".join("---" for _ in frame.columns) + " |",
        *("| " + " | ".join(cell(v) for v in row) + " |" for row in frame.iter_rows()),
    ]
    return "\n".join(lines) + "\n"


def long_summary(sections: dict[str, pl.DataFrame]) -> pl.DataFrame:
    """Every table as `section, scenario, analysis, metric, value` rows."""
    parts = []
    for name, table in sections.items():
        if table.is_empty():
            continue
        ids = [c for c in ("scenario", "analysis", "condition") if c in table.columns]
        metrics = [
            c
            for c in table.columns
            if c not in ids
            and c != "family"
            and table[c].dtype.is_numeric()
            or c == "pass"
        ]
        long = table.select(
            *ids, *(pl.col(m).cast(pl.Float64) for m in metrics)
        ).unpivot(metrics, index=ids, variable_name="metric", value_name="value")
        parts.append(long.with_columns(section=pl.lit(name)))
    return pl.concat(parts, how="diagonal") if parts else pl.DataFrame()


def report(results: Path, plan_path: Path, out: Path) -> int:
    """Write `report.md` and `summary.tsv`; the exit status is 1 on any failure."""
    rows, faults = read_linkage(results), read_faults(results)
    plan = pl.read_csv(plan_path, separator="\t", schema_overrides={"chrom": pl.String})
    sections = {
        "exclusion": exclusion_table(rows) if not rows.is_empty() else pl.DataFrame(),
        "merlin_simulate": merlin_simulation_table(rows)
        if not rows.is_empty()
        else pl.DataFrame(),
        "null": null_table(rows) if not rows.is_empty() else pl.DataFrame(),
        "faults": fault_table(faults),
        "completeness": completeness(plan, rows, faults),
    }
    outcome = verdict(sections["exclusion"], sections["null"], sections["faults"])
    complete = bool(sections["completeness"]["complete"].all())
    out.mkdir(parents=True, exist_ok=True)
    long_summary(sections).write_csv(out / "summary.tsv", separator="\t")
    text = ["# Gene-drop simulation\n"]
    status = overall(outcome, complete)
    text.append(f"Overall: {status}.\n")
    notes = {
        "exclusion": (
            "False exclusion and power at the true locus. `false_exclusion` is the "
            "share of readable replicates with a LOD below -2 at the locus; `power_*` "
            "is the share of all replicates above 1.5 or 3, where an unread one counts "
            "as not reaching it. `_upper` is the upper end of a 95 percent Wilson "
            "interval. `unread` counts replicates with no LOD near the locus; they "
            "are left out of the false-exclusion rate, and a scenario with none "
            "readable fails. "
            "`pass` is for the true model only."
        ),
        "merlin_simulate": (
            "`merlin --simulate` draws genotypes under no linkage with the same "
            "pedigree, markers and missing pattern, so these shares are null rates."
        ),
        "null": (
            "Genome-wide maximum LOD of null replicates (all 23 chromosomes). "
            "`pass` is for the parametric models: under 5 percent above 3."
        ),
        "faults": (
            "Planted faults. `relatedness_or_sex` counts replicates caught by the "
            "relatedness or sex check, `mendel` by the run's own Mendel error count "
            "for the faulted member (at least 20 and at least 5 times the member's "
            "count in the fault-free run), `merlin` by MERLIN's error check (more "
            "unlikely genotypes than the fault-free run), `either` by any route. "
            "The median counts are shown so that the rule can be judged. MERLIN sees "
            "only the genotypes left after `linkdatagen run` has removed Mendel "
            "error SNPs. For `none` the first column is the false-alarm count."
        ),
        "completeness": (
            "Units of work planned and finished. Any scenario with fewer finished "
            "units than planned makes the report INCOMPLETE, never PASS."
        ),
    }
    for name, table in sections.items():
        text.append(f"\n## {name.replace('_', ' ').capitalize()}\n\n{notes[name]}\n\n")
        text.append(markdown_table(table))
    (out / "report.md").write_text("".join(text))
    print("".join(text))
    return 0 if status == "PASS" else 1
