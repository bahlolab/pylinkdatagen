# /// script
# requires-python = ">=3.11"
# dependencies = ["polars", "altair>=5.5", "vl-convert-python"]
# ///
"""Draw one genome-wide LOD plot from the per-chromosome MERLIN tables.

Run it after MERLIN, in the folder that holds the `merlin_<chr>_<stem>` outputs
written by the scripts that `linkdatagen run` sets up:

    uv run plot_lod.py --out dominant

It reads `merlin_*_<stem>-parametric.tbl` (and, with --nonparametric,
`merlin_*_<stem>-nonparametric.tbl`), joins the chromosomes on a cumulative
centimorgan axis, and writes `<out>.html`, `<out>.png`, `<out>.svg` and the merged
table `<out>.tsv`.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import altair as alt
import polars as pl

X_CHROMOSOME = 23
X_LABELS = {"X", "23", "999"}
"""MERLIN writes X as 23, and MINX may label it 999 or X."""

PLOT_WIDTH = 900
LOD_FLOOR = -2.0
SIGNIFICANT = 3.0
INK = "#3c3c3c"
GRID = "#e6e6e6"
BAND = "#f3f3f3"
FONT = "Helvetica Neue, Helvetica, Arial, sans-serif"


def chromosome_number(label: str) -> int:
    """Map a CHR value (`7`, `X`, `23` or `999`) to a number, with X as 23."""
    text = str(label).strip().upper()
    return X_CHROMOSOME if text in X_LABELS else int(text)


def chromosome_name(number: int) -> str:
    """The axis label for a chromosome number."""
    return "X" if number == X_CHROMOSOME else str(number)


class PlotError(Exception):
    """A problem with the input tables that the user can fix."""


def read_table(path: Path, morgans: bool, required: tuple[str, ...]) -> pl.DataFrame:
    """Read a MERLIN table by column name (any case), with numbers parsed.

    Rows whose CHR is `na` (the two score-range rows that start each nonparametric
    analysis) are dropped. `pos` becomes `cm`, times 100 only when it is in Morgans
    (the parametric table; the nonparametric table is already in cM). Numeric
    columns keep `-INF` as -inf and turn `na` and NaN into null. Raises PlotError,
    naming the file, when it is empty or lacks a required column.
    """
    try:
        raw = pl.read_csv(path, separator="\t", infer_schema_length=0)
    except pl.exceptions.NoDataError as error:
        raise PlotError(f"{path} is empty") from error
    raw = raw.rename({name: name.strip().lower() for name in raw.columns})
    missing = [c for c in ("chr", "pos", *required) if c not in raw.columns]
    if missing:
        raise PlotError(f"{path} has no {', '.join(missing).upper()} column")
    numeric = [c for c in ("pos", "lod", "hlod", "exlod") if c in raw.columns]
    raw = raw.filter(pl.col("chr").str.strip_chars().str.to_uppercase() != "NA")
    table = raw.with_columns(
        pl.col("chr").map_elements(chromosome_number, return_dtype=pl.Int64),
        *[
            pl.col(c)
            .str.strip_chars()
            .cast(pl.Float64, strict=False)
            .fill_nan(None)
            .replace(float("inf"), None)
            for c in numeric
        ],
    )
    scale = 100 if morgans else 1
    return table.with_columns((pl.col("pos") * scale).round(4).alias("cm"))


STEM_FILE = re.compile(r"merlin_[^_]+_(?P<stem>.+)-parametric\.tbl$")


def find_stems(folder: Path) -> list[str]:
    """The pedigree file stems that have per-chromosome parametric tables."""
    matches = (STEM_FILE.match(p.name) for p in folder.glob("merlin_*-parametric.tbl"))
    return sorted({m["stem"] for m in matches if m})


def choose_stem(folder: Path, stem: str | None) -> str:
    """The given stem, or the only one in the folder; PlotError otherwise."""
    if stem is not None:
        return stem
    stems = find_stems(folder)
    if len(stems) == 1:
        return stems[0]
    if not stems:
        raise PlotError(f"No merlin_*-parametric.tbl files in {folder}")
    raise PlotError(
        "Several file stems here, choose one with --stem: " + ", ".join(stems)
    )


def find_tables(folder: Path, stem: str, kind: str) -> list[Path]:
    """Per-chromosome tables for a stem; the `genome/` folder is not searched."""
    return sorted(folder.glob(f"merlin_*_{stem}-{kind}.tbl"))


def load_parametric(paths: list[Path], label: str | None = None) -> pl.DataFrame:
    """Parametric LOD per chromosome and position for one MODEL label.

    The result has `chr`, `cm`, `lod` and the `model` label. Raises PlotError when
    several labels are present and none is chosen, when the chosen label is absent,
    or when no LOD value is left.
    """
    table = pl.concat(
        [read_table(p, True, ("model", "lod")) for p in paths], how="diagonal_relaxed"
    )
    present = sorted(table["model"].drop_nulls().unique().to_list())
    if label is None and len(present) > 1:
        raise PlotError(
            "Several MODEL labels in the parametric tables, choose one with "
            "--label: " + ", ".join(present)
        )
    if label is not None:
        table = table.filter(pl.col("model").str.to_lowercase() == label.lower())
    table = table.drop_nulls("lod")
    if table.is_empty():
        raise PlotError(
            "No LOD values to plot; MODEL labels present: " + ", ".join(present)
        )
    return (
        table.group_by("chr", "cm")
        .agg(pl.col("lod").max(), pl.col("model").first())
        .sort("chr", "cm")
    )


def analysis_name(column: pl.Expr) -> pl.Expr:
    """The name inside the brackets of `Disease [Pairs]`, or the whole text."""
    inside = column.str.extract(r"\[([^\]]+)\]\s*$", 1)
    return inside.fill_null(column.str.strip_chars())


def load_exlod(paths: list[Path], analysis: str) -> pl.DataFrame:
    """The Kong and Cox LOD (exLOD) of one nonparametric analysis (`Pairs`, `ALL`)."""
    table = pl.concat(
        [read_table(p, False, ("analysis", "exlod")) for p in paths],
        how="diagonal_relaxed",
    ).with_columns(analysis_name(pl.col("analysis")).alias("analysis"))
    present = sorted(table["analysis"].drop_nulls().unique().to_list())
    table = table.filter(pl.col("analysis").str.to_lowercase() == analysis.lower())
    if table.is_empty():
        raise PlotError(
            f"No analysis {analysis!r} in the nonparametric tables; present: "
            + ", ".join(present)
        )
    return (
        table.drop_nulls("exlod")
        .group_by("chr", "cm")
        .agg(pl.col("exlod").max())
        .sort("chr", "cm")
    )


def chromosome_offsets(table: pl.DataFrame) -> pl.DataFrame:
    """Start, end and centre of each chromosome present, on a cumulative cM axis."""
    lengths = table.group_by("chr").agg(pl.col("cm").max().alias("length")).sort("chr")
    return lengths.with_columns(
        pl.col("length").cum_sum().shift(1).fill_null(0.0).alias("start")
    ).with_columns(
        (pl.col("start") + pl.col("length")).alias("end"),
        (pl.col("start") + pl.col("length") / 2).alias("centre"),
        pl.col("chr")
        .map_elements(chromosome_name, return_dtype=pl.String)
        .alias("name"),
    )


def merge_tables(
    parametric: pl.DataFrame, exlod: pl.DataFrame | None
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """The merged table (with `cum_cm`) and the chromosome offsets."""
    span = (
        parametric
        if exlod is None
        else pl.concat([parametric.select("chr", "cm"), exlod.select("chr", "cm")])
    )
    offsets = chromosome_offsets(span)
    merged = parametric
    if exlod is not None:
        merged = merged.join(
            exlod, on=["chr", "cm"], how="full", coalesce=True
        ).with_columns(pl.lit(parametric["model"][0]).alias("model"))
    merged = (
        merged.join(offsets.select("chr", "start"), on="chr")
        .with_columns((pl.col("cm") + pl.col("start")).alias("cum_cm"))
        .drop("start")
        .sort("chr", "cm")
    )
    merged = merged.with_columns(
        pl.col(c).clip(lower_bound=LOD_FLOOR).alias(f"{c}_plot")
        for c in ("lod", "exlod")
        if c in merged.columns
    )
    return merged, offsets


def healy_theme() -> alt.theme.ThemeConfig:
    """A plain theme in the manner of Kieran Healy's plots."""
    return {
        "config": {
            "background": "white",
            "view": {"stroke": None},
            "font": FONT,
            "title": {
                "anchor": "start",
                "font": FONT,
                "fontSize": 18,
                "fontWeight": "bold",
                "color": INK,
                "subtitleFont": FONT,
                "subtitleFontSize": 12,
                "subtitleColor": "#6b6b6b",
                "offset": 10,
            },
            "axis": {
                "domain": False,
                "grid": False,
                "ticks": False,
                "labelFont": FONT,
                "labelColor": INK,
                "labelFontSize": 11,
                "titleFont": FONT,
                "titleColor": INK,
                "titleFontSize": 12,
                "titleFontWeight": "normal",
            },
            "axisY": {"grid": True, "gridColor": GRID, "tickCount": 5},
            "padding": {"left": 20, "right": 130, "top": 20, "bottom": 15},
        }
    }


def subtitle_for(merged: pl.DataFrame, exlod: bool) -> str:
    """Model label, number of positions, and the highest finite LOD with its place."""
    finite = merged.filter(pl.col("lod").is_finite())
    best = finite.sort("lod", descending=True).row(0, named=True)
    place = f"chromosome {chromosome_name(best['chr'])} at {best['cm']:.1f} cM"
    extra = " Kong and Cox exLOD overlaid." if exlod else ""
    return f"{merged.height:,} positions, max LOD {best['lod']:.2f} on {place}.{extra}"


def peak_label(
    merged: pl.DataFrame, column: str, text: str, color: str, x: alt.Scale, y: alt.Scale
) -> alt.Chart:
    """A direct label above the highest finite point of a curve."""
    best = merged.filter(pl.col(column).is_finite()).sort(column, descending=True)
    row = best.row(0, named=True)
    point = {"x": row["cum_cm"], "y": min(float(row[column]), y.domain[1]), "t": text}
    return (
        alt.Chart(alt.Data(values=[point]))
        .mark_text(
            baseline="bottom", dy=-6, color=color, fontSize=11, fontWeight="bold"
        )
        .encode(
            x=alt.X("x:Q", scale=x, axis=None),
            y=alt.Y("y:Q", scale=y, title="LOD"),
            text="t:N",
        )
    )


def build_chart(
    merged: pl.DataFrame,
    offsets: pl.DataFrame,
    title: str,
    subtitle: str,
    caption: str,
    exlod_label: str = "exLOD",
) -> alt.TopLevelMixin:
    """The layered genome-wide LOD chart."""
    peaks = [
        float(merged.filter(pl.col(c).is_finite())[c].max() or 0)
        for c in ("lod", "exlod")
        if c in merged.columns
    ]
    top = max(SIGNIFICANT, max(peaks) + 0.5)
    y = alt.Scale(domain=[LOD_FLOOR, top], clamp=True, nice=False)
    x = alt.Scale(domain=[0, float(offsets["end"].max())], nice=False)
    bands = (
        alt.Chart(
            alt.Data(values=offsets.filter(pl.int_range(pl.len()) % 2 == 1).to_dicts())
        )
        .mark_rect(color=BAND)
        .encode(
            x=alt.X("start:Q", scale=x, axis=None),
            x2="end:Q",
        )
    )
    ticks = alt.Data(values=offsets.to_dicts())
    labels = (
        alt.Chart(ticks)
        .mark_text(baseline="top", color=INK, fontSize=11, dy=4)
        .encode(
            x=alt.X("centre:Q", scale=x),
            y=alt.datum(LOD_FLOOR),
            text="name:N",
        )
    )
    rules = alt.Data(
        values=[
            {"y": 0.0, "label": "LOD 0"},
            {"y": LOD_FLOOR, "label": "LOD -2 (exclusion)"},
            {"y": SIGNIFICANT, "label": "LOD 3 (significant)"},
        ]
    )
    lines = (
        alt.Chart(rules)
        .mark_rule(color="#9a9a9a", strokeDash=[4, 3])
        .encode(y=alt.Y("y:Q", scale=y))
    )
    rule_text = (
        alt.Chart(rules)
        .mark_text(
            align="left", baseline="middle", color="#6b6b6b", fontSize=10, clip=False
        )
        .encode(x=alt.value(PLOT_WIDTH + 8), y=alt.Y("y:Q", scale=y), text="label:N")
    )
    shown = ("chr", "cum_cm", "lod_plot", "exlod_plot")
    data = alt.Data(
        values=merged.select(c for c in shown if c in merged.columns).to_dicts()
    )
    base = alt.Chart(data).encode(
        x=alt.X("cum_cm:Q", scale=x, axis=None),
        detail="chr:N",
    )
    lod = base.mark_line(color="#2b4a6f", strokeWidth=1.5, clip=True).encode(
        y=alt.Y("lod_plot:Q", scale=y, title="LOD")
    )
    layers = [
        bands,
        lines,
        rule_text,
        lod,
        peak_label(merged, "lod", "parametric LOD", "#2b4a6f", x, y),
    ]
    if "exlod" in merged.columns:
        layers.append(peak_label(merged, "exlod", exlod_label, "#b5651d", x, y))
        layers.append(
            base.mark_line(color="#b5651d", strokeWidth=1.2, clip=True).encode(
                y=alt.Y("exlod_plot:Q", scale=y)
            )
        )
    layers.append(labels)
    chart = alt.layer(*layers).properties(
        width=PLOT_WIDTH,
        height=320,
        title=alt.TitleParams(title, subtitle=subtitle, anchor="start"),
    )
    note = (
        alt.Chart(alt.Data(values=[{"t": caption}]))
        .mark_text(align="left", color="#8a8a8a", fontSize=10, x=0)
        .encode(text="t:N")
        .properties(width=900, height=14)
    )
    return alt.vconcat(chart, note, spacing=6)


def write_outputs(
    chart: alt.TopLevelMixin, merged: pl.DataFrame, out: str
) -> list[Path]:
    """Write HTML, PNG, SVG and the merged TSV; return the paths."""
    import vl_convert as vlc

    spec = chart.to_dict()
    paths = [
        Path(f"{out}.html"),
        Path(f"{out}.png"),
        Path(f"{out}.svg"),
        Path(f"{out}.tsv"),
    ]
    chart.save(paths[0])
    paths[1].write_bytes(vlc.vegalite_to_png(spec, scale=2))
    paths[2].write_text(vlc.vegalite_to_svg(spec))
    columns = ["chr", "cm", "cum_cm", "lod"] + (
        ["exlod"] if "exlod" in merged.columns else []
    )
    merged.select(columns).rename({"cm": "position_cm"}).write_csv(
        paths[3], separator="\t"
    )
    return paths


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Command-line options."""
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument(
        "--stem",
        help="file stem in merlin_<chr>_<stem>-parametric.tbl (default: the only one)",
    )
    p.add_argument(
        "--folder", type=Path, default=Path("."), help="MERLIN output folder"
    )
    p.add_argument("--out", default="lod", help="output prefix")
    p.add_argument(
        "--label", help="keep only this MODEL label in the parametric tables"
    )
    p.add_argument(
        "--nonparametric",
        metavar="ANALYSIS",
        help="overlay the exLOD of this analysis (the generated scripts run Pairs)",
    )
    p.add_argument(
        "--title",
        help="plot title (default: Genome-wide LOD scores, <MODEL label> model)",
    )
    return p.parse_args(argv)


def load_nonparametric(args: argparse.Namespace) -> pl.DataFrame | None:
    """The exLOD table when --nonparametric is given, else None."""
    if not args.nonparametric:
        return None
    paths = find_tables(args.folder, args.stem, "nonparametric")
    if not paths:
        raise PlotError(
            f"No merlin_*_{args.stem}-nonparametric.tbl files in {args.folder}"
        )
    return load_exlod(paths, args.nonparametric)


def main(argv: list[str] | None = None) -> int:
    """Merge the tables, draw the plot and write the outputs."""
    args = parse_args(argv)
    try:
        args.stem = choose_stem(args.folder, args.stem)
        paths = find_tables(args.folder, args.stem, "parametric")
        parametric = load_parametric(paths, args.label)
        exlod = load_nonparametric(args)
    except PlotError as error:
        print(error, file=sys.stderr)
        return 1
    merged, offsets = merge_tables(parametric, exlod)
    label = merged["model"][0]
    alt.theme.register("healy", enable=False)(healy_theme)
    with alt.theme.enable("healy"):
        chart = build_chart(
            merged,
            offsets,
            args.title or f"Genome-wide LOD scores, {label} model",
            subtitle_for(merged, exlod is not None),
            f"Source: MERLIN tables in {args.folder.resolve().name}/ ({args.stem}), "
            f"{len(paths)} chromosome files.",
            f"exLOD ({args.nonparametric})",
        )
        for path in write_outputs(chart, merged, args.out):
            print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
