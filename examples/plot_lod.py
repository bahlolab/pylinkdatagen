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
table `<out>.tsv`, one row per position with columns chr, position_cm, cum_cm, lod and
(with the overlay) exlod. The two tables are joined on chromosome and position in cM
rounded to 3 decimals, and each curve is drawn from its own rows.
"""

from __future__ import annotations

import argparse
import glob
import re
import sys
from pathlib import Path

import altair as alt
import polars as pl

X_CHROMOSOME = 23
X_LABELS = {"X", "23", "999"}
"""MERLIN writes X as 23, and MINX may label it 999 or X."""

PLOT_WIDTH = 900
PLOT_HEIGHT = 320
SERIES_DX = 172
LOD_COLOR = "#257de0"
EXLOD_COLOR = "#e8730c"
LOD_FLOOR = -2.0
SIGNIFICANT = 3.0
INK = "#3c3c3c"
GRID = "#e6e6e6"
BAND = "#f3f3f3"
FONT = "Helvetica Neue, Helvetica, Arial, sans-serif"


def chromosome_number(label: str) -> int:
    """Map a CHR value (`7`, `chr7`, `X`, `23` or `999`) to a number, with X as 23.

    Raises ValueError for any other label, such as Y, XY or MT.
    """
    text = str(label).strip().upper().removeprefix("CHR")
    if text in X_LABELS:
        return X_CHROMOSOME
    if text.isdigit() and 1 <= int(text) <= X_CHROMOSOME:
        return int(text)
    raise ValueError(text)


def chromosome_name(number: int) -> str:
    """The axis label for a chromosome number."""
    return "X" if number == X_CHROMOSOME else str(number)


class PlotError(Exception):
    """A problem with the input tables that the user can fix."""


def lowercase_header(path: Path, raw: pl.DataFrame) -> pl.DataFrame:
    """Rename the columns to stripped lower case; raises PlotError on a clash."""
    names = [name.strip().lower() for name in raw.columns]
    clashes = sorted({n for n in names if names.count(n) > 1})
    if clashes:
        raise PlotError(
            f"{path} has columns whose names differ only by case or spaces: "
            + ", ".join(clashes)
        )
    return raw.rename(dict(zip(raw.columns, names, strict=True)))


def check_chromosomes(path: Path, raw: pl.DataFrame) -> None:
    """Raise PlotError for a CHR label that is not 1 to 22, X, 23 or 999."""
    for value in raw["chr"].unique().to_list():
        try:
            chromosome_number(value)
        except ValueError as error:
            raise PlotError(
                f"{path} has the chromosome label {value!r}; only 1 to 22, X, 23 "
                "and 999 are plotted"
            ) from error


def derive_cm(table: pl.DataFrame, morgans: bool) -> pl.DataFrame:
    """Add `marker`, `named` and the rounded `cm` column to a parsed table."""
    cm = pl.col("pos") * 100 if morgans else pl.col("pos")
    table = table.with_columns(
        pl.col("label").str.strip_chars().alias("marker")
        if "label" in table.columns
        else pl.lit(None, dtype=pl.String).alias("marker"),
        pl.lit(False).alias("named"),
    )
    if morgans and "label" in table.columns:
        # POS has four decimals in Morgans; LABEL holds the map position in cM.
        # Marker names can be numbers too, so LABEL counts only when it agrees with
        # POS * 100 to within the rounding of POS (0.01 cM).
        label_cm = pl.col("label").str.strip_chars().cast(pl.Float64, strict=False)
        agrees = (label_cm - cm).abs() <= 0.01
        table = table.with_columns((~agrees.fill_null(False)).alias("named"))
        cm = pl.when(agrees).then(label_cm).otherwise(cm)
    return table.with_columns(cm.round(3).alias("cm"))


def check_positions(path: Path, table: pl.DataFrame) -> pl.DataFrame:
    """Drop rows with no position; raises PlotError when none is numeric or one is negative."""
    placed = table.drop_nulls("cm")
    if placed.is_empty() and not table.is_empty():
        raise PlotError(f"{path} has no numeric POS values")
    if not placed.is_empty() and float(placed["cm"].min()) < 0:
        raise PlotError(f"{path} has a negative map position")
    return placed


def read_table(path: Path, morgans: bool, required: tuple[str, ...]) -> pl.DataFrame:
    """Read a MERLIN table by column name (any case), with numbers parsed.

    Rows whose CHR is `na` (the two score-range rows that start each nonparametric
    analysis) are dropped. `cm` is the LABEL column of a parametric table when it is
    a number, else POS times 100 (that POS is in Morgans); in the nonparametric
    table POS is already in cM. Raises PlotError for a chromosome label that is not
    1 to 22, X, 23 or 999, for two headers that differ only by case, and for a table
    with no numeric POS or a negative one. Numeric
    columns keep `-INF` as -inf and turn `na` and NaN into null; `+INF` is also
    turned into null, with a warning on stderr that gives the count. Raises PlotError,
    naming the file, when it is empty or lacks a required column.
    """
    try:
        raw = pl.read_csv(path, separator="\t", infer_schema_length=0)
    except pl.exceptions.NoDataError as error:
        raise PlotError(f"{path} is empty") from error
    except pl.exceptions.PolarsError as error:
        raise PlotError(
            f"{path} cannot be read as a tab-separated table: {error}"
        ) from error
    raw = lowercase_header(path, raw)
    missing = [c for c in ("chr", "pos", *required) if c not in raw.columns]
    if missing:
        raise PlotError(f"{path} has no {', '.join(missing).upper()} column")
    numeric = [c for c in ("pos", "lod", "hlod", "exlod") if c in raw.columns]
    raw = raw.filter(pl.col("chr").str.strip_chars().str.to_uppercase() != "NA")
    check_chromosomes(path, raw)
    table = raw.with_columns(
        pl.col("chr").map_elements(chromosome_number, return_dtype=pl.Int64),
        *[
            pl.col(c).str.strip_chars().cast(pl.Float64, strict=False).fill_nan(None)
            for c in numeric
        ],
    )
    positive = sum(
        table.filter(pl.col(c) == float("inf")).height
        for c in ("lod", "hlod", "exlod")
        if c in table.columns
    )
    if positive:
        print(f"Warning: {path} has {positive} +INF values, left out", file=sys.stderr)
    table = table.with_columns(pl.col(c).replace(float("inf"), None) for c in numeric)
    return check_positions(path, derive_cm(table, morgans))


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
    """Per-chromosome tables for a stem; the `genome/` folder is not searched.

    The glob also matches longer stems that end in this one (`x_recessive` for
    `recessive`), so the file name is checked again against the exact pattern.
    """
    exact = re.compile(rf"merlin_[^_]+_{re.escape(stem)}-{kind}\.tbl")
    return sorted(
        p
        for p in folder.glob(f"merlin_*_{glob.escape(stem)}-{kind}.tbl")
        if exact.fullmatch(p.name)
    )


def require_tables(folder: Path, stem: str) -> list[Path]:
    """The parametric tables of a stem; PlotError names the pattern and stems found."""
    paths = find_tables(folder, stem, "parametric")
    if not paths:
        found = ", ".join(find_stems(folder)) or "none"
        raise PlotError(
            f"No merlin_<chr>_{stem}-parametric.tbl files in {folder}; "
            f"stems found: {found}"
        )
    return paths


def matching_label(present: list[str], label: str) -> str:
    """The MODEL label to use: an exact match, else a case-insensitive unique one."""
    if label in present:
        return label
    loose = [m for m in present if m.lower() == label.lower()]
    if len(loose) == 1:
        return loose[0]
    raise PlotError(f"No MODEL label {label!r}; labels present: " + ", ".join(present))


def load_parametric(paths: list[Path], label: str | None = None) -> pl.DataFrame:
    """Parametric LOD per chromosome and position for one MODEL label.

    The result has `chr`, `cm`, `lod` and the `model` label. Raises PlotError when
    several labels are present and none is chosen, when the chosen label is absent,
    or when no LOD value is left. `--label` matches exactly, or ignoring case when that
    selects one label. A position that has several rows (markers that share a
    rounded position) keeps the highest LOD.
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
        label = matching_label(present, label)
        table = table.filter(pl.col("model") == label)
    table = table.drop_nulls("lod")
    if table.is_empty():
        raise PlotError(
            "No LOD values to plot; MODEL labels present: " + ", ".join(present)
        )
    return (
        table.group_by("chr", "cm")
        .agg(
            pl.col("lod").max(),
            pl.col("model").first(),
            pl.col("marker").first(),
            pl.col("named").first(),
        )
        .sort("chr", "cm")
    )


def analysis_name(column: pl.Expr) -> pl.Expr:
    """The name inside the brackets of `Disease [Pairs]`, or the whole text."""
    inside = column.str.extract(r"\[([^\]]+)\]\s*$", 1)
    return inside.fill_null(column.str.strip_chars())


def load_exlod(
    paths: list[Path], analysis: str, trait: str | None = None
) -> pl.DataFrame:
    """The Kong and Cox LOD (exLOD) of one nonparametric analysis (`Pairs`, `ALL`)."""
    table = pl.concat(
        [read_table(p, False, ("analysis", "exlod")) for p in paths],
        how="diagonal_relaxed",
    ).with_columns(
        pl.col("analysis").str.extract(r"^(.*?)\s*\[[^\]]+\]\s*$", 1).alias("trait"),
        analysis_name(pl.col("analysis")).alias("analysis"),
    )
    present = sorted(table["analysis"].drop_nulls().unique().to_list())
    if not present:
        raise PlotError("The nonparametric tables hold no analyses")
    table = table.filter(pl.col("analysis").str.to_lowercase() == analysis.lower())
    if table.is_empty():
        raise PlotError(
            f"No analysis {analysis!r} in the nonparametric tables; present: "
            + ", ".join(present)
        )
    traits = sorted(table["trait"].drop_nulls().unique().to_list())
    if trait is not None:
        table = table.filter(pl.col("trait").str.to_lowercase() == trait.lower())
        if table.is_empty():
            raise PlotError(
                f"No trait {trait!r} in analysis {analysis!r}; traits: "
                + ", ".join(traits)
            )
    elif len(traits) > 1:
        raise PlotError(
            f"Analysis {analysis!r} covers several traits, choose one with "
            "--trait: " + ", ".join(traits)
        )
    table = table.drop_nulls("exlod")
    if table.is_empty():
        raise PlotError(f"Analysis {analysis!r} has no usable ExLOD values")
    return (
        table.group_by("chr", "cm")
        .agg(pl.col("exlod").max(), pl.col("marker").first())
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


def align_markers(parametric: pl.DataFrame, exlod: pl.DataFrame) -> pl.DataFrame:
    """Give parametric rows named by marker the cM of the same marker in the exLOD table.

    Without --grid, LABEL is a marker name and POS * 100 has two decimals, while the
    nonparametric POS has three, so the tables are matched on (chr, LABEL) instead.
    """
    own = exlod.select("chr", "marker", pl.col("cm").alias("cm_np")).unique(
        ["chr", "marker"], keep="first"
    )
    return (
        parametric.join(own, on=["chr", "marker"], how="left")
        .with_columns(
            pl.when(pl.col("named") & pl.col("cm_np").is_not_null())
            .then(pl.col("cm_np"))
            .otherwise(pl.col("cm"))
            .alias("cm")
        )
        .drop("cm_np")
    )


def merge_tables(
    parametric: pl.DataFrame, exlod: pl.DataFrame | None
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """The merged table (with `cum_cm`) and the chromosome offsets."""
    if exlod is not None and "marker" in exlod.columns:
        parametric = align_markers(parametric, exlod)
    span = (
        parametric
        if exlod is None
        else pl.concat([parametric.select("chr", "cm"), exlod.select("chr", "cm")])
    )
    offsets = chromosome_offsets(span)
    if not float(offsets["end"].max()) > 0:
        raise PlotError("Every position is at 0 cM, so there is no map to plot")
    parametric = parametric.drop("marker", "named")
    if exlod is not None:
        exlod = exlod.drop("marker", strict=False)
    merged = parametric
    if exlod is not None:
        merged = merged.join(
            exlod, on=["chr", "cm"], how="full", coalesce=True
        ).with_columns(pl.lit(parametric["model"][0]).alias("model"))
    merged = (
        merged.join(offsets.select("chr", "start"), on="chr")
        .with_columns((pl.col("cm") + pl.col("start")).round(3).alias("cum_cm"))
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
            "axisY": {"grid": True, "gridColor": GRID, "gridWidth": 1, "tickCount": 5},
            "padding": {"left": 20, "right": 300, "top": 20, "bottom": 15},
        }
    }


def best_lod(merged: pl.DataFrame) -> dict | None:
    """The row with the highest finite parametric LOD, or None if none is positive."""
    finite = merged.filter(pl.col("lod").is_finite())
    if finite.is_empty():
        return None
    best = finite.sort(["lod", "chr", "cm"], descending=[True, False, False]).row(
        0, named=True
    )
    return best if best["lod"] > 0 else None


def subtitle_for(merged: pl.DataFrame, exlod: bool) -> str:
    """Number of positions and the highest finite LOD with its place."""
    best = best_lod(merged)
    if best is None:
        summary = "no positive LOD"
    else:
        place = f"chromosome {chromosome_name(best['chr'])} at {best['cm']:.1f} cM"
        summary = f"max LOD {best['lod']:.2f} on {place}"
    extra = " Kong and Cox exLOD overlaid." if exlod else ""
    return f"{merged.height:,} positions, {summary}.{extra}"


def is_clipped(merged: pl.DataFrame) -> bool:
    """Whether any plotted LOD or exLOD lies below the floor."""
    columns = [c for c in ("lod", "exlod") if c in merged.columns]
    return any(merged.filter(pl.col(c) < LOD_FLOOR).height > 0 for c in columns)


def last_value(merged: pl.DataFrame, column: str) -> tuple[float, float]:
    """The x and plotted value of a curve's last non-null point."""
    row = merged.drop_nulls(column).sort("cum_cm").row(-1, named=True)
    return row["cum_cm"], row[column]


def text_layer(
    rows: list[dict], x: alt.Scale, y: alt.Scale, **mark: object
) -> alt.Chart:
    """Text marks at data x and y, with `t` as the text."""
    return (
        alt.Chart(alt.Data(values=rows))
        .mark_text(**mark)
        .encode(
            x=alt.X("x:Q", scale=x, axis=None),
            y=alt.Y("y:Q", scale=y, title="LOD"),
            text="t:N",
        )
    )


def end_labels(
    merged: pl.DataFrame, names: dict[str, str], top: float, y: alt.Scale, x: alt.Scale
) -> list[alt.Chart]:
    """Ink labels at the right end of each curve, nudged apart when they touch."""
    ends = {c: last_value(merged, f"{c}_plot")[1] for c in names}
    height = {
        c: (v - LOD_FLOOR) / (top - LOD_FLOOR) * PLOT_HEIGHT for c, v in ends.items()
    }
    order = sorted(names, key=lambda c: height[c])
    nudge = {c: 0 for c in names}
    if abs(height[order[0]] - height[order[1]]) < 14:
        nudge[order[0]], nudge[order[1]] = 7, -7  # pixels, down is positive
    colors = {"lod": LOD_COLOR, "exlod": EXLOD_COLOR}
    layers = []
    for column, text in names.items():
        row = [{"x": merged["cum_cm"].max(), "y": ends[column], "t": text}]
        layers.append(
            text_layer(
                row,
                x,
                y,
                align="left",
                baseline="middle",
                dx=SERIES_DX,
                dy=nudge[column],
                color=INK,
                fontSize=11,
                fontWeight="bold",
                clip=False,
            )
        )
        layers.append(
            alt.Chart(alt.Data(values=row))
            .mark_rule(
                color=colors[column],
                strokeWidth=2,
                strokeCap="round",
                yOffset=nudge[column],
            )
            .encode(
                x=alt.value(PLOT_WIDTH + SERIES_DX - 22),
                x2=alt.value(PLOT_WIDTH + SERIES_DX - 6),
                y=alt.Y("y:Q", scale=y),
            )
        )
    return layers


LABEL_CHAR_PX = 7
LABEL_GAP_PX = 4


def label_rows(names: list[str], centres_px: list[float]) -> list[int]:
    """Row (0 or 1) of each chromosome label, from the pixel distance of the centres.

    A label goes in row 0 unless the previous row-0 label is too close to avoid
    touching it, given the text widths; then it goes in row 1 when that row is free,
    and otherwise in row 0 again.
    """
    ends = [-1e9, -1e9]
    rows = []
    for name, centre in zip(names, centres_px, strict=True):
        half = len(name) * LABEL_CHAR_PX / 2
        left = centre - half
        row = next((r for r in (0, 1) if left >= ends[r] + LABEL_GAP_PX), None)
        if row is None:
            row = 0 if ends[0] <= ends[1] else 1
        rows.append(row)
        ends[row] = centre + half
    return rows


def chromosome_label_layers(
    offsets: pl.DataFrame, x: alt.Scale, y: alt.Scale
) -> list[alt.Chart]:
    """Chromosome names at band centres; crowded neighbours alternate in two rows."""
    total = float(offsets["end"].max())
    rows = offsets.to_dicts()
    placed = label_rows(
        [r["name"] for r in rows], [r["centre"] / total * PLOT_WIDTH for r in rows]
    )
    layers = []
    for parity in (0, 1):
        picked = [
            {"x": r["centre"], "y": LOD_FLOOR, "t": r["name"]}
            for r, row in zip(rows, placed, strict=True)
            if row == parity
        ]
        if picked:
            layers.append(
                text_layer(
                    picked,
                    x,
                    y,
                    baseline="top",
                    color=INK,
                    fontSize=11,
                    dy=4 + 12 * parity,
                )
            )
    return layers


def hover_layers(base: alt.Chart, y: alt.Scale, has_exlod: bool) -> list[alt.Chart]:
    """A nearest-point selection on x with a vertical rule and a tooltip."""
    near = alt.selection_point(
        name="near",
        fields=["cum_cm"],
        nearest=True,
        on="pointerover",
        empty=False,
        clear="pointerout",
    )
    tips = [
        alt.Tooltip("chr_name:N", title="Chromosome"),
        alt.Tooltip("cm:Q", title="Position (cM)", format=".1f"),
        alt.Tooltip("lod_text:N", title="LOD"),
    ] + ([alt.Tooltip("exlod_text:N", title="exLOD")] if has_exlod else [])
    pick = (
        base.mark_point(opacity=0, size=60)
        .encode(y=alt.Y("lod_plot:Q", scale=y), tooltip=tips)
        .add_params(near)
    )
    rule = base.mark_rule(color="#6b6b6b", strokeWidth=1).transform_filter(near)
    return [pick, rule]


def default_title(label: str | None) -> str:
    """The plot title for a MODEL label; an empty label is left out."""
    if not label or not label.strip():
        return "Genome-wide LOD scores"
    return f"Genome-wide LOD scores, {label} model"


def caption_for(folder: Path, stem: str, files: int, clipped: bool) -> str:
    """The grey source line, with a note when LODs below the floor are drawn at it."""
    caption = (
        f"Source: MERLIN tables in {folder.resolve().name}/ ({stem}), "
        f"{files} chromosome {'file' if files == 1 else 'files'}."
    )
    return caption + " LOD values below -2 are drawn at -2." if clipped else caption


def threshold_layers(y: alt.Scale) -> tuple[list[alt.Chart], alt.Chart]:
    """The LOD 3, 0 and -2 rules (dashed or solid) and their labels at the right."""
    rules = [
        {"y": SIGNIFICANT, "label": "LOD 3, genome-wide significance", "dash": True},
        {"y": 0.0, "label": "LOD 0", "dash": False},
        {"y": LOD_FLOOR, "label": "LOD -2, exclusion", "dash": True},
    ]
    rule_layers: list[alt.Chart] = []
    for dash in (True, False):
        chosen = alt.Data(values=[r for r in rules if r["dash"] is dash])
        mark = (
            {"strokeDash": [6, 4], "strokeWidth": 1.5, "color": "#6b6b6b"}
            if dash
            else {"strokeWidth": 1, "color": "#6b6b6b"}
        )
        rule_layers.append(
            alt.Chart(chosen).mark_rule(**mark).encode(y=alt.Y("y:Q", scale=y))
        )
    rule_text = (
        alt.Chart(alt.Data(values=rules))
        .mark_text(
            align="left", baseline="middle", color="#6b6b6b", fontSize=10, clip=False
        )
        .encode(x=alt.value(PLOT_WIDTH + 8), y=alt.Y("y:Q", scale=y), text="label:N")
    )
    return rule_layers, rule_text


def best_label_layers(
    merged: pl.DataFrame, offsets: pl.DataFrame, top: float, x: alt.Scale, y: alt.Scale
) -> list[alt.Chart]:
    """The bold label of the highest LOD, or no layer when no LOD is positive."""
    best = best_lod(merged)
    if best is None:
        return []
    near_left_edge = best["cum_cm"] / float(offsets["end"].max()) * PLOT_WIDTH < 20
    point = {"x": best["cum_cm"], "y": min(best["lod"], top), "t": f"{best['lod']:.2f}"}
    return [
        text_layer(
            [point],
            x,
            y,
            baseline="bottom",
            align="left" if near_left_edge else "center",
            dy=-6,
            color=INK,
            fontSize=11,
            fontWeight="bold",
        )
    ]


def build_chart(
    merged: pl.DataFrame,
    offsets: pl.DataFrame,
    title: str,
    subtitle: str,
    caption: str,
    exlod_label: str = "exLOD",
    hover: bool = False,
) -> alt.TopLevelMixin:
    """The layered genome-wide LOD chart; `hover` adds the HTML tooltip layer."""
    has_exlod = "exlod" in merged.columns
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
        .encode(x=alt.X("start:Q", scale=x, axis=None), x2="end:Q")
    )
    rule_layers, rule_text = threshold_layers(y)
    shown = merged.with_columns(
        pl.col("chr")
        .map_elements(chromosome_name, return_dtype=pl.String)
        .alias("chr_name"),
        pl.col("lod").round(3).cast(pl.String).fill_null("na").alias("lod_text"),
        *(
            [
                pl.col("exlod")
                .round(3)
                .cast(pl.String)
                .fill_null("na")
                .alias("exlod_text")
            ]
            if has_exlod
            else []
        ),
    )
    keep = [
        "chr",
        "chr_name",
        "cm",
        "cum_cm",
        "lod_plot",
        "exlod_plot",
        "lod_text",
        "exlod_text",
    ]

    def curve_base(column: str) -> alt.Chart:
        """A chart on the curve's own rows, so gaps in the other series do not break it."""
        rows = shown.drop_nulls(f"{column}_plot")
        data = alt.Data(
            values=rows.select(c for c in keep if c in rows.columns).to_dicts()
        )
        return alt.Chart(data).encode(
            x=alt.X("cum_cm:Q", scale=x, axis=None), detail="chr:N"
        )

    base = curve_base("lod")
    line = {"strokeWidth": 2, "strokeJoin": "round", "strokeCap": "round", "clip": True}
    layers = [bands, *rule_layers, rule_text]
    layers.append(
        base.mark_line(color=LOD_COLOR, **line).encode(
            y=alt.Y("lod_plot:Q", scale=y, title="LOD")
        )
    )
    if has_exlod:
        layers.append(
            curve_base("exlod")
            .mark_line(color=EXLOD_COLOR, **line)
            .encode(y=alt.Y("exlod_plot:Q", scale=y))
        )
        layers += end_labels(
            merged, {"lod": "parametric LOD", "exlod": exlod_label}, top, y, x
        )
    layers += best_label_layers(merged, offsets, top, x, y)
    layers += chromosome_label_layers(offsets, x, y)
    layers.append(
        text_layer(
            [{"x": float(offsets["end"].max()) / 2, "y": LOD_FLOOR, "t": "Chromosome"}],
            x,
            y,
            baseline="top",
            dy=36,
            color="#6b6b6b",
            fontSize=12,
        )
    )
    if hover:
        layers += hover_layers(base, y, has_exlod)
    chart = alt.layer(*layers).properties(
        width=PLOT_WIDTH,
        height=PLOT_HEIGHT,
        title=alt.TitleParams(title, subtitle=subtitle, anchor="start"),
    )
    note = (
        alt.Chart(alt.Data(values=[{"t": caption}]))
        .mark_text(align="left", color="#8a8a8a", fontSize=10, x=0)
        .encode(text="t:N")
        .properties(width=PLOT_WIDTH, height=14)
    )
    return alt.vconcat(chart, note, spacing=6)


def write_outputs(
    chart: alt.TopLevelMixin,
    merged: pl.DataFrame,
    out: str,
    hover_chart: alt.TopLevelMixin | None = None,
) -> list[Path]:
    """Write HTML, PNG, SVG and the merged TSV; return the paths."""
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    paths = [
        Path(f"{out}.html"),
        Path(f"{out}.png"),
        Path(f"{out}.svg"),
        Path(f"{out}.tsv"),
    ]
    (hover_chart or chart).save(paths[0])
    chart.save(paths[1], scale_factor=2)
    chart.save(paths[2])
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
        "--trait",
        help="trait name in the nonparametric ANALYSIS column, when it has several",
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
    return load_exlod(paths, args.nonparametric, args.trait)


def main(argv: list[str] | None = None) -> int:
    """Merge the tables, draw the plot and write the outputs."""
    args = parse_args(argv)
    if args.trait and not args.nonparametric:
        print("--trait needs --nonparametric", file=sys.stderr)
        return 1
    try:
        args.stem = choose_stem(args.folder, args.stem)
        paths = require_tables(args.folder, args.stem)
        parametric = load_parametric(paths, args.label)
        exlod = load_nonparametric(args)
    except PlotError as error:
        print(error, file=sys.stderr)
        return 1
    try:
        merged, offsets = merge_tables(parametric, exlod)
    except PlotError as error:
        print(error, file=sys.stderr)
        return 1
    label = merged["model"][0]
    alt.theme.register("healy", enable=False)(healy_theme)
    caption = caption_for(args.folder, args.stem, len(paths), is_clipped(merged))
    with alt.theme.enable("healy"):
        shared = (
            merged,
            offsets,
            args.title or default_title(label),
            subtitle_for(merged, exlod is not None),
            caption,
            f"exLOD ({args.nonparametric})",
        )
        chart = build_chart(*shared)
        hover_chart = build_chart(*shared, hover=True)
        try:
            written = write_outputs(chart, merged, args.out, hover_chart)
        except OSError as error:
            print(f"Cannot write {args.out}.*: {error}", file=sys.stderr)
            return 1
        for path in written:
            print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
