"""Build a linkdatagen annotation from a sites table and a genetic map.

The sites table comes from `scripts/annotation/grch38_1kg_sites.sbatch`: one row per
biallelic SNV with the ALT allele frequency in each population. This step removes
split multiallelic positions, orders alleles alphabetically (allele A before allele
B, the legacy convention behind 1/2 coding), turns ALT frequencies into allele B
frequencies, interpolates genetic positions from a build-native map and writes the
annotation format of design section 5.3.
"""

import gzip
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.errors import InputError

ANNOTATION_VERSION = 2
"""Version written in the `##linkdatagen_annotation` header line."""

CHROMOSOMES = tuple(str(c) for c in range(1, 23)) + ("X",)
SITE_COLUMNS = ("chrom", "pos", "id", "ref", "alt")
ANNOTATION_COLUMNS = (
    "chrom",
    "pos",
    "id",
    "rsid",
    "ref",
    "alt",
    "allele_a",
    "allele_b",
    "cm",
)
SEX_MAP_COLUMNS = ("cm_male", "cm_female")
"""Optional sex-specific genetic positions, after `cm`."""


@dataclass(frozen=True)
class BuildInfo:
    """Provenance written into the annotation header."""

    build: str
    panel: str
    genetic_map: str
    frequencies: str
    tool: str


def strip_chr(chrom: pl.Expr) -> pl.Expr:
    """Chromosome names without a `chr` prefix, with 23 written as X."""
    bare = chrom.cast(pl.String).str.strip_prefix("chr")
    return pl.when(bare == "23").then(pl.lit("X")).otherwise(bare)


def read_eagle_map(path: Path) -> pl.DataFrame:
    """Read an Eagle `genetic_map_*_withX.txt.gz` table as chrom, pos, cm."""
    frame = pl.read_csv(path, separator=" ", schema_overrides={"chr": pl.String})
    expected = {"chr", "position", "Genetic_Map(cM)"}
    if not expected <= set(frame.columns):
        raise InputError(f"{path}: not an Eagle genetic map (columns {frame.columns})")
    return frame.select(
        strip_chr(pl.col("chr")).alias("chrom"),
        pl.col("position").cast(pl.Int64).alias("pos"),
        pl.col("Genetic_Map(cM)").cast(pl.Float64).alias("cm"),
    ).sort("chrom", "pos")


def read_sites(paths: Sequence[Path]) -> pl.DataFrame:
    """Read and stack sites tables, with chromosome names made bare."""
    frames = [
        pl.read_csv(
            p,
            separator="\t",
            schema_overrides={"chrom": pl.String, "id": pl.String},
            null_values=["."],
        )
        for p in paths
    ]
    sites = pl.concat(frames, how="vertical")
    missing = set(SITE_COLUMNS) - set(sites.columns)
    if missing:
        raise InputError(f"sites tables lack columns {sorted(missing)}")
    return sites.with_columns(strip_chr(pl.col("chrom")).alias("chrom"))


def population_columns(sites: pl.DataFrame) -> list[str]:
    """Frequency columns: every column after the site columns."""
    return [c for c in sites.columns if c not in SITE_COLUMNS]


def drop_multiallelic(sites: pl.DataFrame) -> pl.DataFrame:
    """Remove positions with more than one record (split multiallelic sites)."""
    return sites.filter(pl.len().over("chrom", "pos") == 1)


def orient_alleles(sites: pl.DataFrame, pops: Sequence[str]) -> pl.DataFrame:
    """Add alphabetical `allele_a`/`allele_b` and make frequencies of allele B."""
    alt_is_b = pl.col("alt") > pl.col("ref")
    return sites.with_columns(
        pl.min_horizontal("ref", "alt").alias("allele_a"),
        pl.max_horizontal("ref", "alt").alias("allele_b"),
        *(
            pl.when(alt_is_b).then(pl.col(p)).otherwise(1 - pl.col(p)).alias(p)
            for p in pops
        ),
    )


def interpolate(pos: np.ndarray, map_pos: np.ndarray, map_cm: np.ndarray) -> np.ndarray:
    """Genetic positions at `pos`, linear between map points.

    Beyond either end of the map, positions continue at the rate of the terminal
    map interval, never going below 0 cM.
    """
    if map_pos.size < 2:
        raise InputError("a genetic map needs at least two points per chromosome")
    cm = np.interp(pos, map_pos, map_cm)
    left_rate = (map_cm[1] - map_cm[0]) / (map_pos[1] - map_pos[0])
    right_rate = (map_cm[-1] - map_cm[-2]) / (map_pos[-1] - map_pos[-2])
    before = pos < map_pos[0]
    after = pos > map_pos[-1]
    cm[before] = np.maximum(map_cm[0] - left_rate * (map_pos[0] - pos[before]), 0.0)
    cm[after] = map_cm[-1] + right_rate * (pos[after] - map_pos[-1])
    return cm


def add_genetic_positions(
    sites: pl.DataFrame,
    genetic_map: pl.DataFrame,
    column: str = "cm",
    required: bool = True,
) -> pl.DataFrame:
    """Add `column` interpolated from the map, chromosome by chromosome.

    A chromosome the map lacks is an error when `required`, otherwise null (the
    paternal map has no X, for instance).
    """
    parts = []
    for (chrom,), part in sites.sort("chrom", "pos").group_by(
        "chrom", maintain_order=True
    ):
        points = genetic_map.filter(pl.col("chrom") == chrom)
        if points.is_empty():
            if required:
                raise InputError(f"the genetic map has no points on chromosome {chrom}")
            parts.append(part.with_columns(pl.lit(None, pl.Float64).alias(column)))
            continue
        cm = interpolate(
            part["pos"].to_numpy(), points["pos"].to_numpy(), points["cm"].to_numpy()
        )
        parts.append(part.with_columns(pl.Series(column, cm)))
    return pl.concat(parts)


def chromosome_order(frame: pl.DataFrame) -> pl.DataFrame:
    """Sort by chromosome (1 to 22, then X and any others) and position."""
    rank = {c: i for i, c in enumerate(CHROMOSOMES)}
    return frame.sort(
        pl.col("chrom").replace_strict(rank, default=len(rank), return_dtype=pl.Int32),
        "chrom",
        "pos",
    )


def build_annotation(
    sites: pl.DataFrame,
    genetic_map: pl.DataFrame,
    sex_maps: Mapping[str, pl.DataFrame] | None = None,
) -> pl.DataFrame:
    """Turn a sites table into annotation rows (section 5.3 columns).

    `sex_maps` optionally gives maps for `cm_male` and `cm_female`.
    """
    sex_maps = sex_maps or {}
    unknown = set(sex_maps) - set(SEX_MAP_COLUMNS)
    if unknown:
        raise ValueError(f"sex_maps keys must be among {SEX_MAP_COLUMNS}: {unknown}")
    pops = population_columns(sites)
    bare = sites.with_columns(strip_chr(pl.col("chrom")).alias("chrom"))
    oriented = orient_alleles(drop_multiallelic(bare), pops)
    with_cm = add_genetic_positions(oriented, genetic_map)
    sex_columns = [c for c in SEX_MAP_COLUMNS if c in sex_maps]
    for column in sex_columns:
        with_cm = add_genetic_positions(
            with_cm, sex_maps[column], column, required=False
        )
    keyed = with_cm.with_columns(
        pl.format("{}:{}:{}:{}", "chrom", "pos", "ref", "alt").alias("id"),
        pl.when(pl.col("id").str.starts_with("rs"))
        .then(pl.col("id"))
        .otherwise(None)
        .alias("rsid"),
    )
    return chromosome_order(keyed.select(*ANNOTATION_COLUMNS, *sex_columns, *pops))


def header_lines(info: BuildInfo, pops: Sequence[str]) -> list[str]:
    """The `##` provenance lines of an annotation file."""
    return [
        f"##linkdatagen_annotation={ANNOTATION_VERSION}",
        f"##build={info.build}",
        f"##panel={info.panel}",
        f"##genetic_map={info.genetic_map}",
        f"##frequencies={info.frequencies}; allele=B",
        f"##populations={','.join(pops)}",
        f"##created={datetime.now(UTC).date().isoformat()}; tool={info.tool}",
    ]


def write_annotation(path: Path, annotation: pl.DataFrame, info: BuildInfo) -> None:
    """Write the annotation as gzipped TSV with a `##` header and `#`-prefixed columns."""
    fixed = (*ANNOTATION_COLUMNS, *SEX_MAP_COLUMNS)
    pops = [c for c in annotation.columns if c not in fixed]
    maps = [c for c in ("cm", *SEX_MAP_COLUMNS) if c in annotation.columns]
    body = annotation.with_columns(pl.col(*maps, *pops).round(6))
    with gzip.open(path, "wt") as out:
        out.write("\n".join(header_lines(info, pops)) + "\n#")
        out.write(body.write_csv(separator="\t", null_value="NA"))
