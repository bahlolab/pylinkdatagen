"""Build a linkdatagen annotation from a sites table and a genetic map.

The sites table (`scripts/annotation/grch38_1kg_sites.sbatch`) has one row per biallelic
SNV. Panel conflicts and multiallelic positions are dropped, alleles ordered
alphabetically with allele B frequencies, and cM interpolated from a build-native map.
"""

import os
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import UTC, date, datetime
from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.chromosomes import AUTOSOMES_AND_X, bare_chroms
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.annotation_v2 import (
    COLUMNS,
    SEX_MAP_COLUMNS,
    annotation_populations,
    write_annotation_v2,
)
from pylinkdatagen.io.compressed import read_tsv
from pylinkdatagen.map_order import require_map_order

SITE_COLUMNS = ("chrom", "pos", "id", "ref", "alt")


@dataclass(frozen=True)
class BuildInfo:
    """Provenance written into the annotation header."""

    build: str
    panel: str
    genetic_map: str
    frequencies: str
    tool: str
    created: date | None = None  # default `SOURCE_DATE_EPOCH`, else today
    panel_filter: str | None = None


def read_eagle_map(path: Path) -> pl.DataFrame:
    """Read an Eagle `genetic_map_*_withX.txt.gz` table as chrom, pos, cm."""
    frame = read_tsv(path, separator=" ")
    expected = {"chr", "position", "Genetic_Map(cM)"}
    if not expected <= set(frame.columns):
        raise InputError(f"{path}: not an Eagle genetic map (columns {frame.columns})")
    genetic_map = frame.select(
        bare_chroms(pl.col("chr")).alias("chrom"),
        pl.col("position").cast(pl.Int64).alias("pos"),
        pl.col("Genetic_Map(cM)").cast(pl.Float64).alias("cm"),
    )
    require_map_order(genetic_map, str(path))
    return genetic_map.sort("chrom", "pos")


def read_sites(paths: Sequence[Path]) -> pl.DataFrame:
    """Read and stack sites tables: positions as integers, frequencies as floats."""
    sites = pl.concat([read_tsv(p, null_values=["."]) for p in paths], how="vertical")
    missing = set(SITE_COLUMNS) - set(sites.columns)
    if missing:
        raise InputError(f"sites tables lack columns {sorted(missing)}")
    return sites.with_columns(
        pl.col("pos").cast(pl.Int64),
        pl.col(population_columns(sites)).cast(pl.Float64),
    )


def population_columns(sites: pl.DataFrame) -> list[str]:
    return [c for c in sites.columns if c not in SITE_COLUMNS]


def drop_multiallelic(sites: pl.DataFrame) -> pl.DataFrame:
    """Remove positions with more than one record (split multiallelic sites)."""
    return sites.filter(pl.len().over("chrom", "pos") == 1)


def drop_positions(sites: pl.DataFrame, exclusions: pl.DataFrame) -> pl.DataFrame:
    keys = exclusions.select(
        bare_chroms(pl.col("chrom")), pl.col("pos").cast(pl.Int64)
    ).unique()
    return sites.join(keys, on=["chrom", "pos"], how="anti", maintain_order="left")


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
    """Linear cM at `pos`, extrapolated at the end-interval rate, never below 0."""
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
    *,
    required: bool = True,
) -> pl.DataFrame:
    """Add `column` from the map, sorted. A missing chromosome errors if `required`.

    Otherwise it is null (the paternal X of a male map).
    """
    points_by_chrom = genetic_map.partition_by("chrom", as_dict=True)
    parts = []
    for key, part in sites.sort("chrom", "pos").group_by("chrom", maintain_order=True):
        points = points_by_chrom.get(key)
        if points is not None:
            cm = interpolate(
                part["pos"].to_numpy(),
                points["pos"].to_numpy(),
                points["cm"].to_numpy(),
            )
            parts.append(part.with_columns(pl.Series(column, cm)))
        elif required:
            raise InputError(f"the genetic map has no points on chromosome {key[0]}")
        else:
            parts.append(part.with_columns(pl.lit(None, pl.Float64).alias(column)))
    return pl.concat(parts)


def chromosome_order(frame: pl.DataFrame) -> pl.DataFrame:
    """Sort by chromosome (1 to 22, then X and any others) and position."""
    rank = {c: i for i, c in enumerate(AUTOSOMES_AND_X)}
    return frame.sort(
        pl.col("chrom").replace_strict(rank, default=len(rank), return_dtype=pl.Int32),
        "chrom",
        "pos",
    )


def build_annotation(
    sites: pl.DataFrame,
    genetic_map: pl.DataFrame,
    sex_maps: Mapping[str, pl.DataFrame] | None = None,
    exclusions: pl.DataFrame | None = None,
) -> pl.DataFrame:
    """Turn a sites table into annotation rows, dropping `exclusions` (chrom, pos)."""
    sex_maps = sex_maps or {}
    unknown = set(sex_maps) - set(SEX_MAP_COLUMNS)
    if unknown:
        raise ValueError(f"sex_maps keys must be among {SEX_MAP_COLUMNS}: {unknown}")
    pops = population_columns(sites)
    bare = sites.with_columns(bare_chroms(pl.col("chrom")))
    if exclusions is not None:
        bare = drop_positions(bare, exclusions)
    oriented = orient_alleles(drop_multiallelic(bare), pops)
    with_cm = add_genetic_positions(oriented, genetic_map)
    sex_columns = [c for c in SEX_MAP_COLUMNS if c in sex_maps]
    for column in sex_columns:
        with_cm = add_genetic_positions(
            with_cm, sex_maps[column], column, required=False
        )
    # Both expressions read the original `id`, so it can be replaced in the same call.
    keyed = with_cm.with_columns(
        pl.when(pl.col("id").str.starts_with("rs")).then(pl.col("id")).alias("rsid"),
        pl.format("{}:{}:{}:{}", "chrom", "pos", "ref", "alt").alias("id"),
    )
    annotation = chromosome_order(keyed.select(*COLUMNS, *sex_columns, *pops))
    require_map_order(annotation, "built annotation")
    return annotation


def build_date(info: BuildInfo) -> date:
    """The header date: given, from `SOURCE_DATE_EPOCH` (reproducible builds), or today."""
    if info.created is not None:
        return info.created
    if epoch := os.environ.get("SOURCE_DATE_EPOCH"):
        return datetime.fromtimestamp(int(epoch), UTC).date()
    return datetime.now(UTC).date()


def metadata(info: BuildInfo, pops: Sequence[str]) -> dict[str, str]:
    """The provenance written as `##key=value` lines after the magic line."""
    panel_filter = {"panel_filter": info.panel_filter} if info.panel_filter else {}
    return {
        "build": info.build,
        "panel": info.panel,
        **panel_filter,
        "genetic_map": info.genetic_map,
        "frequencies": f"{info.frequencies}; allele=B",
        "populations": ",".join(pops),
        "created": f"{build_date(info).isoformat()}; tool={info.tool}",
    }


def write_annotation(path: Path, annotation: pl.DataFrame, info: BuildInfo) -> None:
    meta = metadata(info, annotation_populations(annotation))
    write_annotation_v2(path, annotation, meta)
