"""The `annot build` computation: read the inputs and build the annotation table.

Nothing here writes files or prints; `annot.output` does that.
"""

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import polars as pl

from pylinkdatagen import tool_version
from pylinkdatagen.resources.build import (
    BuildInfo,
    build_annotation,
    read_eagle_map,
    read_sites,
)
from pylinkdatagen.resources.panel import panel_exclusions, read_panel_records


@dataclass(frozen=True)
class AnnotConfig:
    """Inputs and header descriptions of one `annot build`.

    `build` is the canonical build name. `panel_vcfs`, if any, are the full panel
    files whose conflicting sites are dropped.
    """

    sites: tuple[Path, ...]
    genetic_map: Path
    build: str
    panel: str
    map_name: str
    frequencies: str
    male_map: Path | None = None
    female_map: Path | None = None
    panel_vcfs: tuple[Path, ...] = ()
    min_span_af: float = 0.01


@dataclass(frozen=True)
class AnnotResult:
    """The built annotation, its header provenance and any panel exclusions."""

    annotation: pl.DataFrame
    info: BuildInfo
    exclusions: pl.DataFrame | None


def panel_conflicts(
    sites: pl.DataFrame, panel_vcfs: Sequence[Path], min_span_af: float
) -> pl.DataFrame:
    """Sites that conflict with the full panel, as chrom, pos, cause."""
    # One file at a time keeps memory to one chromosome's panel records.
    return pl.concat(
        panel_exclusions(sites, read_panel_records([path]), min_span_af)
        for path in panel_vcfs
    ).unique()


def build_pipeline(config: AnnotConfig) -> AnnotResult:
    """Read the sites, maps and panel, and build the annotation."""
    sex_maps = {
        column: read_eagle_map(path)
        for column, path in (
            ("cm_male", config.male_map),
            ("cm_female", config.female_map),
        )
        if path is not None
    }
    table = read_sites(config.sites)
    exclusions = None
    panel_filter = None
    if config.panel_vcfs:
        exclusions = panel_conflicts(table, config.panel_vcfs, config.min_span_af)
        panel_filter = f"conflicts_removed; min_span_af={config.min_span_af:g}"
    annotation = build_annotation(
        table, read_eagle_map(config.genetic_map), sex_maps, exclusions
    )
    info = BuildInfo(
        config.build,
        config.panel,
        config.map_name,
        config.frequencies,
        tool_version(),
        panel_filter=panel_filter,
    )
    return AnnotResult(annotation, info, exclusions)
