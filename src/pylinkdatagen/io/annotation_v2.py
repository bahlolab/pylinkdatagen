"""Read linkdatagen annotation files (format version 2, design section 5.3).

These are gzipped TSVs with `##key=value` provenance lines, a `#`-prefixed column
line, and per-population frequencies of allele B. Markers are keyed by
`chrom:pos:ref:alt`.
"""

from dataclasses import dataclass
from pathlib import Path

import polars as pl

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.compressed import csv_source, open_text
from pylinkdatagen.model import TEXT_SUFFIX, AnnotationFormat, Markers

MAGIC = "##linkdatagen_annotation="
SUPPORTED_VERSIONS = ("2",)
SEX_MAP_COLUMNS = ("cm_male", "cm_female")
REQUIRED_COLUMNS = ("chrom", "pos", "id", "ref", "alt", "allele_a", "allele_b", "cm")
LEGACY_ONLY_COLUMNS = ("snp_type", "strand", "topbot")


@dataclass(frozen=True)
class AnnotationHeader:
    """Provenance lines and population columns of an annotation file."""

    meta: dict[str, str]
    columns: tuple[str, ...]
    populations: tuple[str, ...]

    @property
    def lines(self) -> int:
        """Lines before the data: the `##` lines plus the column line."""
        return len(self.meta) + 1


def is_annotation_v2(path: Path) -> bool:
    """Whether the file starts with the version-2 magic line."""
    with open_text(path) as handle:
        return handle.readline().startswith(MAGIC)


def read_header(path: Path) -> AnnotationHeader:
    """Parse the `##` lines and the `#` column line."""
    meta: dict[str, str] = {}
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("##"):
                key, _, value = line[2:].rstrip("\n").partition("=")
                meta[key] = value
                continue
            if not line.startswith("#"):
                raise InputError(f"{path}: no '#' column line after the '##' header")
            columns = tuple(line[1:].rstrip("\n").split("\t"))
            break
        else:
            raise InputError(f"{path}: header only, no column line")
    version = meta.get("linkdatagen_annotation")
    if version not in SUPPORTED_VERSIONS:
        raise InputError(f"{path}: unsupported annotation version {version!r}")
    missing = [c for c in REQUIRED_COLUMNS if c not in columns]
    if missing:
        raise InputError(f"{path}: missing columns {', '.join(missing)}")
    pops = tuple(meta["populations"].split(",")) if meta.get("populations") else ()
    absent = [p for p in pops if p not in columns]
    if absent:
        raise InputError(f"{path}: populations without columns: {', '.join(absent)}")
    return AnnotationHeader(meta=meta, columns=columns, populations=pops)


def read_annotation_v2(path: Path) -> tuple[Markers, AnnotationHeader]:
    """Read a version-2 annotation into `Markers` with allele-B frequencies."""
    header = read_header(path)
    raw = pl.read_csv(
        csv_source(path),
        separator="\t",
        has_header=False,
        new_columns=list(header.columns),
        skip_rows=header.lines,
        infer_schema=False,
        quote_char=None,
        null_values=["NA", ""],
    )
    maps = tuple(c for c in ("cm", *SEX_MAP_COLUMNS) if c in header.columns)
    numeric = ("pos", *maps, *header.populations)
    frame = raw.with_columns(
        pl.col(c).alias(f"{c}{TEXT_SUFFIX}") for c in numeric
    ).with_columns(
        pl.col("pos").cast(pl.Int64),
        pl.col(*maps, *header.populations).cast(pl.Float64),
        *(
            pl.lit(None, pl.String).alias(c)
            for c in ("rsid", *LEGACY_ONLY_COLUMNS)
            if c not in raw.columns
        ),
    )
    if frame["chrom"].null_count() or frame["pos"].null_count():
        raise InputError(f"{path}: rows without a chromosome or position")
    if frame.is_empty():
        raise InputError(f"{path}: no markers")
    markers = Markers(frame=frame, format=AnnotationFormat.LINKDATAGEN, freq_allele="B")
    return markers, header
