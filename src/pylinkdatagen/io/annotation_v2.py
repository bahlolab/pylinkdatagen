"""Read and write linkdatagen annotation files (format version 2).

These are gzipped TSVs with `##key=value` provenance lines, a `#`-prefixed column
line, and per-population frequencies of allele B. Markers are keyed by
`chrom:pos:ref:alt`.
"""

from collections.abc import Collection, Mapping
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path

import polars as pl

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.compressed import open_text, read_tsv_blocks
from pylinkdatagen.io.output import write_text
from pylinkdatagen.model import TEXT_SUFFIX, AnnotationFormat, Markers

VERSION = "2"
"""Version written in the `##linkdatagen_annotation` header line."""
MAGIC = "##linkdatagen_annotation="
SUPPORTED_VERSIONS = (VERSION,)
COLUMNS = ("chrom", "pos", "id", "rsid", "ref", "alt", "allele_a", "allele_b", "cm")
"""Fixed columns, in file order; sex-specific maps and population frequencies follow."""
SEX_MAP_COLUMNS = ("cm_male", "cm_female")
"""Optional sex-specific genetic positions, after `cm`."""
MAP_COLUMNS = ("cm", *SEX_MAP_COLUMNS)
REQUIRED_COLUMNS = ("chrom", "pos", "id", "ref", "alt", "allele_a", "allele_b", "cm")
MAP_DECIMALS = 6
LEGACY_ONLY_COLUMNS = ("snp_type", "strand", "topbot")


@dataclass(frozen=True)
class AnnotationHeader:
    """Provenance lines and population columns of an annotation file."""

    meta: dict[str, str]
    columns: tuple[str, ...]
    populations: tuple[str, ...]
    lines: int
    """Lines before the data: the `##` lines plus the column line."""


def read_header(path: Path) -> AnnotationHeader:
    """Parse the `##` lines and the `#` column line."""
    meta: dict[str, str] = {}
    lines = 0
    with open_text(path) as handle:
        for line in handle:
            lines += 1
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
    return AnnotationHeader(meta=meta, columns=columns, populations=pops, lines=lines)


def read_annotation_v2(
    path: Path, text_populations: Collection[str] | None = None
) -> tuple[Markers, AnnotationHeader]:
    """Read a version-2 annotation into `Markers` with allele-B frequencies.

    Positions, the genetic position and the frequencies of `text_populations` are also
    kept as read (`<column>_text`), for tables that print them exactly. When it is
    None, every population keeps its text copy. The other populations and the
    sex-specific maps are kept as numbers only, which is all a run needs of them, and
    which saves most of the memory of a genome-wide file. The file is parsed in
    blocks, as `read_tsv_blocks` does.
    """
    header = read_header(path)
    maps = tuple(c for c in MAP_COLUMNS if c in header.columns)
    if text_populations is None:
        texts = frozenset(header.populations)
    elif isinstance(text_populations, str):
        texts = frozenset((text_populations,))
    else:
        texts = frozenset(text_populations)
    kept = tuple(p for p in header.populations if p in texts)
    numbers_only = {
        *SEX_MAP_COLUMNS,
        *(p for p in header.populations if p not in kept),
    } & set(header.columns)
    schema: dict[str, pl.DataType | type[pl.DataType]] = {
        c: pl.Float64 if c in numbers_only else pl.String for c in header.columns
    }
    numeric = ("pos", "cm", *kept)

    def convert(block: pl.DataFrame) -> pl.DataFrame:
        return block.with_columns(
            pl.col(numeric).name.suffix(TEXT_SUFFIX)
        ).with_columns(
            pl.col("pos").cast(pl.Int64),
            pl.col(*maps, *kept).cast(pl.Float64),
            *(
                pl.lit(None, pl.String).alias(c)
                for c in ("rsid", *LEGACY_ONLY_COLUMNS)
                if c not in header.columns
            ),
        )

    frame = read_tsv_blocks(
        path,
        skip_lines=header.lines,
        schema=schema,
        null_values=["NA", ""],
        convert=convert,
    )
    if frame["chrom"].null_count() or frame["pos"].null_count():
        raise InputError(f"{path}: rows without a chromosome or position")
    if frame.is_empty():
        raise InputError(f"{path}: no markers")
    markers = Markers(frame=frame, format=AnnotationFormat.LINKDATAGEN, freq_allele="B")
    return markers, header


def annotation_populations(annotation: pl.DataFrame) -> list[str]:
    """Population frequency columns: those after the fixed and map columns."""
    fixed = (*COLUMNS, *SEX_MAP_COLUMNS)
    return [c for c in annotation.columns if c not in fixed]


def format_header(meta: Mapping[str, str]) -> str:
    """The `##key=value` lines, magic line first, ending with the `#` column marker."""
    lines = [f"{MAGIC}{VERSION}", *(f"##{k}={v}" for k, v in meta.items())]
    return "\n".join(lines) + "\n#"


def complement_text(text: str) -> str:
    """1 minus a decimal frequency, as plain decimal text without trailing zeros and
    with no rounding (`0.042` gives `0.958`, and `1.0` gives `0`).

    The complement is taken from the text with decimal arithmetic, so no float
    rounding enters. The text itself is exact for any number of decimals.
    """
    return format((Decimal(1) - Decimal(text)).normalize(), "f")


def write_annotation_v2(
    path: Path,
    annotation: pl.DataFrame,
    meta: Mapping[str, str],
    *,
    round_frequencies: bool = True,
) -> None:
    """Write gzipped TSV: the header, `#`-prefixed column names, then the rows.

    Genetic positions are rounded to `MAP_DECIMALS`, and so are frequencies unless
    `round_frequencies` is false, which writes them at full precision. Nulls are NA.
    """
    pops = annotation_populations(annotation)
    maps = [c for c in MAP_COLUMNS if c in annotation.columns]
    rounded = [*maps, *pops] if round_frequencies else maps
    body = annotation.with_columns(pl.col(rounded).round(MAP_DECIMALS))
    text = format_header(meta) + body.write_csv(separator="\t", null_value="NA")
    write_text(path, text, compress=True)
