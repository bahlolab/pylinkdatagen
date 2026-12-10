"""Convert an original LINKDATAGEN Illumina annotation (GRCh37) to version 2.

The legacy files give each SNP's `SNP_type` (such as `T/G`) and the frequency of its
first allele. The Top-strand alleles that a FinalReport reports are those of
`SNP_type`, complemented when they are out of alphabetical order, which is what
`match.top_strand_alleles` does for r997. The version-2 file stores those Top-strand
alleles as `allele_a` and `allele_b` (alphabetical, so allele A is the one the legacy
frequency describes) and the frequencies of allele B. The SNP name stays in `id` and the
probe name in `rsid`, so a FinalReport's `SNP Name` matches `id` as it does for r997.
`ref` and `alt` are empty, because an array annotation has no reference allele.
"""

import hashlib
from dataclasses import dataclass
from pathlib import Path

import polars as pl

from pylinkdatagen import tool_version
from pylinkdatagen.chromosomes import (
    AUTOSOMES_AND_X,
    chromosome_rank,
    pseudoautosomal_regions,
)
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.annotation import read_annotation, region_mask, sniff_format
from pylinkdatagen.io.annotation_v2 import COLUMNS, write_annotation_v2
from pylinkdatagen.map_order import require_map_order
from pylinkdatagen.match import complement, top_strand_alleles
from pylinkdatagen.model import HAPMAP_POPULATIONS, AnnotationFormat, Markers
from pylinkdatagen.resources.build import BuildInfo, metadata

LEGACY_BUILD = "GRCh37"


@dataclass(frozen=True)
class LegacyConversion:
    """A converted annotation with its header lines and what was left out."""

    annotation: pl.DataFrame
    meta: dict[str, str]
    no_position: int
    """Rows without a chromosome or position."""
    no_alleles: int
    """Rows whose `SNP_type` is not two different bases, such as insertion/deletion SNPs or `G/G`."""
    ambiguous: int
    """Strand-ambiguous A/T and C/G rows left out; 0 when they are kept."""


def file_sha256(path: Path) -> str:
    """The SHA-256 of a file, as hex."""
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def version2_rows(markers: Markers) -> pl.DataFrame:
    """Version-2 columns for every legacy row.

    Alleles that cannot be read from `snp_type` are null. Frequencies become those
    of allele B.
    """
    alleles = top_strand_alleles(markers)
    return markers.frame.with_columns(
        pl.Series("allele_a", alleles["first"]),
        pl.Series("allele_b", alleles["second"]),
        pl.lit(None, pl.String).alias("ref"),
        pl.lit(None, pl.String).alias("alt"),
        *((1 - pl.col(p)).alias(p) for p in HAPMAP_POPULATIONS),
    ).select(*COLUMNS, *HAPMAP_POPULATIONS)


def is_ambiguous() -> pl.Expr:
    """Rows whose alleles are each other's complement (A/T and C/G)."""
    return pl.col("allele_b") == complement(pl.col("allele_a"))


def convert_markers(
    markers: Markers, *, keep_ambiguous: bool = False
) -> tuple[pl.DataFrame, int, int, int]:
    """Version-2 rows from legacy Illumina markers, with counts of rows dropped.

    Returns the rows, then the counts of rows without a position, without two
    alleles, and strand-ambiguous (counted only when dropped). The rows are ordered
    by chromosome and position.
    """
    if markers.format is not AnnotationFormat.ILLUMINA_LEGACY:
        raise InputError(
            "Only legacy Illumina annotations (annot*.txt with an SNP_type column) "
            f"can be converted, not the {markers.format} layout."
        )
    rows = version2_rows(markers)
    positioned = rows.filter(
        pl.col("chrom").is_not_null()
        & (pl.col("chrom") != "0")
        & pl.col("pos").is_not_null()
        & (pl.col("pos") != 0)
    )
    typed = positioned.filter(
        pl.col("allele_a").is_not_null()
        & pl.col("allele_b").is_not_null()
        & (pl.col("allele_a") != pl.col("allele_b"))
    )
    kept = typed if keep_ambiguous else typed.filter(~is_ambiguous())
    # The order `run` and `annot build` write: chromosome, position, then ID. Other
    # chromosomes are sorted by name so that each stays in one block.
    ordered = kept.sort(
        chromosome_rank(pl.col("chrom")), "chrom", "pos", "id", maintain_order=True
    )
    return (
        ordered,
        rows.height - positioned.height,
        positioned.height - typed.height,
        typed.height - kept.height,
    )


def header_lines(path: Path, *, keep_ambiguous: bool) -> dict[str, str]:
    """Provenance of a converted file: build, maps, source name and checksum."""
    info = BuildInfo(
        build=LEGACY_BUILD,
        panel=f"LINKDATAGEN Illumina chip annotation {path.name}",
        genetic_map="HapMap II, as in the source file",
        frequencies="HapMap, as in the source file",
        tool=tool_version(),
    )
    meta: dict[str, str] = {}
    for key, value in metadata(info, HAPMAP_POPULATIONS).items():
        meta[key] = value
        if key == "panel":
            meta["source"] = path.name
            meta["source_sha256"] = file_sha256(path)
            meta["ambiguous"] = "kept" if keep_ambiguous else "dropped"
    return meta


def read_legacy(path: Path) -> Markers:
    """Read a legacy annotation, turning parse failures into `InputError`."""
    try:
        if sniff_format(path) is AnnotationFormat.LINKDATAGEN:
            raise InputError(f"{path} is already a version-2 annotation.")
        markers, _ = read_annotation(path)
    except (pl.exceptions.PolarsError, UnicodeDecodeError, OSError) as error:
        raise InputError(
            f"{path}: cannot read as a legacy annotation: {error}"
        ) from error
    return markers


def check_converted(annotation: pl.DataFrame, source: str) -> None:
    """Stop on a repeated ID, or a genetic map that fails on autosomes and X."""
    ids = annotation["id"]
    if ids.is_null().any() or (ids.str.strip_chars() == "").any():
        raise InputError(f"{source}: a marker has no ID")
    if (
        repeated := Markers(annotation, AnnotationFormat.LINKDATAGEN).duplicate_id()
    ) is not None:
        raise InputError(f"{source}: marker ID {repeated} repeats")
    require_map_order(run_rows(annotation), source)


def run_rows(annotation: pl.DataFrame) -> pl.DataFrame:
    """The rows `linkdatagen run` checks: autosomes and X outside the X PARs."""
    par = region_mask({"X": list(pseudoautosomal_regions(LEGACY_BUILD))})
    return annotation.filter(pl.col("chrom").is_in(AUTOSOMES_AND_X) & ~par)


def convert_legacy(path: Path, *, keep_ambiguous: bool = False) -> LegacyConversion:
    """Read a legacy Illumina annotation and convert it to version 2."""
    annotation, no_position, no_alleles, ambiguous = convert_markers(
        read_legacy(path), keep_ambiguous=keep_ambiguous
    )
    if annotation.is_empty():
        raise InputError(f"{path}: no markers left to convert")
    check_converted(annotation, str(path))
    return LegacyConversion(
        annotation=annotation,
        meta=header_lines(path, keep_ambiguous=keep_ambiguous),
        no_position=no_position,
        no_alleles=no_alleles,
        ambiguous=ambiguous,
    )


def write_legacy_conversion(path: Path, conversion: LegacyConversion) -> None:
    """Write the converted annotation as deterministic gzip."""
    write_annotation_v2(path, conversion.annotation, conversion.meta)
