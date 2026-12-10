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
from pylinkdatagen.chromosomes import AUTOSOMES_AND_X
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.annotation import read_annotation
from pylinkdatagen.io.annotation_v2 import COLUMNS, write_annotation_v2
from pylinkdatagen.match import top_strand_alleles
from pylinkdatagen.model import HAPMAP_POPULATIONS, AnnotationFormat, Markers
from pylinkdatagen.resources.build import BuildInfo, metadata

LEGACY_BUILD = "GRCh37"
AMBIGUOUS = ("A/T", "T/A", "C/G", "G/C")
"""SNP types whose Top-strand alleles do not tell which strand the frequency is on."""


@dataclass(frozen=True)
class LegacyConversion:
    """A converted annotation with its header lines and what was left out."""

    annotation: pl.DataFrame
    meta: dict[str, str]
    no_position: int
    """Rows without a chromosome or position."""
    no_alleles: int
    """Rows whose `SNP_type` is not two bases, such as insertion/deletion SNPs."""
    ambiguous: int
    """A/T and C/G rows left out, when asked; otherwise 0."""


def file_sha256(path: Path) -> str:
    """The SHA-256 of a file, as hex."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(1 << 20):
            digest.update(block)
    return digest.hexdigest()


def chromosome_rank() -> pl.Expr:
    """Sort key: chromosomes 1 to 22 and X, then any others."""
    rank = {c: i for i, c in enumerate(AUTOSOMES_AND_X)}
    return pl.col("chrom").replace_strict(
        rank, default=len(rank), return_dtype=pl.Int32
    )


def version2_rows(markers: Markers) -> pl.DataFrame:
    """Version-2 columns, plus `snp_type`, for every legacy row.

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
    ).select(*COLUMNS, "snp_type", *HAPMAP_POPULATIONS)


def convert_markers(
    markers: Markers, *, drop_ambiguous: bool = False
) -> tuple[pl.DataFrame, int, int, int]:
    """Version-2 rows from legacy Illumina markers, with counts of rows dropped.

    Returns the rows, then the counts of rows without a position, without two
    alleles, and ambiguous (counted only when `drop_ambiguous`). The rows keep one row
    per legacy row otherwise, ordered by chromosome and position.
    """
    if markers.format is not AnnotationFormat.ILLUMINA_LEGACY:
        raise InputError(
            "Only legacy Illumina annotations (annot*.txt with an SNP_type column) "
            f"can be converted, not the {markers.format} layout."
        )
    rows = version2_rows(markers)
    positioned = rows.filter(
        pl.col("chrom").is_not_null() & pl.col("pos").is_not_null()
    )
    typed = positioned.filter(
        pl.col("allele_a").is_not_null() & pl.col("allele_b").is_not_null()
    )
    is_ambiguous = pl.col("snp_type").is_in(AMBIGUOUS)
    kept = typed.filter(~is_ambiguous) if drop_ambiguous else typed
    ordered = kept.drop("snp_type").sort(chromosome_rank(), "pos", maintain_order=True)
    return (
        ordered,
        rows.height - positioned.height,
        positioned.height - typed.height,
        typed.height - kept.height,
    )


def header_lines(path: Path) -> dict[str, str]:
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
    return meta


def convert_legacy(path: Path, *, drop_ambiguous: bool = False) -> LegacyConversion:
    """Read a legacy Illumina annotation and convert it to version 2."""
    markers, _ = read_annotation(path)
    annotation, no_position, no_alleles, ambiguous = convert_markers(
        markers, drop_ambiguous=drop_ambiguous
    )
    if annotation.is_empty():
        raise InputError(f"{path}: no markers left to convert")
    return LegacyConversion(
        annotation=annotation,
        meta=header_lines(path),
        no_position=no_position,
        no_alleles=no_alleles,
        ambiguous=ambiguous,
    )


def write_legacy_conversion(path: Path, conversion: LegacyConversion) -> None:
    """Write the converted annotation as deterministic gzip."""
    write_annotation_v2(path, conversion.annotation, conversion.meta)
