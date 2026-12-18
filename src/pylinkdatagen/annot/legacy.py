"""Convert an original LINKDATAGEN Illumina annotation (GRCh37) to version 2.

Top-strand alleles become `allele_a`/`allele_b` with allele B frequencies, and the SNP
name stays in `id`. The probe name is not kept, though r997 prints it (entry 48 of the
register). `ref` and `alt` are empty, because an array has no reference allele.
"""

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
from pylinkdatagen.io.annotation import (
    has_rs_id,
    read_annotation,
    region_mask,
    sniff_format,
)
from pylinkdatagen.io.annotation_v2 import COLUMNS, SOURCE_SHA256_KEY, complement_text
from pylinkdatagen.io.compressed import file_sha256
from pylinkdatagen.map_order import require_map_order
from pylinkdatagen.match import complement, top_strand_alleles
from pylinkdatagen.model import (
    HAPMAP_POPULATIONS,
    TEXT_SUFFIX,
    AnnotationFormat,
    Markers,
)
from pylinkdatagen.resources.build import BuildInfo, metadata

LEGACY_BUILD = "GRCh37"


@dataclass(frozen=True)
class Dropped:
    """Counts of source rows left out of a conversion, by reason."""

    no_position: int
    no_alleles: int  # `SNP_type` not two different bases
    no_rs_id: int
    ambiguous: int  # 0 when ambiguous rows are kept


@dataclass(frozen=True)
class LegacyConversion:
    """A converted annotation with its header lines and what was left out."""

    annotation: pl.DataFrame
    meta: dict[str, str]
    dropped: Dropped


def allele_b_frequency(frame: pl.DataFrame, pop: str) -> pl.Series:
    """Allele B frequency for `pop`: 1 minus the source text, in decimal arithmetic."""
    # Text of a missing frequency (`NA`, `-`, `---`) is not a number.
    text = (
        frame.select(
            pl.when(pl.col(pop).is_not_null()).then(
                pl.col(f"{pop}{TEXT_SUFFIX}").cast(pl.String)
            )
        )
        .to_series()
        .alias(pop)
    )
    exact = {
        value: float(complement_text(value)) for value in text.drop_nulls().unique()
    }
    return text.replace_strict(exact, default=None, return_dtype=pl.Float64).alias(pop)


def version2_rows(markers: Markers) -> pl.DataFrame:
    """Version-2 columns for every legacy row, null alleles if `snp_type` is unreadable."""
    alleles = top_strand_alleles(markers)
    return markers.frame.with_columns(
        pl.Series("allele_a", alleles["first"]),
        pl.Series("allele_b", alleles["second"]),
        pl.lit(None, pl.String).alias("ref"),
        pl.lit(None, pl.String).alias("alt"),
        pl.col("id").alias("rsid"),
        *(allele_b_frequency(markers.frame, p) for p in HAPMAP_POPULATIONS),
    ).select(*COLUMNS, "snp_type", *HAPMAP_POPULATIONS)


def require_a_first(rows: pl.DataFrame) -> None:
    """Stop on an unambiguous SNP whose first Top-strand allele is not A.

    A FinalReport Top call could never match it. Ambiguous SNPs have no strand rule.
    """
    broken = rows.filter(~is_ambiguous() & (pl.col("allele_a") != "A"))
    if broken.height:
        snp, snp_type = broken.select("id", "snp_type").row(0)
        raise InputError(
            f"Legacy Illumina SNP {snp} ({snp_type}) does not have A as its first "
            "Top-strand allele, so a FinalReport call could not be matched to it. "
            "Check the annotation file."
        )


def require_unique_ids(rows: pl.DataFrame) -> None:
    """Stop on a repeated marker ID, before any row is dropped for ambiguity."""
    repeated = Markers(rows, AnnotationFormat.LINKDATAGEN).duplicate_id()
    if repeated is not None:
        raise InputError(f"marker ID {repeated} repeats")


def is_ambiguous() -> pl.Expr:
    return pl.col("allele_b") == complement(pl.col("allele_a"))


def convert_markers(
    markers: Markers, *, keep_ambiguous: bool = False
) -> tuple[pl.DataFrame, Dropped]:
    """Version-2 rows (by chromosome, position, ID) and counts of rows dropped."""
    if markers.format is not AnnotationFormat.ILLUMINA_LEGACY:
        raise InputError(
            "Only legacy Illumina annotations (annot*.txt with an SNP_type column) "
            f"can be converted, not the {markers.format} layout."
        )
    all_rows = version2_rows(markers)
    rows = all_rows.filter(has_rs_id())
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
    require_unique_ids(typed)
    require_a_first(run_rows(typed))
    kept = typed if keep_ambiguous else typed.filter(~is_ambiguous())
    # Other chromosomes are sorted by name so that each stays in one block.
    ordered = kept.drop("snp_type").sort(
        chromosome_rank(pl.col("chrom")), "chrom", "pos", "id", maintain_order=True
    )
    dropped = Dropped(
        no_rs_id=all_rows.height - rows.height,
        no_position=rows.height - positioned.height,
        no_alleles=positioned.height - typed.height,
        ambiguous=typed.height - kept.height,
    )
    return ordered, dropped


def header_lines(
    path: Path, *, sha256: str, keep_ambiguous: bool, no_rs_id: int
) -> dict[str, str]:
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
            meta[SOURCE_SHA256_KEY] = sha256
            meta["ambiguous"] = "kept" if keep_ambiguous else "dropped"
            meta["non_rs_dropped"] = str(no_rs_id)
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
    """Stop on a frequency out of range or a bad genetic map."""
    check_frequencies(annotation, source)
    require_map_order(run_rows(annotation), source)


def check_frequencies(annotation: pl.DataFrame, source: str) -> None:
    """Stop on a frequency outside 0 to 1, as r997's legacy reader does."""
    for pop in HAPMAP_POPULATIONS:
        bad = annotation.filter(~pl.col(pop).is_between(0, 1))
        if bad.height:
            raise InputError(
                f"{source}: allele frequency out of 0 to 1 range for marker "
                f"{bad['id'][0]} in {pop}. Possible error with annotation file."
            )


def run_rows(annotation: pl.DataFrame) -> pl.DataFrame:
    """Keep the rows that `run` can check: autosomes and non-PAR X with a frequency."""
    par = region_mask({"X": list(pseudoautosomal_regions(LEGACY_BUILD))})
    has_frequency = pl.any_horizontal(pl.col(HAPMAP_POPULATIONS).is_not_null())
    return annotation.filter(
        pl.col("chrom").is_in(AUTOSOMES_AND_X) & ~par & has_frequency
    )


def convert_legacy(path: Path, *, keep_ambiguous: bool = False) -> LegacyConversion:
    """Read a legacy Illumina annotation and convert it to version 2."""
    try:
        sha256 = file_sha256(path)
    except OSError as error:
        raise InputError(f"{path}: cannot read the file: {error}") from error
    annotation, dropped = convert_markers(
        read_legacy(path), keep_ambiguous=keep_ambiguous
    )
    if annotation.is_empty():
        raise InputError(f"{path}: no markers left to convert")
    check_converted(annotation, str(path))
    return LegacyConversion(
        annotation=annotation,
        meta=header_lines(
            path,
            sha256=sha256,
            keep_ambiguous=keep_ambiguous,
            no_rs_id=dropped.no_rs_id,
        ),
        dropped=dropped,
    )
