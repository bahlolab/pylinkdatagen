"""Convert an original LINKDATAGEN Illumina annotation (GRCh37) to version 2.

The legacy files give each SNP's `SNP_type` (such as `T/G`) and the frequency of its
first allele. The Top-strand alleles that a FinalReport reports are those of
`SNP_type`, complemented when they are out of alphabetical order, which is what
`match.top_strand_alleles` does for r997. The version-2 file stores those Top-strand
alleles as `allele_a` and `allele_b` (alphabetical, so allele A is the one the legacy
frequency describes) and the frequencies of allele B. The SNP name stays in `id` and the
rs name in `rsid` too (the probe name is not kept, and r997 prints it in most outputs, entry 48 of the register), so a FinalReport's `SNP Name` matches `id` as it does for r997.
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
from pylinkdatagen.io.annotation import (
    has_rs_id,
    read_annotation,
    region_mask,
    sniff_format,
)
from pylinkdatagen.io.annotation_v2 import COLUMNS, complement_text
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
    """Rows without a chromosome or position."""
    no_alleles: int
    """Rows whose `SNP_type` is not two different bases, such as indels or `G/G`."""
    no_rs_id: int
    """Rows whose ID r997 would not keep (not rs-like), such as `cnvi` probes."""
    ambiguous: int
    """Strand-ambiguous A/T and C/G rows left out; 0 when they are kept."""


@dataclass(frozen=True)
class LegacyConversion:
    """A converted annotation with its header lines and what was left out."""

    annotation: pl.DataFrame
    meta: dict[str, str]
    dropped: Dropped


def file_sha256(path: Path) -> str:
    """The SHA-256 of a file, as hex."""
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def allele_b_frequency(frame: pl.DataFrame, pop: str) -> pl.Series:
    """The frequency of allele B for `pop`: 1 minus the source text, with no rounding.

    The complement comes from the text with decimal arithmetic, so no float rounding
    enters. The column holds floats, so the value is exact to float precision (15
    significant digits, which the shortest float text keeps); the file then holds the
    shortest text of that float.
    """
    # Text of a missing frequency (`NA`, `-`, `---`) is not a number; keep only the rest.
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
        pl.col("id").alias("rsid"),
        *(allele_b_frequency(markers.frame, p) for p in HAPMAP_POPULATIONS),
    ).select(*COLUMNS, "snp_type", *HAPMAP_POPULATIONS)


def require_a_first(rows: pl.DataFrame) -> None:
    """Stop on an unambiguous SNP whose first Top-strand allele is not A.

    Illumina's Top strand puts A first for A/C and A/G SNPs, and r997 stops on a legacy
    SNP that breaks this, since a FinalReport's Top call could never match it
    (`match.check_unambiguous`). Strand-ambiguous SNPs are not checked: r997 drops them
    by default, and the rule does not say which strand they are on.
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
    """Rows whose alleles are each other's complement (A/T and C/G)."""
    return pl.col("allele_b") == complement(pl.col("allele_a"))


def convert_markers(
    markers: Markers, *, keep_ambiguous: bool = False
) -> tuple[pl.DataFrame, Dropped]:
    """Version-2 rows from legacy Illumina markers, with counts of rows dropped.

    The rows are ordered by chromosome, position and ID.
    """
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
    # The order `run` and `annot build` write: chromosome, position, then ID. Other
    # chromosomes are sorted by name so that each stays in one block.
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
            meta["source_sha256"] = sha256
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
    """The rows `linkdatagen run` can check: autosomes and X outside the X PARs, with a
    frequency in at least one population (`run` keeps only rows with one in `--pop`)."""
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
