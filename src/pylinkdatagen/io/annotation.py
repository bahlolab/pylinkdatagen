"""Legacy LINKDATAGEN annotation files, read into `Markers`.

Three layouts, each from an r997 reader in linkdatagen.pl: Affymetrix
(`read_in_annot_affy`, L2528-2629), legacy Illumina (`read_in_annot_illumina_legacy`,
L2202-2331) and the universal MPS/Illumina format (`read_in_annot_mps_illuminaSNP`,
L2343-2518). Files are read whole; r997's per-line keep rules and filters are separate
functions applied afterwards. The layout is detected from the file content rather than
from `-chip`, which fixes bug 28, and an empty result is an error for every layout
(bug 8).
"""

import re
import warnings
from dataclasses import dataclass
from pathlib import Path

import polars as pl

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.annotation_v2 import MAGIC
from pylinkdatagen.io.compressed import csv_source, open_text, read_text
from pylinkdatagen.model import (
    HAPMAP_POPULATIONS,
    TEXT_SUFFIX,
    AnnotationFormat,
    Markers,
)

REVISION = 997
"""The r997 revision number, checked against a universal file's minimum revision."""

CHIPS = {
    "a": ("50KXba", "50KHind", "250KSty", "250KNsp", "5", "6", "500KNspSty"),
    "i": ("370", "610", "660", "Cyto12", "OmniEx", "1m", "HapMap2U", "HapMap3U"),
    "m": ("HapMap2U", "HapMap3U"),
}
HAPMAP2_POPULATIONS = ("CEU", "CHB", "JPT", "YRI")
# 0-based file column of the first (CEU) frequency, for r997's -popCol.
FIRST_FREQ_COLUMN = {
    AnnotationFormat.AFFY: 6,
    AnnotationFormat.ILLUMINA_LEGACY: 7,
    AnnotationFormat.UNIVERSAL: 8,
}
AFFY_COLUMNS = (
    "id",
    "rsid",
    "chrom",
    "strand",
    "cm",
    "pos",
    *HAPMAP_POPULATIONS,
)
ILLUMINA_LEGACY_COLUMNS = (
    "rsid",
    "id",
    "chrom",
    "strand",
    "cm",
    "pos",
    "snp_type",
    *HAPMAP_POPULATIONS,
)
UNIVERSAL_COLUMNS = {
    "rs_name": "id",
    "Chrom": "chrom",
    "Strand": "strand",
    "TOPBOT": "topbot",
    "deCODE_genetic_map_position": "cm",
    "physical_position_build37": "pos",
    "A": "allele_a",
    "B": "allele_b",
}
# Columns also kept as read, so tables can print them as r997 does.
TEXT_COLUMNS = ("pos", "cm", *HAPMAP_POPULATIONS)
MARKER_COLUMNS = (
    "id",
    "rsid",
    "chrom",
    "pos",
    "cm",
    "allele_a",
    "allele_b",
    "snp_type",
    "strand",
    "topbot",
    *HAPMAP_POPULATIONS,
    *(f"{c}{TEXT_SUFFIX}" for c in TEXT_COLUMNS),
)
NULL_TOKENS = ("---",)
WHOLE_CHROMOSOME = (0, 999999999)
REGION = r"(?:chr)?([1-9]|1[0-9]|2[0-2]|[XYM])"

Regions = dict[str, list[tuple[int, int]]]


@dataclass(frozen=True)
class AnnotationReport:
    """Counts r997 reports while reading an annotation file."""

    total_lines: int


def annotation_path(data: str, chip: int, annot_dir: Path) -> Path:
    """The annotation file r997 uses for `-data` and `-chip`."""
    names = CHIPS[data]
    if not 1 <= chip <= len(names):
        allowed = ", ".join(str(i) for i in range(1, len(names)))
        raise InputError(
            f"If -data {data} is specified, then -chip must be {allowed} or {len(names)}."
        )
    return annot_dir / f"annot{names[chip - 1]}.txt"


def sniff_format(path: Path) -> AnnotationFormat:
    """Detect an annotation layout from the file's first lines."""
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(MAGIC):
                return AnnotationFormat.LINKDATAGEN
            if line.startswith("# Minimum LINKDATAGEN revision"):
                return AnnotationFormat.UNIVERSAL
            if line.startswith("#"):
                if line.startswith("#Probe_set_ID"):
                    return AnnotationFormat.AFFY
                continue
            fields = line.split()
            if fields[:1] == ["Probe_set_ID"] and "SNP_type" in fields:
                return AnnotationFormat.ILLUMINA_LEGACY
            if fields[:1] == ["Probe_set_ID"]:
                return AnnotationFormat.AFFY
            break
    raise InputError(
        "Input annotation file not recognised as valid, being neither the June 2011 "
        "or newer formats."
    )


def read_annotation(path: Path) -> tuple[Markers, AnnotationReport]:
    """Read any legacy annotation file, unfiltered, in file order."""
    match sniff_format(path):
        case AnnotationFormat.AFFY:
            return read_affy(path)
        case AnnotationFormat.ILLUMINA_LEGACY:
            return read_illumina_legacy(path)
        case AnnotationFormat.UNIVERSAL:
            return read_universal(path)
        case AnnotationFormat.LINKDATAGEN:
            raise InputError(
                f"{path} is a version-2 annotation; use read_annotation_v2."
            )


def read_fixed_columns(path: Path, columns: tuple[str, ...]) -> pl.DataFrame:
    """Read a tab-separated file with a discarded first line and known columns."""
    frame = pl.read_csv(
        csv_source(path),
        separator="\t",
        has_header=False,
        skip_rows=1,
        infer_schema=False,
        quote_char=None,
        truncate_ragged_lines=False,
    )
    if frame.width != len(columns):
        raise InputError(
            f"Annotation file {path} has {frame.width} columns; expected {len(columns)}."
        )
    return frame.rename(dict(zip(frame.columns, columns, strict=True)))


def to_markers(frame: pl.DataFrame, fmt: AnnotationFormat) -> Markers:
    """Give raw string columns the `Markers` schema; unparsable numbers become null.

    Numeric columns are also kept as read, with frequencies as categoricals since
    they take few distinct values.
    """
    numbers = [pl.col("pos").cast(pl.Int64, strict=False)]
    numbers += [
        pl.col(c).cast(pl.Float64, strict=False) for c in ("cm", *HAPMAP_POPULATIONS)
    ]
    absent = [
        pl.lit(None, pl.String).alias(c)
        for c in MARKER_COLUMNS
        if c not in frame.columns
    ]
    texts = [pl.col("pos", "cm").name.suffix(TEXT_SUFFIX)]
    texts += [
        pl.col(pop).cast(pl.Categorical).name.suffix(TEXT_SUFFIX)
        for pop in HAPMAP_POPULATIONS
    ]
    frame = (
        frame.with_columns(*absent)
        .with_columns(*texts)
        .with_columns(
            pl.col("chrom").str.strip_prefix("chr").replace(NULL_TOKENS, None),
            *numbers,
        )
        .select(MARKER_COLUMNS)
    )
    return Markers(frame=frame, format=fmt)


def read_affy(path: Path) -> tuple[Markers, AnnotationReport]:
    """Read an Affymetrix `annot*.txt` file (r997 `read_in_annot_affy`)."""
    frame = read_fixed_columns(path, AFFY_COLUMNS)
    report = AnnotationReport(total_lines=frame.height)
    return to_markers(frame, AnnotationFormat.AFFY), report


def read_illumina_legacy(path: Path) -> tuple[Markers, AnnotationReport]:
    """Read a legacy Illumina `annot*.txt` file (r997 `read_in_annot_illumina_legacy`)."""
    frame = read_fixed_columns(path, ILLUMINA_LEGACY_COLUMNS)
    report = AnnotationReport(total_lines=frame.height)
    return to_markers(frame, AnnotationFormat.ILLUMINA_LEGACY), report


def read_comment_block(path: Path) -> list[str]:
    """The leading `#` lines of a universal annotation file."""
    comments = []
    with open_text(path) as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            comments.append(line.rstrip("\r\n"))
    return comments


def check_revision(comments: list[str]) -> None:
    """Raise if the file needs a newer LINKDATAGEN revision than r997."""
    for line in comments:
        found = re.fullmatch(r"# Minimum LINKDATAGEN revision: (\d+)", line)
        if found and int(found[1]) > REVISION:
            raise InputError(
                "Annotation file is requires newer revision of LINKDATAGEN. "
                f"(Revision {found[1]} required, but have {REVISION})"
            )


def universal_columns(header: list[str]) -> dict[str, str]:
    """Map a universal file's header names to `Markers` columns."""
    renames = {
        name: column for name, column in UNIVERSAL_COLUMNS.items() if name in header
    }
    missing = [name for name in UNIVERSAL_COLUMNS if name not in header]
    for pop in HAPMAP_POPULATIONS:
        for name in (pop, f"allele_frequencies_{pop}"):
            if name in header:
                renames[name] = pop
    if missing:
        raise InputError(
            "Unable to match column indices in annotation file. The file may be "
            f"corrupted.\nMissing columns: {', '.join(missing)}"
        )
    return renames


def read_universal(path: Path) -> tuple[Markers, AnnotationReport]:
    """Read a universal MPS/Illumina file (r997 `read_in_annot_mps_illuminaSNP`)."""
    comments = read_comment_block(path)
    check_revision(comments)
    frame = pl.read_csv(
        csv_source(path),
        separator="\t",
        skip_rows=len(comments),
        infer_schema=False,
        quote_char=None,
    )
    frame = frame.rename(universal_columns(frame.columns))
    frame = frame.with_columns(rsid=pl.col("id"))
    report = AnnotationReport(total_lines=len(comments) + 1 + frame.height)
    return to_markers(frame, AnnotationFormat.UNIVERSAL), report


def population_column(
    fmt: AnnotationFormat, pop: str | None = None, pop_col: int | None = None
) -> str:
    """The frequency column for `-pop` or `-popCol` (1-based file column); CEU by default."""
    if pop is not None and pop_col is not None:
        raise InputError("Options -popCol and -pop are mutually exclusive.")
    if pop_col is not None:
        index = pop_col - 1 - FIRST_FREQ_COLUMN[fmt]
        if not 0 <= index < len(HAPMAP_POPULATIONS):
            raise InputError(f"-popCol {pop_col} is not a frequency column.")
        return HAPMAP_POPULATIONS[index]
    if pop is None:
        return "CEU"
    if pop not in HAPMAP_POPULATIONS:
        raise InputError(f"The population {pop} is not known by LINKDATAGEN")
    return pop


def check_hapmap2_population(path: Path, pop: str) -> None:
    """HapMap2 universal files only have CEU, CHB, JPT and YRI frequencies."""
    if "annotHapMap2" in path.name and pop not in HAPMAP2_POPULATIONS:
        raise InputError(
            "For MPS data, currently the only choice is the CEU, CHB, JPT or YRI for "
            "HapMap2 data."
        )


def usable(markers: Markers, pop: str) -> Markers:
    """Keep rows r997 accepts for population `pop`, by its per-layout rule.

    Every layout needs a frequency. Affymetrix also needs chromosome, cM and
    position; legacy Illumina needs an rs-like ID; universal rows on the reverse
    strand are dropped with a warning.
    """
    frame = markers.frame
    keep = pl.col(pop).is_not_null()
    match markers.format:
        case AnnotationFormat.AFFY:
            keep &= pl.all_horizontal(pl.col("chrom", "cm", "pos").is_not_null())
        case AnnotationFormat.ILLUMINA_LEGACY:
            keep &= pl.col("id").str.contains(r"[rs]\d")
        case AnnotationFormat.UNIVERSAL:
            reverse = frame.filter(keep & (pl.col("strand") == "-")).height
            if reverse:
                warnings.warn(
                    f"Dropped {reverse} annotation SNPs on the reverse strand.",
                    stacklevel=2,
                )
            keep &= pl.col("strand") != "-"
    frame = frame.filter(keep)
    return Markers(frame=frame, format=markers.format, freq_allele=markers.freq_allele)


def check_frequency_range(frame: pl.DataFrame, pop: str) -> None:
    """Raise on a frequency outside [0, 1], checking only rows that passed the filters."""
    out_of_range = frame.filter(~pl.col(pop).is_between(0, 1))
    if out_of_range.height:
        raise InputError(
            f"Allele frequency out of 0 to 1 range: {out_of_range[pop][0]}. "
            "Possible error with annotation file."
        )


def parse_regions(spec: str) -> Regions:
    """Parse comma-separated `-regions` such as `1,chr5:100-2000,X`."""
    regions: Regions = {}
    for item in spec.split(","):
        if found := re.fullmatch(rf"{REGION}:(\d+)-(\d+)", item):
            regions.setdefault(found[1], []).append((int(found[2]), int(found[3])))
        elif found := re.fullmatch(REGION, item):
            regions.setdefault(found[1], []).append(WHOLE_CHROMOSOME)
        else:
            raise InputError(
                f'Unrecognised format of region "{item}" from command-line region(s): {spec}'
            )
    return regions


def read_regions_file(path: Path) -> Regions:
    """Read a `-regionsFile`: one `chrom start end` or `chrom` per line."""
    regions: Regions = {}
    for line in read_text(path).splitlines():
        if found := re.fullmatch(rf"{REGION}(?:\s+|:)(\d+)(?:\s+|-)(\d+)\s*", line):
            regions.setdefault(found[1], []).append((int(found[2]), int(found[3])))
        elif found := re.fullmatch(rf"{REGION}\s*", line):
            regions.setdefault(found[1], []).append(WHOLE_CHROMOSOME)
        else:
            raise InputError(
                f'Unrecognised format of region "{line}" from regionsFile: {path}'
            )
    return regions


def in_regions(frame: pl.DataFrame, regions: Regions) -> pl.DataFrame:
    """Keep rows inside any region (bounds inclusive; chromosome names compared as text)."""
    keep = pl.lit(False)
    for chrom, intervals in regions.items():
        for start, end in intervals:
            keep |= (pl.col("chrom") == chrom) & pl.col("pos").is_between(start, end)
    return frame.filter(keep)


def drop_indels_and_ambiguous(
    frame: pl.DataFrame, keep_ambiguous: bool = False
) -> pl.DataFrame:
    """Drop legacy Illumina insertion/deletion SNPs and, unless asked, A/T and C/G SNPs."""
    drop = pl.col("snp_type").str.contains("[ID]")
    if not keep_ambiguous:
        drop |= pl.col("snp_type").str.contains("A/T|T/A|G/C|C/G")
    return frame.filter(~drop.fill_null(False))


def filter_maf(
    frame: pl.DataFrame, pop: str, min_maf: float | None, max_maf: float | None
) -> pl.DataFrame:
    """r997's `-minMAF` and `-maxMAF` on the population frequency."""
    p = pl.col(pop)
    if min_maf is not None:
        frame = frame.filter(p.is_between(min_maf, 1 - min_maf))
    if max_maf is not None:
        frame = frame.filter(~((p > max_maf) & (p < 1 - max_maf)))
    return frame


def pop_het_window(frame: pl.DataFrame, pop: str) -> pl.DataFrame:
    """Keep 0.4 <= p <= 0.6, the window r997's `-popHetTest` uses."""
    return frame.filter(pl.col(pop).is_between(0.4, 0.6))


def filter_annotation(
    markers: Markers,
    pop: str,
    *,
    regions: Regions | None = None,
    min_maf: float | None = None,
    max_maf: float | None = None,
    pop_het_test: bool = False,
    keep_ambiguous: bool = False,
) -> Markers:
    """Apply r997's annotation filters, keeping file order and duplicate rows."""
    frame = usable(markers, pop).frame
    if regions:
        frame = in_regions(frame, regions)
    if markers.format is AnnotationFormat.ILLUMINA_LEGACY:
        frame = drop_indels_and_ambiguous(frame, keep_ambiguous)
    if pop_het_test:
        frame = pop_het_window(frame, pop)
    frame = filter_maf(frame, pop, min_maf, max_maf)
    check_frequency_range(frame, pop)
    if frame.is_empty():
        raise InputError(
            "Can not continue as the annotation file contains no usable SNPs for the "
            "selected population."
        )
    return Markers(frame=frame, format=markers.format, freq_allele=markers.freq_allele)


def dedupe_last(markers: Markers) -> Markers:
    """Keep the last row for each marker ID, as r997's hash assignment does."""
    frame = markers.frame.unique(subset="id", keep="last", maintain_order=True)
    return Markers(frame=frame, format=markers.format, freq_allele=markers.freq_allele)
