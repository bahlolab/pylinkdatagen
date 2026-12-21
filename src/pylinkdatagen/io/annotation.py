"""Legacy LINKDATAGEN annotation files, read into `Markers`.

Affymetrix, legacy Illumina and universal MPS/Illumina layouts, detected from content
rather than `-chip` (avoids bug 28). An empty result is an error for every layout
(bug 8).
"""

import re
import warnings
from collections.abc import Collection, Iterable
from dataclasses import dataclass
from pathlib import Path

import polars as pl

from pylinkdatagen.errors import InputError, LinkdatagenWarning
from pylinkdatagen.io.annotation_v2 import MAGIC
from pylinkdatagen.io.compressed import (
    open_binary,
    open_text,
    read_text,
    read_tsv,
    wrong_width_line,
)
from pylinkdatagen.model import (
    HAPMAP_POPULATIONS,
    TEXT_SUFFIX,
    AnnotationFormat,
    Markers,
)

REVISION = 997

CHIPS = {
    "a": ("50KXba", "50KHind", "250KSty", "250KNsp", "5", "6", "500KNspSty"),
    "i": ("370", "610", "660", "Cyto12", "OmniEx", "1m", "HapMap2U", "HapMap3U"),
    "m": ("HapMap2U", "HapMap3U"),
}
CHECK_BYTES = 64 * 1024 * 1024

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
FIXED_COLUMNS = {
    AnnotationFormat.AFFY: AFFY_COLUMNS,
    AnnotationFormat.ILLUMINA_LEGACY: ILLUMINA_LEGACY_COLUMNS,
}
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
# Command-line `-regions` items are `chrom:start-end` or `chrom`; `-regionsFile`
# lines also accept whitespace separators and trailing whitespace.
OPTION_RANGE = re.compile(rf"{REGION}:(\d+)-(\d+)")
OPTION_WHOLE = re.compile(REGION)
FILE_RANGE = re.compile(rf"{REGION}(?:\s+|:)(\d+)(?:\s+|-)(\d+)\s*")
FILE_WHOLE = re.compile(rf"{REGION}\s*")
REVISION_LINE = re.compile(r"# Minimum LINKDATAGEN revision: (\d+)")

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
            if fields[:1] == ["Probe_set_ID"]:
                if "SNP_type" in fields:
                    return AnnotationFormat.ILLUMINA_LEGACY
                return AnnotationFormat.AFFY
            break
    raise InputError(
        "Input annotation file not recognised as valid, being neither the June 2011 "
        "or newer formats."
    )


def read_annotation(path: Path) -> tuple[Markers, AnnotationReport]:
    """Read any legacy annotation file, unfiltered, in file order."""
    match fmt := sniff_format(path):
        case AnnotationFormat.AFFY | AnnotationFormat.ILLUMINA_LEGACY:
            return read_fixed(path, fmt)
        case AnnotationFormat.UNIVERSAL:
            return read_universal(path)
        case AnnotationFormat.LINKDATAGEN:
            raise InputError(
                f"{path} is a version-2 annotation; use read_annotation_v2."
            )


def header_line_count(path: Path) -> int:
    """Lines up to and including the header line `sniff_format` recognises.

    The count is in `\\n` lines, as polars counts the lines it skips. `sniff_format`
    also ends a line at a bare `\\r`, so each segment of a line is tested too.
    """
    with open_binary(path) as handle:
        for number, line in enumerate(handle, start=1):
            for segment in line.split(b"\r"):
                if not segment.strip(b"\n"):
                    continue
                if not segment.startswith(b"#") or segment.startswith(b"#Probe_set_ID"):
                    return number
    return 1


def stop_on_short_row(path: Path, width: int, skipped: int) -> None:
    """Raise, naming the file and line, on a row whose field count is not `width`.

    The raw lines are checked, because an empty field and a missing one both read as
    null in the frame.
    """
    seen = skipped
    with open_binary(path) as handle:
        for _ in range(skipped):
            handle.readline()
        while lines := handle.readlines(CHECK_BYTES):
            bad = wrong_width_line(lines, width)
            if bad is not None:
                raise InputError(
                    f"Annotation file {path} has fewer fields on line "
                    f"{seen + bad + 1} than on its first data row."
                )
            seen += len(lines)


def stop_unless_only_header(path: Path, skipped: int) -> None:
    """Raise unless nothing but white space follows the first `skipped` lines.

    A bare CR (one not followed by `\\n`) ends a line for `sniff_format` but not for
    the header count, which then skips rows and polars finds no data.
    """
    with open_binary(path) as handle:
        text = handle.read()
    lines = text.split(b"\n")
    rest = b"\n".join(lines[skipped:])
    if re.search(rb"\r(?!\n)", text.rstrip()):
        raise InputError(
            f"Annotation file {path} has lines that end with CR only. "
            "Save it with LF or CRLF line endings."
        )
    if rest.strip():
        raise InputError(f"Annotation file {path} has rows that cannot be read.")


def read_fixed_columns(path: Path, columns: tuple[str, ...]) -> pl.DataFrame:
    """Read a tab-separated file with a discarded first line and known columns."""
    skipped = header_line_count(path)
    try:
        frame = read_tsv(
            path, has_header=False, skip_rows=skipped, truncate_ragged_lines=False
        )
    except pl.exceptions.NoDataError:
        stop_unless_only_header(path, skipped)
        # A file with a header line and no rows is an empty annotation (entry 8).
        return pl.DataFrame(schema=dict.fromkeys(columns, pl.String))
    if frame.width == 1 and frame.width != len(columns):
        # Blank lines after the header read as one column; they are no rows either.
        stop_unless_only_header(path, skipped)
        return pl.DataFrame(schema=dict.fromkeys(columns, pl.String))
    if frame.width != len(columns):
        raise InputError(
            f"Annotation file {path} has {frame.width} columns; expected {len(columns)}."
        )
    stop_on_short_row(path, frame.width, skipped)
    return frame.rename(dict(zip(frame.columns, columns, strict=True)))


def to_markers(frame: pl.DataFrame, fmt: AnnotationFormat) -> Markers:
    """Give raw string columns the `Markers` schema; unparsable numbers become null."""
    numbers = [
        pl.col("pos").cast(pl.Int64, strict=False),
        pl.col("cm", *HAPMAP_POPULATIONS).cast(pl.Float64, strict=False),
    ]
    absent = [
        pl.lit(None, pl.String).alias(c)
        for c in MARKER_COLUMNS
        if c not in frame.columns
    ]
    texts = [
        pl.col("pos", "cm").name.suffix(TEXT_SUFFIX),
        pl.col(HAPMAP_POPULATIONS).cast(pl.Categorical).name.suffix(TEXT_SUFFIX),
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


def read_fixed(path: Path, fmt: AnnotationFormat) -> tuple[Markers, AnnotationReport]:
    """Read an Affymetrix or legacy Illumina `annot*.txt` file."""
    frame = read_fixed_columns(path, FIXED_COLUMNS[fmt])
    return to_markers(frame, fmt), AnnotationReport(total_lines=frame.height)


def read_comment_block(path: Path) -> list[str]:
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
        found = REVISION_LINE.fullmatch(line)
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
    """Read a universal MPS/Illumina file."""
    comments = read_comment_block(path)
    check_revision(comments)
    frame = read_tsv(path, skip_rows=len(comments))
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


def has_rs_id() -> pl.Expr:
    """Legacy Illumina rows r997 keeps: an `id` with an `r` or `s` before a digit."""
    return pl.col("id").str.contains(r"[rs]\d")


def usable(markers: Markers, pop: str) -> Markers:
    """Keep rows r997 accepts for population `pop`, by its per-layout rule."""
    frame = markers.frame
    keep = pl.col(pop).is_not_null()
    match markers.format:
        case AnnotationFormat.AFFY:
            keep &= pl.all_horizontal(pl.col("chrom", "cm", "pos").is_not_null())
        case AnnotationFormat.ILLUMINA_LEGACY:
            keep &= has_rs_id()
        case AnnotationFormat.UNIVERSAL:
            reverse = frame.filter(keep & (pl.col("strand") == "-")).height
            if reverse:
                warnings.warn(
                    f"Dropped {reverse} annotation SNPs on the reverse strand.",
                    LinkdatagenWarning,
                    stacklevel=2,
                )
            keep &= pl.col("strand") != "-"
    return markers.with_frame(frame.filter(keep))


def stop_if_maf_emptied(
    before: int, frame: pl.DataFrame, min_maf: float | None, max_maf: float | None
) -> None:
    """Raise, naming the MAF options, when they removed every marker."""
    given = [
        f"{name} {value}"
        for name, value in (("--min-maf", min_maf), ("--max-maf", max_maf))
        if value is not None
    ]
    if before and frame.is_empty() and given:
        raise InputError(
            f"{' and '.join(given)} removed every annotation marker for the "
            "selected population; widen the range."
        )


def check_frequency_range(frame: pl.DataFrame, pop: str) -> None:
    """Raise on a frequency outside [0, 1] in `frame`.

    Call it on the rows that remain after the region and chromosome filters and before
    the MAF filter and `pop_het_window` (divergence 55).
    """
    out_of_range = frame.filter(~pl.col(pop).is_between(0, 1))
    if out_of_range.height:
        raise InputError(
            f"Allele frequency out of 0 to 1 range: {out_of_range[pop][0]}. "
            "Possible error with annotation file."
        )


def parse_regions(spec: str) -> Regions:
    """Parse comma-separated `-regions` such as `1,chr5:100-2000,X`."""
    return collect_regions(
        spec.split(","),
        OPTION_RANGE,
        OPTION_WHOLE,
        f"from command-line region(s): {spec}",
    )


def read_regions_file(path: Path) -> Regions:
    """Read a `-regionsFile`: one `chrom start end` or `chrom` per line."""
    return collect_regions(
        read_text(path).splitlines(),
        FILE_RANGE,
        FILE_WHOLE,
        f"from regionsFile: {path}",
    )


def collect_regions(
    items: Iterable[str], ranged: re.Pattern[str], whole: re.Pattern[str], source: str
) -> Regions:
    """Group region items by chromosome; `source` ends the error for a bad item."""
    regions: Regions = {}
    for item in items:
        if found := ranged.fullmatch(item):
            regions.setdefault(found[1], []).append((int(found[2]), int(found[3])))
        elif found := whole.fullmatch(item):
            regions.setdefault(found[1], []).append(WHOLE_CHROMOSOME)
        else:
            raise InputError(f'Unrecognised format of region "{item}" {source}')
    return regions


def region_mask(regions: Regions) -> pl.Expr:
    """Rows inside any region (bounds inclusive; chromosome names compared as text)."""
    inside = pl.lit(False)
    for chrom, intervals in regions.items():
        for start, end in intervals:
            inside |= (pl.col("chrom") == chrom) & pl.col("pos").is_between(start, end)
    return inside


def in_regions(frame: pl.DataFrame, regions: Regions) -> pl.DataFrame:
    return frame.filter(region_mask(regions))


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


# Annotation frequencies have a few decimals, so a tolerance this small absorbs float
# error such as 1 - 0.93 = 0.0699...95 without moving a threshold by a real amount.
MAF_TOLERANCE = 1e-12


def filter_minor_allele(
    frame: pl.DataFrame, pop: str, min_maf: float | None, max_maf: float | None
) -> pl.DataFrame:
    """Keep min_maf <= MAF <= max_maf, whichever allele the `pop` frequency is for."""
    p = pl.col(pop)
    maf = pl.min_horizontal(p, 1 - p)
    if min_maf is not None:
        frame = frame.filter(maf >= min_maf - MAF_TOLERANCE)
    if max_maf is not None:
        frame = frame.filter(maf <= max_maf + MAF_TOLERANCE)
    return frame


WINDOW = (0.4, 0.6)


def pop_het_window(frame: pl.DataFrame, pop: str) -> pl.DataFrame:
    """Keep the frequencies inside `WINDOW` (closed), which `-popHetTest` uses."""
    return frame.filter(pl.col(pop).is_between(*WINDOW))


def on_chromosomes(
    frame: pl.DataFrame, chromosomes: Collection[str] | None
) -> pl.DataFrame:
    """The rows on `chromosomes`, or all rows when `chromosomes` is None."""
    if chromosomes is None:
        return frame
    return frame.filter(pl.col("chrom").is_in(list(chromosomes)))


def filter_annotation(
    markers: Markers,
    pop: str,
    *,
    regions: Regions | None = None,
    chromosomes: Collection[str] | None = None,
    min_maf: float | None = None,
    max_maf: float | None = None,
    pop_het_test: bool = False,
    keep_ambiguous: bool = False,
) -> Markers:
    """Apply r997's annotation filters, keeping file order and duplicate rows.

    The order is r997's: regions first, then the indel and ambiguous filter, the
    `-popHetTest` window and the MAF filter, each on every remaining row. r997 drops
    rows by chromosome only through regions, so rows on other chromosomes stay for
    `dedupe_last`, and the caller then keeps `chromosomes` with `on_chromosomes`.
    Given `chromosomes`, the range check and the stop on an emptied annotation look
    only at the rows on them.
    """
    frame = usable(markers, pop).frame
    if regions:
        frame = in_regions(frame, regions)
    if markers.format is AnnotationFormat.ILLUMINA_LEGACY:
        frame = drop_indels_and_ambiguous(frame, keep_ambiguous)
    check_frequency_range(on_chromosomes(frame, chromosomes), pop)
    if pop_het_test:
        frame = pop_het_window(frame, pop)
    before = on_chromosomes(frame, chromosomes).height
    frame = filter_maf(frame, pop, min_maf, max_maf)
    stop_if_maf_emptied(before, on_chromosomes(frame, chromosomes), min_maf, max_maf)
    if frame.is_empty():
        raise InputError(
            "Can not continue as the annotation file contains no usable SNPs for the "
            "selected population."
        )
    return markers.with_frame(frame)


def dedupe_last(markers: Markers) -> Markers:
    """Keep the last row for each marker ID, as r997's hash assignment does."""
    frame = markers.frame.unique(subset="id", keep="last", maintain_order=True)
    return markers.with_frame(frame)
