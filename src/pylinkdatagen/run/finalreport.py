"""Illumina FinalReports as the genotype input of `linkdatagen run`.

Around r997's reader and recode, this finds each sample's file by the sample ID inside
it, reads array annotations, and stops on the wrong build or mismatched files.
"""

import dataclasses
import warnings
import zlib
from collections.abc import Collection, Sequence
from dataclasses import dataclass, field
from pathlib import Path

import polars as pl

from pylinkdatagen.chromosomes import AUTOSOMES_AND_X
from pylinkdatagen.errors import InputError, LinkdatagenWarning
from pylinkdatagen.io.annotation import (
    Regions,
    check_frequency_range,
    dedupe_last,
    drop_indels_and_ambiguous,
    filter_annotation,
    filter_maf,
    has_rs_id,
    in_regions,
    on_chromosomes,
    read_annotation,
    sniff_format,
    stop_if_maf_emptied,
    usable,
)
from pylinkdatagen.io.annotation_v2 import (
    ALIAS_SEPARATOR,
    ALIASES_COLUMN,
    MANIFEST_KEY,
    SOURCE_SHA256_KEY,
    AnnotationHeader,
    complement_text,
    read_annotation_v2,
)
from pylinkdatagen.io.genotypes.illumina import (
    FinalReport,
    combine_final_reports,
    parse_final_report,
)
from pylinkdatagen.match import complement, intersect, recode_illumina
from pylinkdatagen.model import (
    HAPMAP_POPULATIONS,
    TEXT_SUFFIX,
    AnnotationFormat,
    Genotypes,
    Markers,
)
from pylinkdatagen.run.samples import counted

# Build of the original LINKDATAGEN Illumina annotations (`physical_position_build37`).
ARRAY_BUILD = "GRCh37"
BASES = ("A", "C", "G", "T")
# Fewest comparable SNP positions before the build check can warn.
MIN_POSITIONS_COMPARED = 100
MIN_POSITION_AGREEMENT = 0.5


class FinalReportWarning(LinkdatagenWarning):
    """A FinalReport run went on after something unexpected."""


@dataclass(frozen=True)
class FinalReportReport:
    """Counts from joining FinalReport SNPs to the annotation, for run.json."""

    snps_in_reports: int
    absent_from_annotation: int
    absent_from_reports: int
    matched: int
    unrecoded_calls: int
    """Calls whose alleles are not the annotation SNP's two (not `--`); set missing."""
    positions_compared: int
    """In the file with the lowest `position_agreement`, or 0 when none compared."""
    position_agreement: float | None
    indel_snps: int = 0
    skipped_names: int = 0
    """Names neither `rs` and digits nor an annotation marker; rows not read."""
    rows_read_through_alias: int = 0
    """Rows, over the used samples, that gave a marker's call through an alias name."""
    alias_rows_with_kept_name: int = 0
    """Alias rows of a marker the sample also reports by its kept name (call kept)."""
    alias_conflicts: int = 0
    """Of those, markers where the two calls differ, so the genotype is missing."""
    repeated_samples: dict[str, list[str]] = field(default_factory=dict)
    """Files of each sample that several files hold, when no individual uses it."""
    duplicate_files: list[str] = field(default_factory=list)
    """Paths that named a file already given, for example through a link; not read."""


Positions = dict[str, tuple[str, int | None]]
"""Chromosome and position by marker ID, for the build check of FinalReports."""

NO_MARKERS_MESSAGE = "no annotation markers left after filtering"


def array_annotation(
    path: Path,
    pop: str,
    min_maf: float | None = None,
    max_maf: float | None = None,
    regions: Regions | None = None,
) -> tuple[Markers, AnnotationHeader]:
    """A legacy Illumina or version-2 array annotation as the markers of a run."""
    markers, header, _ = read_array_annotation(path, pop, min_maf, max_maf, regions)
    return markers, header


def read_array_annotation(
    path: Path,
    pop: str,
    min_maf: float | None = None,
    max_maf: float | None = None,
    regions: Regions | None = None,
) -> tuple[Markers, AnnotationHeader, Positions]:
    """An array annotation as the markers of a run, and its position reference.

    As r997 does, `regions` and the MAF options drop rows before a repeated marker ID
    keeps its last row, so the last row inside the regions wins. The reference holds
    the positions of the usable rows before `--regions`, with each kept marker at its
    own position; the caller drops it once the FinalReports are read.
    """
    fmt = sniff_format(path)
    if fmt is AnnotationFormat.LINKDATAGEN:
        return v2_array_annotation(path, pop, min_maf, max_maf, regions)
    if fmt is not AnnotationFormat.ILLUMINA_LEGACY:
        raise InputError(
            f"{path} is not an array annotation for --finalreport "
            f"(it looks like a {fmt} file); give an Illumina annotation from the "
            "original LINKDATAGEN, such as annotIllumina/annot610.txt, or a "
            "version-2 one made by `linkdatagen annot convert-legacy`"
        )
    return legacy_array_annotation(path, pop, min_maf, max_maf, regions)


def check_array_population(pop: str, populations: Collection[str]) -> None:
    """Stop when `pop` is not one of the annotation's populations."""
    if not populations:
        raise InputError("the annotation has no population frequencies")
    if pop not in populations:
        raise InputError(
            f"population {pop} is not in the annotation; "
            f"choose from {', '.join(populations)}"
        )


def is_array_annotation(markers: Markers) -> bool:
    """Whether no row has `ref` or `alt` (panel annotations always fill both)."""
    frame = markers.frame
    return frame["ref"].null_count() == frame.height == frame["alt"].null_count()


def is_native_array(header: AnnotationHeader) -> bool:
    """Whether `annot from-manifest` wrote the file (it has `##manifest`)."""
    return MANIFEST_KEY in header.meta


def v2_array_annotation(
    path: Path,
    pop: str,
    min_maf: float | None = None,
    max_maf: float | None = None,
    regions: Regions | None = None,
) -> tuple[Markers, AnnotationHeader, Positions]:
    """A version-2 array annotation as markers, frequencies of allele A.

    Filtered as r997 does for `-data i`, with the regions and the MAF filter on the
    allele-A frequency before dedupe, so a marker is kept or dropped exactly as r997
    does for the same text.
    """
    markers, header = read_annotation_v2(path)
    if not is_array_annotation(markers):
        raise InputError(
            f"{path} is a version-2 annotation of a sequenced panel (its markers "
            "have reference and alternate alleles), which --finalreport cannot "
            "use; give an array annotation, such as one made by "
            "`linkdatagen annot convert-legacy`, or use --vcf"
        )
    check_array_population(pop, header.populations)
    # Only a file that `annot from-manifest` wrote (it has `##manifest`) keeps names
    # other than `rs123`; every other file, `annot convert-legacy` output included,
    # follows r997's rs-only rule.
    native = is_native_array(header)
    aliases = alias_map(markers.frame, path)
    everything = (
        frozenset(markers.frame["id"].to_list()) | frozenset(aliases)
        if native
        else None
    )
    frame = markers.frame.filter(
        (pl.lit(native) | has_rs_id())
        & pl.col(pop).is_not_null()
        & pl.col("allele_a").is_in(BASES)
        & pl.col("allele_b").is_in(BASES)
        & (pl.col("allele_a") != pl.col("allele_b"))
        & (pl.col("allele_b") != complement(pl.col("allele_a")))
    )
    # r997 drops rows by chromosome only through `--regions`, so rows on Y or MT stay
    # for the dedupe, as in the Perl; the checks below look at the used rows only.
    stop_if_regions_match_nothing(frame, regions)
    in_run = in_regions(frame, regions) if regions else frame
    # The range check reads the stored frequencies of every row a run can use, so its
    # message quotes the file and does not depend on `min_maf` or `max_maf`.
    used = on_chromosomes(in_run, AUTOSOMES_AND_X)
    reject_bottom_strand(path, used)
    check_frequency_range(used, pop)
    converted = allele_a_frequencies(markers.with_frame(frame), header)
    positions = position_table(filter_maf(converted.frame, pop, min_maf, max_maf))
    if regions:
        converted = allele_a_frequencies(markers.with_frame(in_run), header)
    markers = converted
    before = on_chromosomes(markers.frame, AUTOSOMES_AND_X).height
    frame = filter_maf(markers.frame, pop, min_maf, max_maf)
    stop_if_maf_emptied(
        before, on_chromosomes(frame, AUTOSOMES_AND_X), min_maf, max_maf
    )
    if frame.is_empty():
        raise InputError(
            "Can not continue as the annotation file contains no usable SNPs for the "
            "selected population."
        )
    markers = keep_used_chromosomes(dedupe_last(markers.with_frame(frame)))
    markers = dataclasses.replace(markers, unfiltered_ids=everything, aliases=aliases)
    warn_if_rsid_differs(markers.frame, path, header)
    return markers, header, overlay_kept(positions, markers)


def alias_map(frame: pl.DataFrame, path: Path) -> dict[str, str]:
    """Marker ID by alias name, from the `aliases` column (empty without values).

    Stops when an alias is the ID of a row or is listed under more than one marker,
    because a FinalReport row could then belong to either marker.
    """
    named = (
        frame.filter(pl.col(ALIASES_COLUMN).is_not_null())
        .select("id", pl.col(ALIASES_COLUMN).str.split(ALIAS_SEPARATOR).alias("alias"))
        .explode("alias")
    )
    owners = named.group_by("alias").agg(pl.col("id").unique().sort().alias("markers"))
    bad = owners.filter(
        pl.col("alias").is_in(frame["id"].implode())
        | (pl.col("markers").list.len() > 1)
    ).sort("alias")
    if not bad.is_empty():
        alias, markers = bad.row(0)
        raise InputError(
            f"{path}: {bad.height} alias names are the ID of another row or are "
            f"listed under more than one marker (for example {alias}, listed under "
            f"{', '.join(markers)}); each alias must belong to one marker and must "
            "not be the ID of a row. Build the annotation again with "
            "`annot from-manifest`"
        )
    return dict(zip(named["alias"], named["id"], strict=True))


def warn_if_rsid_differs(
    frame: pl.DataFrame, path: Path, header: AnnotationHeader
) -> None:
    """Warn once when a `convert-legacy` file (`##source_sha256`) has `rsid` != `id`.

    Version 0.1.0 kept the probe ID in `rsid`, so plink.map and MERLIN names differ.
    """
    differing = frame.filter(
        pl.col("rsid").is_not_null() & (pl.col("rsid") != pl.col("id"))
    )
    if SOURCE_SHA256_KEY not in header.meta or differing.is_empty():
        return
    snp, rsid = differing.select("id", "rsid").row(0)
    warnings.warn(
        f"{path}: {differing.height} markers have an rsid that differs from their id "
        f"(for example id {snp}, rsid {rsid}), and plink.map prints the rsid. If this "
        "file came from annot convert-legacy in v0.1.0, convert it again with this "
        "version.",
        FinalReportWarning,
        stacklevel=2,
    )


def reject_bottom_strand(path: Path, frame: pl.DataFrame) -> None:
    """Stop on a `topbot` of B: a version-2 file must hold Top-strand alleles."""
    bottom = frame.filter(pl.col("topbot") == "B")
    if bottom.height:
        raise InputError(
            f"{path}: SNP {bottom['id'][0]} has a topbot value of B ({bottom.height} "
            "rows in all). A version-2 array annotation must give its alleles on "
            "the Top strand; complement them and remove the topbot column."
        )


def require_a_first(frame: pl.DataFrame) -> None:
    """Stop on a SNP without A first, else frequencies swap or calls never match."""
    broken = frame.filter(pl.col("allele_a") != "A")
    if broken.height:
        snp, first, second = broken.select("id", "allele_a", "allele_b").row(0)
        raise InputError(
            f"SNP {snp} ({first}/{second}) does not have A as its first Top-strand "
            "allele, so FinalReport calls could not be matched to it. Check that the "
            "annotation is an array annotation on the Top strand, such as one made "
            "by `linkdatagen annot convert-legacy`."
        )


def allele_a_frequencies(markers: Markers, header: AnnotationHeader) -> Markers:
    """The markers with each population giving the frequency of allele A.

    The complement is taken from the text, because `1 - p` on the float differs in the
    last bit, which breaks exact ties in marker selection.
    """
    columns = []
    for pop in header.populations:
        name = f"{pop}{TEXT_SUFFIX}"
        known = markers.frame[name].drop_nulls().unique()
        exact = {value: complement_text(value) for value in known}
        text = pl.col(name).replace_strict(exact, default=None, return_dtype=pl.String)
        columns += [text.cast(pl.Float64).alias(pop), text.alias(name)]
    frame = markers.frame.with_columns(columns)
    return dataclasses.replace(markers.with_frame(frame), freq_allele="A")


def legacy_array_annotation(
    path: Path,
    pop: str,
    min_maf: float | None = None,
    max_maf: float | None = None,
    regions: Regions | None = None,
) -> tuple[Markers, AnnotationHeader, Positions]:
    """The original Illumina annotation, filtered as r997 does for `-data i`.

    The header names the build, which the annotation files do not state.
    """
    check_array_population(pop, HAPMAP_POPULATIONS)
    markers, _ = read_annotation(path)
    usable_rows = usable(markers, pop).frame
    stop_if_regions_match_nothing(usable_rows, regions)
    positions = position_table(
        filter_maf(drop_indels_and_ambiguous(usable_rows), pop, min_maf, max_maf)
    )
    del usable_rows
    filtered = filter_annotation(
        markers,
        pop,
        regions=regions,
        chromosomes=AUTOSOMES_AND_X,
        min_maf=min_maf,
        max_maf=max_maf,
    )
    markers = keep_used_chromosomes(dedupe_last(filtered))
    header = AnnotationHeader(
        meta={"format": "illumina_legacy", "build": ARRAY_BUILD},
        columns=tuple(markers.frame.columns),
        populations=HAPMAP_POPULATIONS,
        lines=1,
    )
    return markers, header, overlay_kept(positions, markers)


@dataclass(frozen=True)
class FinalReportFiles:
    """The FinalReports given to a run, read once each."""

    files: dict[str, list[Path]] = field(default_factory=dict)
    reports: dict[tuple[str, Path], FinalReport] = field(default_factory=dict)
    positions_compared: int = 0
    position_agreement: float | None = None
    skipped_names: int = 0

    def left_out(self) -> set[str]:
        """Samples that several files hold."""
        return {name for name, paths in self.files.items() if len(paths) > 1}


def position_share(compared: int, agreeing: int) -> float | None:
    """Share at the annotation's position, None below `MIN_POSITIONS_COMPARED`."""
    if compared < MIN_POSITIONS_COMPARED:
        return None
    return agreeing / compared


def position_table(frame: pl.DataFrame) -> Positions:
    """Chromosome and position by marker ID; a repeated ID keeps its last row."""
    return dict(zip(frame["id"], zip(frame["chrom"], frame["pos"], strict=True)))


def overlay_kept(positions: Positions, markers: Markers) -> Positions:
    """`positions` with each kept marker at its own chromosome and position."""
    positions.update(position_table(markers.frame))
    return positions


def reference_positions(markers: Markers) -> Positions:
    """The positions of `markers`, for a caller with no wider reference."""
    return position_table(markers.frame)


def stop_if_regions_match_nothing(frame: pl.DataFrame, regions: Regions | None) -> None:
    """Stop when `--regions` holds none of the usable rows of `frame`."""
    if regions and not frame.is_empty() and in_regions(frame, regions).is_empty():
        raise InputError(NO_MARKERS_MESSAGE)


def keep_used_chromosomes(markers: Markers) -> Markers:
    """The markers on autosomes and X, after repeated IDs kept their last row.

    Stops when none is left, as the run does for an annotation with no usable marker.
    """
    kept = on_chromosomes(markers.frame, AUTOSOMES_AND_X)
    if kept.is_empty():
        raise InputError(NO_MARKERS_MESSAGE)
    return markers.with_frame(kept)


def warn_of_build(off_build: dict[Path, tuple[int, float]], build: str) -> None:
    """Warn once of files whose positions mostly differ from the annotation's."""
    if not off_build:
        return
    path, (compared, share) = min(off_build.items(), key=lambda item: item[1][1])
    if len(off_build) == 1:
        head = (
            f"{path} is probably not on the annotation's build ({build}): "
            f"{share:.0%} of {compared} SNPs agree with the annotation's positions"
        )
    else:
        head = (
            f"{len(off_build)} FinalReports are probably not on the annotation's "
            f"build ({build}); the lowest is {path}, where {share:.0%} of {compared} "
            "SNPs agree with the annotation's positions"
        )
    warnings.warn(
        f"{head}. Calls are matched by SNP name and positions are taken "
        "from the annotation, so the run goes on",
        FinalReportWarning,
        stacklevel=3,
    )


def read_files(
    paths: Sequence[Path],
    wanted: Collection[str],
    markers: Markers,
    build: str = ARRAY_BUILD,
    positions: Positions | None = None,
) -> FinalReportFiles:
    """Read each FinalReport once, keeping calls of `wanted` samples only.

    Unreadable files are collected so that one message names them all.
    """
    reference = positions if positions is not None else reference_positions(markers)
    files: dict[str, list[Path]] = {}
    reports: dict[tuple[str, Path], FinalReport] = {}
    unreadable: dict[Path, str] = {}
    lowest: tuple[int, float | None] = (0, None)
    off_build: dict[Path, tuple[int, float]] = {}
    skipped: set[str] = set()
    for path in paths:
        try:
            parsed = parse_final_report(
                path,
                wanted,
                reference,
                pass_through=markers.unfiltered_ids,
                aliases=markers.aliases,
            )
            if not parsed.names:
                raise InputError(f"{path}: no data rows after the [Data] header")
        except (
            InputError,
            OSError,
            EOFError,
            UnicodeDecodeError,
            zlib.error,
        ) as error:
            unreadable[path] = str(error).removeprefix(f"{path}: ")
            continue
        for name in parsed.names:
            files.setdefault(name, []).append(path)
        reports |= {(name, path): calls for name, calls in parsed.samples.items()}
        skipped |= parsed.skipped
        share = position_share(parsed.compared, parsed.agreeing)
        if share is not None and share < MIN_POSITION_AGREEMENT:
            off_build[path] = (parsed.compared, share)
        if share is not None and (lowest[1] is None or share < lowest[1]):
            lowest = (parsed.compared, share)
    stop_on_unreadable(unreadable)
    warn_of_build(off_build, build)
    return FinalReportFiles(files, reports, lowest[0], lowest[1], len(skipped))


def stop_on_unreadable(unreadable: dict[Path, str]) -> None:
    """Stop on unreadable files, because they may hold individuals that matter."""
    if unreadable:
        listed = "; ".join(f"{path}: {reason}" for path, reason in unreadable.items())
        raise InputError(
            f"{counted(len(unreadable), 'FinalReport is', 'FinalReports are')} not "
            f"readable ({listed}); fix or remove these files and run again"
        )


def check_left_out_files(found: FinalReportFiles, used: Sequence[str]) -> None:
    """Stop when a used sample is in several files, warn of unused repeated samples."""
    left_out = found.left_out()
    for sample in used:
        if sample in left_out:
            files = " and ".join(str(p) for p in found.files[sample])
            raise InputError(f"{files} are all FinalReports of sample {sample}")
    for sample in sorted(left_out - set(used)):
        warnings.warn(
            f"{len(found.files[sample])} FinalReports hold sample {sample} "
            f"({', '.join(map(str, found.files[sample]))}); none is used because no "
            "pedigree individual has that name",
            FinalReportWarning,
            stacklevel=2,
        )


def left_out_record(
    found: FinalReportFiles, used: Collection[str]
) -> dict[str, list[str]]:
    return {
        sample: [str(p) for p in found.files[sample]]
        for sample in sorted(found.left_out() - set(used))
    }


def indel_snps(reports: Sequence[FinalReport], markers: Markers) -> int:
    """Annotation markers where some report has an indel call."""
    indels = set().union(*(r.indels for r in reports))
    return len(indels.intersection(markers.frame["id"].to_list()))


def read_genotypes(
    found: FinalReportFiles,
    names: Sequence[str],
    sample_ids: tuple[tuple[str, str], ...],
    markers: Markers,
    common_snps: bool = False,
) -> tuple[Markers, Genotypes, FinalReportReport]:
    """Genotypes (copies of allele B) at reported SNPs, in annotation order.

    `names` are the FinalReport names in `sample_ids` order. `common_snps` keeps the
    SNPs every sample reports instead of stopping.
    """
    reports = [found.reports[(name, found.files[name][0])] for name in names]
    for name, report in zip(names, reports, strict=True):
        if not report.calls and not report.indels:
            extra = (
                " or names of annotation markers"
                if markers.unfiltered_ids is not None
                else ""
            )
            raise InputError(
                f"sample {name} in {found.files[name][0]} has no SNP names like "
                f"rs123{extra}"
            )
    in_indels = indel_snps(reports, markers)
    if in_indels:
        warnings.warn(
            f"{in_indels} SNPs have an insertion or deletion call in some sample "
            "and were left out for every sample",
            FinalReportWarning,
            stacklevel=2,
        )
    allele_calls, _ = combine_final_reports(
        reports,
        sample_ids,
        remove_ais=common_snps,
        override_hint=", or give --common-snps to keep the SNPs that every sample reports",
        drop_indels=True,
    )
    reported = set().union(*(r.calls for r in reports))
    reported.difference_update(*(r.indels for r in reports))
    dropped = len(reported) - len(allele_calls.marker_ids)
    if common_snps and dropped:
        warnings.warn(
            f"{dropped} SNPs are not reported by every sample and were left out "
            "(--common-snps)",
            FinalReportWarning,
            stacklevel=2,
        )
    matched_markers, matched_calls, match = intersect(markers, allele_calls)
    if not match.matched:
        raise InputError(
            "no SNP in the FinalReports is in the annotation; check that the "
            "annotation is for the same chip (for example annot610.txt for a 610 chip)"
        )
    if matched_markers.format is AnnotationFormat.LINKDATAGEN:
        # The legacy route checks this in `recode_illumina`, on the same markers.
        require_a_first(matched_markers.frame)
    recoded, genotypes, unrecoded = recode_illumina(matched_markers, matched_calls)
    if unrecoded:
        warnings.warn(
            f"{unrecoded} FinalReport calls have alleles other than the annotation "
            "SNP's two and were set missing; check that the annotation is for the "
            "same chip and that the FinalReports give Top-strand alleles",
            FinalReportWarning,
            stacklevel=2,
        )
    repeated = left_out_record(found, names)
    report = FinalReportReport(
        snps_in_reports=len(reported),
        absent_from_annotation=match.absent_from_annotation,
        absent_from_reports=match.absent_from_genotypes,
        matched=match.matched,
        unrecoded_calls=unrecoded,
        positions_compared=found.positions_compared,
        position_agreement=found.position_agreement,
        indel_snps=in_indels,
        skipped_names=found.skipped_names,
        rows_read_through_alias=sum(r.via_alias for r in reports),
        alias_rows_with_kept_name=sum(r.alias_with_kept for r in reports),
        alias_conflicts=sum(r.alias_conflicts for r in reports),
        repeated_samples=repeated,
    )
    return recoded, genotypes, report
