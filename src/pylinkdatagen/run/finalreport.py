"""Illumina FinalReports as the genotype input of `linkdatagen run`.

The file reader and the recode are r997's (`io.genotypes.illumina`, `match`); this
module adds what a run needs around them: finding each sample's file by the sample
ID inside it (a file may hold several samples), the legacy Illumina annotation as a
run annotation, and the checks that stop a run on the wrong build or on files that
do not belong together.
"""

import dataclasses
import warnings
import zlib
from collections.abc import Collection, Sequence
from dataclasses import dataclass, field
from pathlib import Path

import polars as pl

from pylinkdatagen.errors import InputError, LinkdatagenWarning
from pylinkdatagen.io.annotation import (
    check_frequency_range,
    dedupe_last,
    filter_annotation,
    filter_maf,
    has_rs_id,
    read_annotation,
    sniff_format,
    stop_if_maf_emptied,
)
from pylinkdatagen.io.annotation_v2 import (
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

ARRAY_BUILD = "GRCh37"
"""Build of the original LINKDATAGEN Illumina annotations (`physical_position_build37`)."""
BASES = ("A", "C", "G", "T")
"""Alleles of an array SNP; anything else (`D`, `I`, `-`) is an indel or no call."""
MIN_POSITIONS_COMPARED = 100
"""Fewest SNPs whose positions must be comparable before the build check can warn."""
MIN_POSITION_AGREEMENT = 0.5
"""Smallest share of compared SNPs at the annotation's position."""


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
    """SNPs compared in the file with the lowest `position_agreement`, or 0 when no
    file has `Chr` and `Position` columns with enough comparable SNPs."""
    position_agreement: float | None
    """Lowest share, over the files, of compared SNPs at the annotation's position."""
    indel_snps: int = 0
    """SNPs left out because a sample has an insertion or deletion call at them."""
    skipped_names: int = 0
    """SNP names in the first sample of each file that are neither `rs` and digits nor
    an annotation marker; their rows are not read."""
    repeated_samples: dict[str, list[str]] = field(default_factory=dict)
    """Files of each sample that several files hold, when no individual uses it."""
    duplicate_files: list[str] = field(default_factory=list)
    """Paths that named a file already given, for example through a link; not read."""


def array_annotation(
    path: Path, pop: str, min_maf: float | None = None, max_maf: float | None = None
) -> tuple[Markers, AnnotationHeader]:
    """An array annotation as the markers of a run, in either form.

    The original LINKDATAGEN Illumina annotation (`annotIllumina/annot610.txt`) is
    read by `legacy_array_annotation`. A version-2 array annotation, such as
    `linkdatagen annot convert-legacy` writes, is read by `v2_array_annotation`. Both
    give the same markers for the same chip and population.
    """
    fmt = sniff_format(path)
    if fmt is AnnotationFormat.LINKDATAGEN:
        return v2_array_annotation(path, pop, min_maf, max_maf)
    if fmt is not AnnotationFormat.ILLUMINA_LEGACY:
        raise InputError(
            f"{path} is not an array annotation for --finalreport "
            f"(it looks like a {fmt} file); give an Illumina annotation from the "
            "original LINKDATAGEN, such as annotIllumina/annot610.txt, or a "
            "version-2 one made by `linkdatagen annot convert-legacy`"
        )
    return legacy_array_annotation(path, pop, min_maf, max_maf)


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
    """Whether a version-2 annotation is for an array: no row has a reference or
    alternate allele, since a chip annotation gives only the Top-strand pair.

    Panel annotations (`annot build`) always fill `ref` and `alt`.
    """
    frame = markers.frame
    return frame["ref"].null_count() == frame.height == frame["alt"].null_count()


def is_native_array(header: AnnotationHeader) -> bool:
    """Whether a version-2 array annotation was written by `annot from-manifest`, which
    records the manifests in `##manifest`."""
    return "manifest" in header.meta


def v2_array_annotation(
    path: Path, pop: str, min_maf: float | None = None, max_maf: float | None = None
) -> tuple[Markers, AnnotationHeader]:
    """A version-2 array annotation as the markers of a run.

    The alleles are the Top-strand pair, alphabetical, and the frequencies are
    returned as those of allele A, as the original annotation gives them (see
    `allele_a_frequencies`). Rows are filtered as r997 does for `-data i`: only
    markers with a frequency for `pop`, with two different bases as alleles (no indels), not
    strand-ambiguous (A/T or C/G), and duplicates reduced to the last. `min_maf` and
    `max_maf` are r997's `-minMAF` and `-maxMAF`, applied to the allele-A frequency
    after `allele_a_frequencies` and before the duplicates are reduced, so a marker is
    kept or dropped exactly as r997 does for the same text. Names other than `rs123`
    are kept only in a file that `annot from-manifest` wrote (see `is_native_array`),
    such as `GSA-rs123`. The header is the file's own.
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
    everything = frozenset(markers.frame["id"].to_list()) if native else None
    frame = markers.frame.filter(
        (pl.lit(native) | has_rs_id())
        & pl.col(pop).is_not_null()
        & pl.col("allele_a").is_in(BASES)
        & pl.col("allele_b").is_in(BASES)
        & (pl.col("allele_a") != pl.col("allele_b"))
        & (pl.col("allele_b") != complement(pl.col("allele_a")))
    )
    # The range check reads the stored frequencies of every usable row, so its message
    # quotes the file and does not depend on `min_maf` or `max_maf`.
    check_frequency_range(frame, pop)
    markers = allele_a_frequencies(markers.with_frame(frame), header)
    before = markers.frame.height
    frame = filter_maf(markers.frame, pop, min_maf, max_maf)
    stop_if_maf_emptied(before, frame, min_maf, max_maf)
    if frame.is_empty():
        raise InputError(
            "Can not continue as the annotation file contains no usable SNPs for the "
            "selected population."
        )
    markers = dedupe_last(markers.with_frame(frame))
    markers = dataclasses.replace(markers, unfiltered_ids=everything)
    warn_if_rsid_differs(markers.frame, path, header)
    return markers, header


def warn_if_rsid_differs(
    frame: pl.DataFrame, path: Path, header: AnnotationHeader
) -> None:
    """Warn once when a file from `annot convert-legacy` has an `rsid` that differs
    from the `id` of a kept marker.

    The converter writes `##source_sha256`, which marks the file. Version 0.1.0 kept
    the probe ID in `rsid`, and `plink.map` prints `rsid` while the MERLIN files print
    `id`, so the names would differ between them.
    """
    differing = frame.filter(
        pl.col("rsid").is_not_null() & (pl.col("rsid") != pl.col("id"))
    )
    if "source_sha256" not in header.meta or differing.is_empty():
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


def require_a_first(frame: pl.DataFrame) -> None:
    """Stop on a kept SNP whose Top-strand alleles do not have A first.

    A chip's Top strand puts A first for A/C and A/G SNPs (the rule that
    `annot convert-legacy` enforces), and the frequencies are of allele A. A file
    that breaks the rule would give swapped frequencies or calls that never match.
    """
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

    A version-2 file stores allele B, which for an array annotation is 1 minus the
    original frequency of allele A, written as decimal text. Computing `1 - p` on the
    float would differ from the original float in the last bit, and that bit breaks
    exact ties in marker selection, so the complement is taken from the text. The
    markers then match what the original annotation gives, and the run treats them as
    it treats those. The `<pop>_text` columns, which tables print, become the text of
    the complement too, so that a table pairs allele A with its own frequency.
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
    path: Path, pop: str, min_maf: float | None = None, max_maf: float | None = None
) -> tuple[Markers, AnnotationHeader]:
    """The original LINKDATAGEN Illumina annotation as the markers of a run.

    Filtered as r997 does for `-data i` (no indels, no strand-ambiguous SNPs and
    only markers with a frequency for `pop`), with duplicate rows reduced to the last.
    `min_maf` and `max_maf` are r997's `-minMAF` and `-maxMAF`, applied to the allele-A
    frequency before the duplicates are reduced (see `filter_annotation`).
    The header lists every HapMap population and names the build, which the
    annotation files do not state (see `ARRAY_BUILD`).
    """
    check_array_population(pop, HAPMAP_POPULATIONS)
    markers, _ = read_annotation(path)
    markers = dedupe_last(
        filter_annotation(markers, pop, min_maf=min_maf, max_maf=max_maf)
    )
    header = AnnotationHeader(
        meta={"format": "illumina_legacy", "build": ARRAY_BUILD},
        columns=tuple(markers.frame.columns),
        populations=HAPMAP_POPULATIONS,
        lines=1,
    )
    return markers, header


@dataclass(frozen=True)
class FinalReportFiles:
    """The FinalReports given to a run, read once each."""

    files: dict[str, list[Path]] = field(default_factory=dict)
    """Files that hold each sample, by sample name, in the order given."""
    reports: dict[tuple[str, Path], FinalReport] = field(default_factory=dict)
    """Calls of each wanted sample in each file that holds it."""
    positions_compared: int = 0
    position_agreement: float | None = None
    skipped_names: int = 0
    """Distinct SNP names in the first sample of each file, over the files, that are
    neither `rs` and digits nor an
    annotation marker, so their rows were not read."""

    def left_out(self) -> set[str]:
        """Samples that several files hold, which the run reports itself."""
        return {name for name, paths in self.files.items() if len(paths) > 1}


def position_share(compared: int, agreeing: int) -> float | None:
    """The share of compared SNPs at the annotation's position, or None when fewer
    than `MIN_POSITIONS_COMPARED` could be compared.

    Calls join the annotation by SNP name and positions come from the annotation,
    so a low share never changes the result.
    """
    if compared < MIN_POSITIONS_COMPARED:
        return None
    return agreeing / compared


def reference_positions(markers: Markers) -> dict[str, tuple[str, int | None]]:
    """Chromosome and position of each annotation marker, by SNP name."""
    frame = markers.frame
    return dict(zip(frame["id"], zip(frame["chrom"], frame["pos"], strict=True)))


def warn_of_build(off_build: dict[Path, tuple[int, float]], build: str) -> None:
    """Warn once of the files whose positions mostly differ from the annotation's,
    with the lowest share."""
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
) -> FinalReportFiles:
    """Read each FinalReport once, in full, and sort its samples.

    Calls are kept for the `wanted` samples only; the names of the others are kept
    for the matching report. Files that cannot be read are collected with their
    reasons, and the run stops after the last file, so that one message names them all.
    """
    reference = reference_positions(markers)
    files: dict[str, list[Path]] = {}
    reports: dict[tuple[str, Path], FinalReport] = {}
    unreadable: dict[Path, str] = {}
    lowest: tuple[int, float | None] = (0, None)
    off_build: dict[Path, tuple[int, float]] = {}
    skipped: set[str] = set()
    for path in paths:
        try:
            parsed = parse_final_report(
                path, wanted, reference, pass_through=markers.unfiltered_ids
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
    """Stop when any FinalReport cannot be read, naming every such file and why.

    A truncated project export may hold the individuals that matter, so the run does
    not go on without it.
    """
    if unreadable:
        listed = "; ".join(f"{path}: {reason}" for path, reason in unreadable.items())
        raise InputError(
            f"{counted(len(unreadable), 'FinalReport is', 'FinalReports are')} not "
            f"readable ({listed}); fix or remove these files and run again"
        )


def check_left_out_files(found: FinalReportFiles, used: Sequence[str]) -> None:
    """Stop when the pedigree uses a sample that several files hold, and warn of
    each other file the run leaves out."""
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
    """The unused repeated samples with their files, as run.json records them."""
    return {
        sample: [str(p) for p in found.files[sample]]
        for sample in sorted(found.left_out() - set(used))
    }


def indel_snps(reports: Sequence[FinalReport], markers: Markers) -> int:
    """Annotation markers left out because some report has an insertion or deletion
    call at them."""
    indels = set().union(*(r.indels for r in reports))
    return len(indels.intersection(markers.frame["id"].to_list()))


def read_genotypes(
    found: FinalReportFiles,
    names: Sequence[str],
    sample_ids: tuple[tuple[str, str], ...],
    markers: Markers,
    common_snps: bool = False,
) -> tuple[Markers, Genotypes, FinalReportReport]:
    """Genotypes of `sample_ids` from their FinalReports, at the annotation SNPs
    they report, in annotation order.

    `names` are the FinalReport sample names, in the order of `sample_ids`. Calls
    are recoded to copies of allele B; the returned markers are those present in the
    reports. Samples must report the same SNPs, unless `common_snps` keeps the SNPs
    that every sample reports and warns of the rest.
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
        repeated_samples=repeated,
    )
    return recoded, genotypes, report
