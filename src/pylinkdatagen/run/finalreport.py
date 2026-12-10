"""Illumina FinalReports as the genotype input of `linkdatagen run`.

The file reader and the recode are r997's (`io.genotypes.illumina`, `match`); this
module adds what a run needs around them: finding each sample's file by the sample
ID inside it (a file may hold several samples), the legacy Illumina annotation as a
run annotation, and the checks that stop a run on the wrong build or on files that
do not belong together.
"""

import warnings
import zlib
from collections.abc import Collection, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from pylinkdatagen.errors import InputError, LinkdatagenWarning
from pylinkdatagen.io.annotation import (
    dedupe_last,
    filter_annotation,
    read_annotation,
    sniff_format,
)
from pylinkdatagen.io.annotation_v2 import AnnotationHeader
from pylinkdatagen.io.genotypes.illumina import (
    FinalReport,
    combine_final_reports,
    name_from_file,
    parse_final_report,
)
from pylinkdatagen.match import intersect, recode_illumina
from pylinkdatagen.model import (
    HAPMAP_POPULATIONS,
    AnnotationFormat,
    Genotypes,
    Markers,
)
from pylinkdatagen.run.samples import counted

ARRAY_BUILD = "GRCh37"
"""Build of the original LINKDATAGEN Illumina annotations (`physical_position_build37`)."""
MIN_POSITIONS_COMPARED = 100
"""Fewest SNPs whose positions must be comparable before the build check can warn."""
SHOWN_MISSING = 5
"""Pedigree samples named in a warning about an unreadable file."""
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
    repeated_samples: dict[str, list[str]] = field(default_factory=dict)
    """Files of each sample that several files hold, when no individual uses it."""
    unreadable_files: dict[str, str] = field(default_factory=dict)
    """Files that are not readable FinalReports, with the reason, left out."""
    duplicate_files: list[str] = field(default_factory=list)
    """Paths that named a file already given, for example through a link; not read."""


def array_annotation(path: Path, pop: str) -> tuple[Markers, AnnotationHeader]:
    """The original LINKDATAGEN Illumina annotation as the markers of a run.

    Filtered as r997 does for `-data i` (no indels, no strand-ambiguous SNPs and
    only markers with a frequency for `pop`), with duplicate rows reduced to the last.
    The header lists every HapMap population and names the build, which the
    annotation files do not state (see `ARRAY_BUILD`).
    """
    fmt = sniff_format(path)
    if fmt is AnnotationFormat.LINKDATAGEN:
        raise InputError(
            f"{path} is a version-2 annotation, which --finalreport does not read yet; "
            "give an Illumina annotation from the original LINKDATAGEN (annotIllumina)"
        )
    if fmt is not AnnotationFormat.ILLUMINA_LEGACY:
        raise InputError(
            f"{path} is not an Illumina annotation from the original LINKDATAGEN "
            f"(it looks like a {fmt} file); --finalreport needs one, such as "
            "annotIllumina/annot610.txt"
        )
    if pop not in HAPMAP_POPULATIONS:
        raise InputError(
            f"population {pop} is not in the annotation; "
            f"choose from {', '.join(HAPMAP_POPULATIONS)}"
        )
    markers, _ = read_annotation(path)
    markers = dedupe_last(filter_annotation(markers, pop))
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
    unreadable: dict[Path, str] = field(default_factory=dict)
    """Files that are not FinalReports, with the reason."""
    wanted: frozenset[str] = frozenset()
    """Sample names the pedigree looks for; calls are kept for these only."""
    positions_compared: int = 0
    position_agreement: float | None = None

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


def reference_positions(markers: Markers) -> dict[str, tuple[str, int]]:
    """Chromosome and position of each annotation marker, by SNP name."""
    frame = markers.frame
    return dict(zip(frame["id"], zip(frame["chrom"], frame["pos"], strict=True)))


def warn_of_build(off_build: dict[Path, tuple[int, float]]) -> None:
    """Warn once of the files whose positions mostly differ from the annotation's,
    with the lowest share."""
    if not off_build:
        return
    path, (compared, share) = min(off_build.items(), key=lambda item: item[1][1])
    detail = f"{path} with {share:.0%} of {compared} SNPs"
    if len(off_build) == 1:
        head = (
            f"{path} has under {MIN_POSITION_AGREEMENT:.0%} of its SNPs at the "
            "annotation's position, so it is probably on another build than the "
            f"annotation (build 37); {detail[len(str(path)) + 1 :]}"
        )
    else:
        head = (
            f"{len(off_build)} FinalReports have under {MIN_POSITION_AGREEMENT:.0%} "
            "of their SNPs at the annotation's position, so they are probably on "
            f"another build than the annotation (build 37); the lowest is {detail}"
        )
    warnings.warn(
        f"{head}. Calls are matched by SNP name and positions are taken "
        "from the annotation, so the run goes on",
        FinalReportWarning,
        stacklevel=3,
    )


def read_files(
    paths: Sequence[Path], wanted: Collection[str], markers: Markers
) -> FinalReportFiles:
    """Read each FinalReport once, in full, and sort its samples.

    Calls are kept for the `wanted` samples only; the names of the others are kept
    for the matching report. A file that cannot be read is set aside with its reason,
    so that one stray file in a folder does not stop the run.
    """
    reference = reference_positions(markers)
    files: dict[str, list[Path]] = {}
    reports: dict[tuple[str, Path], FinalReport] = {}
    unreadable: dict[Path, str] = {}
    lowest: tuple[int, float | None] = (0, None)
    off_build: dict[Path, tuple[int, float]] = {}
    for path in paths:
        try:
            parsed = parse_final_report(path, wanted, reference)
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
        share = position_share(parsed.compared, parsed.agreeing)
        if share is not None and share < MIN_POSITION_AGREEMENT:
            off_build[path] = (parsed.compared, share)
        if share is not None and (lowest[1] is None or share < lowest[1]):
            lowest = (parsed.compared, share)
    warn_of_build(off_build)
    return FinalReportFiles(
        files, reports, unreadable, frozenset(wanted), lowest[0], lowest[1]
    )


def check_unreadable_files(found: FinalReportFiles) -> None:
    """Warn of each unreadable file, with the pedigree samples that no readable file
    holds, so that someone who lost a project export sees who is missing.

    Stops when an unreadable file's name is a sample that the pedigree looks for and
    no readable file holds, or when no sample that the pedigree looks for has a
    readable file.
    """
    if not found.unreadable:
        return
    missing = sorted(found.wanted - set(found.files))
    listed = "; ".join(f"{p}: {reason}" for p, reason in found.unreadable.items())
    for path, reason in found.unreadable.items():
        if name_from_file(path) in missing:
            raise InputError(f"{path} is not a readable FinalReport: {reason}")
    if not found.wanted & set(found.files):
        raise InputError(
            f"no pedigree sample has a readable FinalReport; not readable: {listed}"
        )
    shown = ", ".join(missing[:SHOWN_MISSING])
    more = (
        f" and {len(missing) - SHOWN_MISSING} more"
        if len(missing) > SHOWN_MISSING
        else ""
    )
    names = counted(
        len(missing), "pedigree sample name has", "pedigree sample names have"
    )
    for path, reason in found.unreadable.items():
        warnings.warn(
            f"{path} is not a readable FinalReport and was skipped: {reason}. "
            f"{names} no FinalReport sample"
            f"{f' ({shown}{more})' if missing else ''}",
            FinalReportWarning,
            stacklevel=2,
        )


def check_left_out_files(found: FinalReportFiles, used: Sequence[str]) -> None:
    """Stop when the pedigree uses a sample that several files hold, and warn of
    each other file the run leaves out."""
    for sample in used:
        if sample in found.left_out():
            files = " and ".join(str(p) for p in found.files[sample])
            raise InputError(f"{files} are all FinalReports of sample {sample}")
    for sample in sorted(found.left_out() - set(used)):
        warnings.warn(
            f"{len(found.files[sample])} FinalReports hold sample {sample} "
            f"({', '.join(map(str, found.files[sample]))}); none is used because no "
            "pedigree individual has that name",
            FinalReportWarning,
            stacklevel=2,
        )


def left_out_record(
    found: FinalReportFiles, used: Collection[str]
) -> tuple[dict[str, list[str]], dict[str, str]]:
    """The unused repeated samples with their files, and the unreadable files with
    their reasons, as run.json records them."""
    repeated = {
        sample: [str(p) for p in found.files[sample]]
        for sample in sorted(found.left_out() - set(used))
    }
    return repeated, {str(p): reason for p, reason in found.unreadable.items()}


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
            raise InputError(
                f"sample {name} in {found.files[name][0]} has no SNP names like rs123 "
                "(the reader keeps only rs names)"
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
    recoded, genotypes, unrecoded = recode_illumina(matched_markers, matched_calls)
    if unrecoded:
        warnings.warn(
            f"{unrecoded} FinalReport calls have alleles other than the annotation "
            "SNP's two and were set missing; check that the annotation is for the "
            "same chip and that the FinalReports give Top-strand alleles",
            FinalReportWarning,
            stacklevel=2,
        )
    repeated, unreadable = left_out_record(found, names)
    report = FinalReportReport(
        snps_in_reports=match.genotyped,
        absent_from_annotation=match.absent_from_annotation,
        absent_from_reports=match.absent_from_genotypes,
        matched=match.matched,
        unrecoded_calls=unrecoded,
        positions_compared=found.positions_compared,
        position_agreement=found.position_agreement,
        indel_snps=in_indels,
        repeated_samples=repeated,
        unreadable_files=unreadable,
    )
    return recoded, genotypes, report
