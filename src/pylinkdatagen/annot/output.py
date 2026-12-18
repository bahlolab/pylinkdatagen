"""Messages and files written by the `annot` commands."""

import json
import shutil
import tempfile
from dataclasses import asdict
from pathlib import Path

import polars as pl

from pylinkdatagen.annot.legacy import LegacyConversion
from pylinkdatagen.annot.manifest import ManifestResult
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.annotation_v2 import write_annotation_v2
from pylinkdatagen.resources.panel import exclusion_counts


def conflict_lines(exclusions: pl.DataFrame) -> list[str]:
    """Positions dropped for each panel conflict cause, then in total."""
    lines = [
        f"Panel conflicts, {cause}: {count} positions"
        for cause, count in exclusion_counts(exclusions).items()
    ]
    total = exclusions.select("chrom", "pos").n_unique()
    return [*lines, f"Panel conflicts, total: {total} positions"]


def require_gzip_name(path: Path) -> None:
    if path.suffix != ".gz":
        raise InputError(
            f"{path}: the annotation is written as gzip, so the name must end in .gz"
        )


def write_legacy_conversion(path: Path, conversion: LegacyConversion) -> None:
    """Write the converted annotation as deterministic gzip."""
    require_gzip_name(path)
    write_annotation_v2(
        path, conversion.annotation, conversion.meta, round_frequencies=False
    )


def count_lines(result: ManifestResult) -> list[str]:
    lines: list[str] = []
    for name, counts in result.counts.items():
        lines += [
            f"{name}: {counts.probes} probes, {counts.with_rs} with an rs ID in the name",
            *(f"  name kind {kind}: {n}" for kind, n in counts.names.items()),
            f"  insertions and deletions: {counts.indels}",
            f"  strand-ambiguous SNPs (A/T, C/G): {counts.ambiguous}",
            f"  probes with a repeated name: {counts.duplicate_names}",
            f"  markers sharing a position with another: {counts.duplicate_positions}",
            *(f"  left out, {why}: {n}" for why, n in counts.dropped.items() if n),
        ]
    union = result.union
    total = len(result.counts)
    lines += [
        f"Before the position reduction and the frequency join, markers kept by {n} of "
        f"{total} manifests: {count}"
        for n, count in union.in_manifests.items()
    ]
    if union.conflicting_names:
        lines.append(
            f"Names left out for a different place, alleles or kind (SNV or indel): {union.conflicting_names}"
        )
    if union.repeated_names:
        lines.append(
            f"Names left out because a manifest repeats them: {union.repeated_names}"
        )
    if union.reduced_markers:
        lines.append(
            "Markers left out as copies of another marker at the same position and "
            f"alleles: {union.reduced_markers}"
        )
    lines += [f"Left out, {why}: {n}" for why, n in union.dropped.items() if n]
    return lines


def write_manifest_report(path: Path, result: ManifestResult) -> None:
    """Write the manifest and union counts as JSON."""
    summary = {
        "manifests": {name: asdict(c) for name, c in result.counts.items()},
        "union": asdict(result.union),
    }
    path.write_text(json.dumps(summary, indent=2) + "\n")


class ReportWriteError(OSError):
    """The `--report` file could not be written."""


def write_manifest_annotation(path: Path, result: ManifestResult) -> None:
    """Write the manifest annotation as deterministic gzip."""
    require_gzip_name(path)
    write_annotation_v2(path, result.annotation, result.meta)


def write_manifest_outputs(
    out: Path, report: Path | None, result: ManifestResult
) -> None:
    """Write the annotation and the report so that a failure leaves older files as they were.

    Both go to temporary folders beside their final names (unique names, so nothing
    existing can be overwritten), and are renamed into place only when both are
    complete, the annotation first. The temporary folders are removed on any outcome.
    """
    require_gzip_name(out)
    folders = [Path(tempfile.mkdtemp(prefix=".linkdatagen-", dir=out.parent))]
    try:
        staged_out = folders[0] / out.name
        write_manifest_annotation(staged_out, result)
        staged_report = None
        if report is not None:
            try:
                folders.append(
                    Path(tempfile.mkdtemp(prefix=".linkdatagen-", dir=report.parent))
                )
                staged_report = folders[1] / report.name
                write_manifest_report(staged_report, result)
            except OSError as error:
                raise ReportWriteError(str(error)) from error
        staged_out.replace(out)
        if report is not None and staged_report is not None:
            try:
                staged_report.replace(report)
            except OSError as error:
                raise ReportWriteError(str(error)) from error
    finally:
        for folder in folders:
            shutil.rmtree(folder, ignore_errors=True)
