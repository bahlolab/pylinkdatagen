"""Messages and files written by the `annot` commands."""

import json
from contextlib import suppress
from dataclasses import asdict
from pathlib import Path

import polars as pl

from pylinkdatagen.annot.legacy import LegacyConversion
from pylinkdatagen.annot.manifest import ManifestResult
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.annotation_v2 import write_annotation_v2
from pylinkdatagen.io.output import part_path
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
    if union.alias_names:
        lines.append(
            f"Names kept as aliases of a marker at the same position and alleles: "
            f"{union.alias_names}"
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


def write_manifest_outputs(
    out: Path, report: Path | None, result: ManifestResult
) -> None:
    """Write the annotation and then the report, and give the annotation its name last.

    The annotation goes to `<out>.part` and the report is written in place. When the
    report cannot be written, the annotation at `out` is not replaced. A failed run
    removes its `.part` files.
    """
    require_gzip_name(out)
    part = part_path(out)
    try:
        write_annotation_v2(part, result.annotation, result.meta)
        if report is not None:
            try:
                write_manifest_report(report, result)
            except OSError as error:
                raise ReportWriteError(str(error)) from error
        part.replace(out)
    finally:
        # The annotation writer stages its own file beside `part`.
        with suppress(OSError):
            part.unlink(missing_ok=True)
        with suppress(OSError):
            part_path(part).unlink(missing_ok=True)
