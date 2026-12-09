"""Writer for the redacted summary: tab-separated tables under `##` headings."""

from pathlib import Path

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.output import write_text
from pylinkdatagen.summary.guard import Copied, check_redacted
from pylinkdatagen.summary.pipeline import RedactedSummary

TITLE = "# linkdatagen redacted summary"
INTRO = (
    (
        "# Individuals are labelled F<n>.G<generation>.<index>. F<n> numbers the "
        "groups of individuals in the order they first appear in the PED file, "
        "G<generation> counts from the founders, and the index counts the group's "
        "individuals of that generation in file order."
    ),
    (
        "# This file holds counts, scores and positions in the PED file. It holds no "
        "sample names, IDs from the PED file, marker names, paths or genotypes."
    ),
)


def render(summary: RedactedSummary) -> str:
    """The summary as text: a title, then each section with its header and rows."""
    lines = [TITLE, *INTRO]
    for section in summary.sections:
        lines += ["", f"## {section.name}"]
        if section.note:
            lines.append(f"# {section.note}")
        lines.append("\t".join(section.header))
        lines += ("\t".join(row) for row in section.rows)
    return "\n".join(lines) + "\n"


def copied_cells(summary: RedactedSummary) -> list[str]:
    """The cells whose text was copied from the run folder."""
    return [
        cell
        for section in summary.sections
        for row in section.rows
        for cell in row
        if isinstance(cell, Copied)
    ]


def write_summary(path: Path, summary: RedactedSummary, forbidden: set[str]) -> None:
    """Write the summary to `path`, but only if it holds none of `forbidden`.

    Nothing is written, and an existing file is left as it is, when the check fails.
    """
    text = render(summary)
    check_redacted(copied_cells(summary), forbidden)
    if path.is_dir():
        raise InputError("--out is a folder; give a file name")
    write_text(path, text)
