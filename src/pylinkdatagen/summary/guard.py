"""A last check that a summary holds nothing that identifies a person or a place.

The summary is built only from numbers and a few fixed words (see `pipeline`), so
this check is a second line of defence. It collects every identifier the run folder
knows (family IDs, individual IDs, VCF sample names, file and folder names) and
refuses to write a summary that contains one.

An identifier of four or more characters is found anywhere in the text. A shorter
one that has a letter in it is found as a whole word. A shorter one made only of
digits, such as the IID `3`, cannot be told from a count, so only the way the
summary is built keeps it out.
"""

import re
from collections.abc import Iterable, Iterator
from pathlib import Path

from pylinkdatagen.errors import InputError

MIN_SUBSTRING = 4
"""Identifiers at least this long are searched for anywhere in the text."""

IDENTIFYING_PATHS = (
    "annotation.path",
    "vcfs",
    "duplicate_vcfs",
    "samples",
    "callable",
    "vcf.imputed_ref_per_sample",
    "vcf.unknown_build_files",
    "vcf.cohort_files",
    "x_masked",
    "sample_matching",
    "population_fit.individuals",
    "population_fit.stand_ins",
    "relatedness.no_heterozygous",
)
"""run.json fields that hold sample names, individuals or paths, with their contents."""

KEYED_BY_SAMPLE = {"callable", "vcf.imputed_ref_per_sample"}
"""Of those, the objects whose keys are VCF sample names."""

PATH_SPLIT = re.compile(r"[\\/]")
WORD_EDGE = r"(?<![A-Za-z0-9_]){}(?![A-Za-z0-9_])"


def under(path: str, roots: Iterable[str]) -> bool:
    """Whether a dotted path is one of `roots` or lies inside one."""
    return any(path == root or path.startswith(f"{root}.") for root in roots)


def run_json_strings(value: object, path: str = "") -> Iterator[str]:
    """The texts of run.json that can identify someone or somewhere.

    These are the texts inside `IDENTIFYING_PATHS`, the keys of the objects keyed by
    sample name, and any other text that looks like a path.
    """
    if isinstance(value, dict):
        for key, item in value.items():
            if path in KEYED_BY_SAMPLE:
                yield str(key)
            yield from run_json_strings(item, f"{path}.{key}" if path else str(key))
    elif isinstance(value, list):
        for item in value:
            yield from run_json_strings(item, path)
    elif isinstance(value, str) and (
        under(path, IDENTIFYING_PATHS) or PATH_SPLIT.search(value)
    ):
        yield value


def path_parts(text: str) -> Iterator[str]:
    """A path-like text and its folder and file names.

    Parts under four characters (`run`, `out`, `tmp`) are left out, because they are
    ordinary words that a folder can share with the summary's own wording. File name
    stems are left out too, since `pedigree.ped` would otherwise rule out the word
    `pedigree`. The summary's wording keeps clear of file name stems by itself.
    """
    is_path = PATH_SPLIT.search(text) is not None
    if is_path or len(text) >= MIN_SUBSTRING:
        yield text
    if is_path:
        for part in PATH_SPLIT.split(text):
            if len(part) >= MIN_SUBSTRING:
                yield part


def identifiers(
    names: Iterable[str], run_json: object, paths: Iterable[Path]
) -> set[str]:
    """The texts that must not appear in the summary."""
    found = set(names)
    for text in run_json_strings(run_json):
        found.add(text)
        found.update(path_parts(text))
    for path in paths:
        found.update(path_parts(str(path)))
        found.update(path_parts(str(path.resolve())))
    return {item for item in found if len(item) > 1 and not item.isdigit()}


def leaks(text: str, forbidden: set[str]) -> list[int]:
    """The lengths of the identifiers found in `text`, never the identifiers."""
    found = []
    for item in sorted(forbidden):
        if len(item) >= MIN_SUBSTRING:
            hit = item in text
        else:
            hit = re.search(WORD_EDGE.format(re.escape(item)), text) is not None
        if hit:
            found.append(len(item))
    return found


def check_redacted(text: str, forbidden: set[str]) -> None:
    """Raise `InputError` when `text` holds an identifier; the message omits it."""
    if found := leaks(text, forbidden):
        raise InputError(
            f"Not writing the summary: it would contain {len(found)} name(s) or path "
            "part(s) from the run folder. Nothing was written. Rename the run "
            "folder or the individual, or report this as a bug."
        )
