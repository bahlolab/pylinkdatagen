"""A last check that a summary holds no sample name or family ID.

The summary is built from numbers and a fixed set of words (see `pipeline`), and
almost no text is copied from the run folder. The few cells that are copied (the
population names) are marked with `Copied`. This check is a second line of defence
for those cells only: it collects the family IDs, individual IDs, VCF sample names
and file names of the run and refuses to write a summary where a copied cell holds
one of them.

A population name from the fixed list of HapMap and 1000 Genomes codes is reference
text, not run text, and is not marked `Copied`. Any other population name, such as
a column of a custom annotation, is copied and checked. Only copied cells are
checked. The labels, headers, numbers and fixed words are the tool's own text, so a
family ID such as `F1`, an individual ID such as `father`, or a folder called `data`
cannot collide with them. Matching ignores case. A name of
four or more characters is found anywhere in a cell, and a shorter name only when it
is the whole cell.
"""

from collections.abc import Iterable, Iterator
from pathlib import Path

from pylinkdatagen.errors import InputError

MIN_SUBSTRING = 4
"""Names at least this long are searched for anywhere in a copied cell."""

NAME_PATHS = (
    "samples",
    "callable",
    "vcf.imputed_ref_per_sample",
    "x_masked",
    "sample_matching",
    "population_fit.individuals",
    "population_fit.stand_ins",
    "relatedness.no_heterozygous",
)
"""run.json fields that hold sample names or individuals, with their contents."""

FILE_PATHS = (
    "annotation.path",
    "vcfs",
    "duplicate_vcfs",
    "vcf.unknown_build_files",
    "vcf.cohort_files",
)
"""run.json fields that hold file paths."""

KEYED_BY_SAMPLE = {"callable", "vcf.imputed_ref_per_sample"}
"""Of those, the objects whose keys are VCF sample names."""


class Copied(str):
    """A table cell whose text was taken from the run folder, so it is checked."""


def under(path: str, roots: Iterable[str]) -> bool:
    """Whether a dotted path is one of `roots` or lies inside one."""
    return any(path == root or path.startswith(f"{root}.") for root in roots)


def run_json_strings(value: object, path: str = "") -> Iterator[str]:
    """The texts of run.json inside `NAME_PATHS` and `FILE_PATHS`, and sample keys."""
    if isinstance(value, dict):
        for key, item in value.items():
            if path in KEYED_BY_SAMPLE:
                yield str(key)
            yield from run_json_strings(item, f"{path}.{key}" if path else str(key))
    elif isinstance(value, list):
        for item in value:
            yield from run_json_strings(item, path)
    elif isinstance(value, str) and under(path, (*NAME_PATHS, *FILE_PATHS)):
        yield value


def file_name(text: str) -> str:
    """The last part of a path-like text, split at either kind of slash."""
    return text.replace("\\", "/").rsplit("/", 1)[-1]


def identifiers(
    names: Iterable[str], run_json: object, files: Iterable[Path]
) -> set[str]:
    """The texts that a copied cell must not hold.

    These are the pedigree's names, the sample names of run.json, and the file
    names (not the folder names) of the run's inputs and of `files`.
    """
    found = set(names)
    for text in run_json_strings(run_json):
        found.add(text)
        found.add(file_name(text))
    found.update(path.name for path in files)
    return {item.lower() for item in found if item}


def leaks(cells: Iterable[str], forbidden: set[str]) -> list[int]:
    """The lengths of the identifiers found in `cells`, never the identifiers."""
    found = []
    for item in sorted(forbidden):
        for cell in cells:
            text = cell.lower()
            if text == item or (len(item) >= MIN_SUBSTRING and item in text):
                found.append(len(item))
                break
    return found


def check_redacted(cells: Iterable[str], forbidden: set[str]) -> None:
    """Raise `InputError` when a copied cell holds an identifier; omit the identifier."""
    if found := leaks(list(cells), forbidden):
        raise InputError(
            f"Not writing the summary: {len(found)} text(s) copied from the run "
            "folder match a name from the run. Nothing was written. Rename the "
            "individual or the population, or report this as a bug."
        )
