"""Anonymous labels for pedigree individuals, from their position in the pedigree.

A label never holds a family ID, an individual ID or a VCF sample name. It names the
family by the order its first row appears in the pedigree, the generation counted
from the founders, and an index among the family's individuals of that generation,
also in pedigree order. Two runs on the same pedigree file give the same labels.
"""

from dataclasses import dataclass

from pylinkdatagen.errors import InputError

SEX_WORDS = {"1": "male", "2": "female"}
AFFECTED_WORDS = {"2": "yes", "1": "no"}


@dataclass(frozen=True)
class PedigreeRow:
    """One row of `pedigree.txt`; the IDs are used to join tables and then dropped."""

    fid: str
    iid: str
    pid: str
    mid: str
    sex: str
    affected: str
    genotyped: bool


@dataclass(frozen=True)
class Individual:
    """An individual's anonymous label and the pedigree facts it stands for."""

    label: str
    family: str
    generation: int
    founder: bool
    sex: str
    affected: str
    genotyped: bool
    father: str
    mother: str


def generation_of(
    key: tuple[str, str],
    parents: dict[tuple[str, str], tuple[str, str]],
    memo: dict[tuple[str, str], int],
    visiting: frozenset[tuple[str, str]] = frozenset(),
) -> int:
    """Generations from the founders along the longest line of descent.

    A founder is generation 0, and so is a parent without a row of its own. A
    pedigree where an individual descends from itself is an error.
    """
    if key in memo:
        return memo[key]
    if key in visiting:
        raise InputError("The pedigree has an individual who descends from itself")
    father, mother = parents.get(key, ("", ""))
    if not father:
        memo[key] = 0
        return 0
    fid = key[0]
    above = visiting | {key}
    value = 1 + max(
        generation_of((fid, father), parents, memo, above),
        generation_of((fid, mother), parents, memo, above),
    )
    memo[key] = value
    return value


def label_individuals(
    rows: list[PedigreeRow],
) -> dict[tuple[str, str], Individual]:
    """Each pedigree individual's label, by its (FID, IID), in pedigree order."""
    parents = {
        (row.fid, row.iid): (row.pid, row.mid)
        for row in rows
        if row.pid != "0" or row.mid != "0"
    }
    row_keys = {(row.fid, row.iid) for row in rows}
    families: dict[str, int] = {}
    memo: dict[tuple[str, str], int] = {}
    counters: dict[tuple[str, int], int] = {}
    labelled: dict[tuple[str, str], Individual] = {}
    for row in rows:
        key = (row.fid, row.iid)
        family = f"F{families.setdefault(row.fid, len(families) + 1)}"
        generation = generation_of(key, parents, memo)
        index = counters.get((family, generation), 0) + 1
        counters[(family, generation)] = index
        labelled[key] = Individual(
            label=f"{family}.G{generation}.{index}",
            family=family,
            generation=generation,
            founder=key not in parents,
            sex=SEX_WORDS.get(row.sex, "unknown"),
            affected=AFFECTED_WORDS.get(row.affected, "unknown"),
            genotyped=row.genotyped,
            father="",
            mother="",
        )
    return {
        key: attach_parents(person, key, parents, labelled, row_keys)
        for key, person in labelled.items()
    }


def attach_parents(
    person: Individual,
    key: tuple[str, str],
    parents: dict[tuple[str, str], tuple[str, str]],
    labelled: dict[tuple[str, str], Individual],
    row_keys: set[tuple[str, str]],
) -> Individual:
    """`person` with its parents' labels, or `-` for a parent without a row."""
    father, mother = parents.get(key, ("", ""))

    def label_of(parent: str) -> str:
        parent_key = (key[0], parent)
        return labelled[parent_key].label if parent_key in row_keys else "-"

    return Individual(
        label=person.label,
        family=person.family,
        generation=person.generation,
        founder=person.founder,
        sex=person.sex,
        affected=person.affected,
        genotyped=person.genotyped,
        father=label_of(father) if father else "-",
        mother=label_of(mother) if mother else "-",
    )
