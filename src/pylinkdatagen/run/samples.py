"""How `linkdatagen run` matched pedigree individuals to VCF samples.

The r997 reading path does not use this module: the affection check and the
matching report apply to `linkdatagen run` only.
"""

from collections.abc import Collection, Sequence
from dataclasses import dataclass

import polars as pl

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.pedigree import SampleNames
from pylinkdatagen.model import SampleMap

AFFECTION_CODES = frozenset({"0", "1", "2"})
"""Valid affection codes: unknown, unaffected, affected."""
AFFECTED = "2"
SHOWN = 10
"""Names shown in one warning before the rest are left to run.json."""
NO_MATCH_SHOWN = 5
"""Names of each kind shown when no individual matches a sample."""
VCF_KIND = "VCF"
FINAL_REPORT_KIND = "FinalReport"
"""Kinds of genotype file whose samples are matched, as messages name them."""


@dataclass(frozen=True)
class Individual:
    """A pedigree individual and the VCF sample name looked for."""

    fid: str
    iid: str
    sample: str

    def __str__(self) -> str:
        label = f"{self.fid} {self.iid}"
        return label if self.sample == self.iid else f"{label} (sample {self.sample})"


@dataclass(frozen=True)
class FamilyTyping:
    """Members of one family, and how many of them have a VCF sample."""

    family: str
    members: int
    typed: int
    affected: int
    typed_affected: int


@dataclass(frozen=True)
class SampleMatching:
    """Pedigree individuals and VCF samples left unmatched, and typing per family."""

    unmatched_individuals: tuple[Individual, ...]
    unused_vcf_samples: tuple[str, ...]
    untyped_affected: tuple[Individual, ...]
    families: tuple[FamilyTyping, ...]


def check_affection(frame: pl.DataFrame) -> None:
    """Stop on the first affection code that is not 0, 1 or 2."""
    bad = frame.filter(~pl.col("affection").is_in(AFFECTION_CODES))
    if bad.is_empty():
        return
    fid, iid, code = bad.select("fid", "iid", "affection").row(0)
    raise InputError(
        f"pedigree individual {fid} {iid} has affection code {code}; codes must be "
        "0 (unknown), 1 (unaffected) or 2 (affected), and missing must be written "
        "as 0 (not -9)"
    )


def unmatched_individuals(
    frame: pl.DataFrame, samples: SampleMap, renames: SampleNames
) -> tuple[Individual, ...]:
    """Pedigree individuals without a VCF sample, in pedigree order."""
    return tuple(
        Individual(fid, iid, renames.name(fid, iid))
        for (fid, iid), typed in zip(
            frame.select("fid", "iid").iter_rows(),
            samples.genotyped_mask(),
            strict=True,
        )
        if not typed
    )


def untyped_affected(
    frame: pl.DataFrame, unmatched: Sequence[Individual]
) -> tuple[Individual, ...]:
    """The affected individuals among `unmatched`."""
    affected = set(
        frame.filter(pl.col("affection") == AFFECTED).select("fid", "iid").iter_rows()
    )
    return tuple(i for i in unmatched if (i.fid, i.iid) in affected)


def family_typing(frame: pl.DataFrame, samples: SampleMap) -> tuple[FamilyTyping, ...]:
    """Members, typed, affected and typed affected counts per family, in file order."""
    counts = (
        frame.with_columns(
            typed=pl.Series(samples.genotyped_mask()),
            affected=pl.col("affection") == AFFECTED,
        )
        .group_by("fid", maintain_order=True)
        .agg(
            members=pl.len(),
            typed=pl.col("typed").sum(),
            affected=pl.col("affected").sum(),
            typed_affected=(pl.col("typed") & pl.col("affected")).sum(),
        )
    )
    return tuple(
        FamilyTyping(fid, *(int(n) for n in rest)) for fid, *rest in counts.iter_rows()
    )


def sample_matching(
    frame: pl.DataFrame,
    samples: SampleMap,
    renames: SampleNames,
    used: Collection[str],
    available: Collection[str],
) -> SampleMatching:
    """Report how pedigree individuals matched the `available` VCF samples."""
    unmatched = unmatched_individuals(frame, samples, renames)
    return SampleMatching(
        unmatched_individuals=unmatched,
        unused_vcf_samples=tuple(sorted(set(available) - set(used))),
        untyped_affected=untyped_affected(frame, unmatched),
        families=family_typing(frame, samples),
    )


def listing(items: Sequence[object], limit: int = SHOWN) -> str:
    """Up to `limit` items, comma-separated, with a count of the rest."""
    shown = ", ".join(str(item) for item in items[:limit])
    rest = len(items) - limit
    return f"{shown} and {rest} more" if rest > 0 else shown


def no_match_message(
    looked_for: Sequence[str], available: Collection[str], kind: str = VCF_KIND
) -> str:
    """The error when no pedigree individual matches a sample of the `kind` of
    genotype file, with examples."""
    return (
        f"no pedigree individual matches a {kind} sample name; looked for "
        f"{listing(looked_for, NO_MATCH_SHOWN)}; the {kind}s have "
        f"{listing(sorted(available), NO_MATCH_SHOWN)}"
    )


def counted(n: int, one: str, many: str) -> str:
    """`n` and the phrase that agrees with it."""
    return f"{n} {one if n == 1 else many}"


def family_warnings(family: FamilyTyping) -> list[str]:
    """Warnings for a family too sparsely typed for linkage."""
    warnings = []
    if family.typed < 2:
        members = counted(family.typed, "typed member", "typed members")
        warnings.append(
            f"family {family.family} has {members}; linkage needs at least two"
        )
    if family.affected > 0 and family.typed_affected == 0:
        warnings.append(f"family {family.family} has no typed affected member")
    return warnings


def list_warning(items: Sequence[object], one: str, many: str) -> list[str]:
    """A warning naming `items`, or none when there are none."""
    if not items:
        return []
    note = " (all listed in run.json)" if len(items) > SHOWN else ""
    return [f"{counted(len(items), one, many)}: {listing(items)}{note}"]


def matching_warnings(matching: SampleMatching, kind: str = VCF_KIND) -> list[str]:
    """One line per gap in the matching, for standard error.

    Untyped affected individuals get their own warning, so the general one lists
    only the other unmatched individuals. `kind` names the genotype files.
    """
    affected = set(matching.untyped_affected)
    others = [i for i in matching.unmatched_individuals if i not in affected]
    return [
        *list_warning(
            others,
            f"unaffected or unknown pedigree individual has no {kind} sample and is "
            "untyped",
            f"unaffected or unknown pedigree individuals have no {kind} sample and "
            "are untyped",
        ),
        *list_warning(
            matching.unused_vcf_samples,
            f"{kind} sample is not in the pedigree and is not used",
            f"{kind} samples are not in the pedigree and are not used",
        ),
        *list_warning(
            matching.untyped_affected,
            f"affected individual has no {kind} sample and is untyped",
            f"affected individuals have no {kind} sample and are untyped",
        ),
        *(w for family in matching.families for w in family_warnings(family)),
    ]
