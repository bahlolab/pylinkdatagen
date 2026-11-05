"""Chromosome names, genome builds and pseudoautosomal regions."""

import re

from pylinkdatagen.errors import InputError

AUTOSOMES = tuple(str(c) for c in range(1, 23))
AUTOSOMES_AND_X = (*AUTOSOMES, "X")

PSEUDOAUTOSOMAL = {
    "GRCh37": ((60_001, 2_699_520), (154_931_044, 155_260_560)),
    "GRCh38": ((10_001, 2_781_479), (155_701_383, 156_030_895)),
}
"""X pseudoautosomal regions (1-based, inclusive) by build."""

BUILD_ALIASES = {
    "grch37": "GRCh37",
    "hg19": "GRCh37",
    "b37": "GRCh37",
    "hs37": "GRCh37",
    "grch38": "GRCh38",
    "hg38": "GRCh38",
}
"""Lower-case build name prefixes and the build they mean."""


def canonical_build(name: str) -> str | None:
    """The build a name refers to (`hg38`, `GRCh38.p14` -> `GRCh38`), or None."""
    found = re.match(r"[a-z]+\d+", name.strip().lower())
    return BUILD_ALIASES.get(found[0]) if found else None


def pseudoautosomal_regions(build: str) -> tuple[tuple[int, int], ...]:
    """X pseudoautosomal regions of a build, by any of its names."""
    canonical = canonical_build(build)
    if canonical is None:
        known = ", ".join(sorted(set(BUILD_ALIASES.values())))
        raise InputError(
            f"genome build {build!r} has no known X pseudoautosomal regions; "
            f"the annotation's ##build must be one of {known} (or an alias)"
        )
    return PSEUDOAUTOSOMAL[canonical]


def bare_chrom(chrom: str) -> str:
    """Chromosome name without a `chr` prefix."""
    return chrom.removeprefix("chr")
