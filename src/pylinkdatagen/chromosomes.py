r"""Chromosome names and numbers, genome builds and pseudoautosomal regions.

r997 numbers chromosomes in `split_snps_to_chromos` (linkdatagen.pl L3887-3925), and
its sorting, selection and linkage writers all use that numbering, as
`chromosome_numbers` does here. Its Mendel and sex checks (`mendelian_errors`,
L2963-3762) match names with their own patterns (`eq "X"`, `=~ /X\z/`), kept in
`pylinkdatagen.qc.chromosome_classes`.
"""

import re
from collections.abc import Collection

import polars as pl

from pylinkdatagen.errors import InputError

AUTOSOMES = tuple(str(c) for c in range(1, 23))
AUTOSOMES_AND_X = (*AUTOSOMES, "X")

X_CHROMOSOME = 23
"""r997 numbers chromosomes 1 to 22, then X as 23."""

OTHER = 0
"""Chromosome number for markers r997 never orders or selects (Y, MT, XY, ...)."""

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
    """Chromosome name without a `chr` prefix, with 23 written as X."""
    bare = chrom.removeprefix("chr")
    return "X" if bare == "23" else bare


def bare_chroms(chrom: pl.Expr) -> pl.Expr:
    """`bare_chrom` on a column."""
    bare = chrom.cast(pl.String).str.strip_prefix("chr")
    return pl.when(bare == "23").then(pl.lit("X")).otherwise(bare)


def chromosome_numbers(chrom: pl.Expr) -> pl.Expr:
    """r997's chromosome number (1-23, or `OTHER`) for annotation chromosome names.

    Names with no digit are X (23) when they end in X and `OTHER` otherwise; names
    with a digit take the number at their start, as Perl numifies them (so
    `1_random` is 1), and `OTHER` when that is not 1 to 23.
    """
    lead = chrom.str.extract(r"^\s*(\d+)", 1).cast(pl.Int64, strict=False)
    return (
        pl.when(chrom.is_null())
        .then(pl.lit(OTHER, pl.Int64))
        .when(~chrom.str.contains(r"\d"))
        .then(
            pl.when(chrom.str.ends_with("X"))
            .then(pl.lit(X_CHROMOSOME, pl.Int64))
            .otherwise(pl.lit(OTHER, pl.Int64))
        )
        .when(lead.is_between(1, X_CHROMOSOME))
        .then(lead)
        .otherwise(pl.lit(OTHER, pl.Int64))
    )


def chromosome_number(chrom: str | None) -> int:
    """`chromosome_numbers` for one name."""
    return pl.select(chromosome_numbers(pl.lit(chrom, pl.String))).item()


def included_chromosomes(regions: Collection[str] | None) -> tuple[int, ...]:
    """Chromosomes 1 to 23 that r997 outputs given the `-regions` chromosome names."""
    if not regions:
        return tuple(range(1, X_CHROMOSOME + 1))
    return tuple(
        c
        for c in range(1, X_CHROMOSOME + 1)
        if str(c) in regions or (c == X_CHROMOSOME and "X" in regions)
    )
