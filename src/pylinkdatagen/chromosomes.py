r"""Chromosome names and numbers, genome builds and pseudoautosomal regions.

r997 numbers chromosomes in `split_snps_to_chromos` (linkdatagen.pl L3887-3925), and
its sorting, selection and linkage writers all use that numbering, as
`chromosome_numbers` does here. Its Mendel and sex checks (`mendelian_errors`,
L2963-3762) match names with their own patterns (`eq "X"`, `=~ /X\z/`), kept in
`pylinkdatagen.qc.chromosome_classes`.
"""

import re
from collections.abc import Collection, Mapping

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

# Sequence lengths of the assembled chromosomes, as given in the NCBI assembly
# reports for GRCh37.p13 (GCF_000001405.25) and GRCh38.p14 (GCF_000001405.40).
# Patch releases do not change them. No chromosome has the same length in both.
CHROMOSOME_LENGTHS = {
    "GRCh37": {
        "1": 249_250_621, "2": 243_199_373, "3": 198_022_430, "4": 191_154_276,
        "5": 180_915_260, "6": 171_115_067, "7": 159_138_663, "8": 146_364_022,
        "9": 141_213_431, "10": 135_534_747, "11": 135_006_516, "12": 133_851_895,
        "13": 115_169_878, "14": 107_349_540, "15": 102_531_392, "16": 90_354_753,
        "17": 81_195_210, "18": 78_077_248, "19": 59_128_983, "20": 63_025_520,
        "21": 48_129_895, "22": 51_304_566, "X": 155_270_560,
    },
    "GRCh38": {
        "1": 248_956_422, "2": 242_193_529, "3": 198_295_559, "4": 190_214_555,
        "5": 181_538_259, "6": 170_805_979, "7": 159_345_973, "8": 145_138_636,
        "9": 138_394_717, "10": 133_797_422, "11": 135_086_622, "12": 133_275_309,
        "13": 114_364_328, "14": 107_043_718, "15": 101_991_189, "16": 90_338_345,
        "17": 83_257_441, "18": 80_373_285, "19": 58_617_616, "20": 64_444_167,
        "21": 46_709_983, "22": 50_818_468, "X": 156_040_895,
    },
}  # fmt: skip
"""Lengths in bp of chromosomes 1 to 22 and X by build."""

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


def contig_build(lengths: Mapping[str, int]) -> str | None:
    """The known build matching every declared length of chromosomes 1 to 22 and X.

    `lengths` is keyed by bare chromosome name; other contigs are ignored. None when
    no such chromosome is declared or the lengths match no single known build.
    """
    declared = {c: n for c, n in lengths.items() if c in AUTOSOMES_AND_X}
    if not declared:
        return None
    for build, known in CHROMOSOME_LENGTHS.items():
        if all(known[c] == n for c, n in declared.items()):
            return build
    return None


def bare_chrom(chrom: str) -> str:
    """Chromosome name without a `chr` prefix, with 23 written as X."""
    bare = chrom.removeprefix("chr")
    return "X" if bare == "23" else bare


def bare_chroms(chrom: pl.Expr) -> pl.Expr:
    """`bare_chrom` on a column, keeping the column's name."""
    return chrom.cast(pl.String).str.strip_prefix("chr").replace("23", "X")


def chromosome_numbers(chrom: pl.Expr) -> pl.Expr:
    """r997's chromosome number (1-23, or `OTHER`) for annotation chromosome names.

    Names with no digit are X (23) when they end in X and `OTHER` otherwise; names
    with a digit take the number at their start, as Perl numifies them (so
    `1_random` is 1), and `OTHER` when that is not 1 to 23.
    """
    lead = chrom.str.extract(r"^\s*(\d+)", 1).cast(pl.Int64, strict=False)
    # A null name, or one with no digit, has a null `lead` and so falls to OTHER.
    return (
        pl.when(~chrom.str.contains(r"\d") & chrom.str.ends_with("X"))
        .then(pl.lit(X_CHROMOSOME, pl.Int64))
        .when(lead.is_between(1, X_CHROMOSOME))
        .then(lead)
        .otherwise(pl.lit(OTHER, pl.Int64))
    )


def chromosome_rank(chrom: pl.Expr) -> pl.Expr:
    """Sort key for chromosome names: r997's number, with other chromosomes after X."""
    number = chromosome_numbers(chrom)
    return pl.when(number == OTHER).then(X_CHROMOSOME + 1).otherwise(number)


def included_chromosomes(regions: Collection[str] | None) -> tuple[int, ...]:
    """Chromosomes 1 to 23 that r997 outputs given the `-regions` chromosome names."""
    if not regions:
        return tuple(range(1, X_CHROMOSOME + 1))
    return tuple(
        c
        for c in range(1, X_CHROMOSOME + 1)
        if str(c) in regions or (c == X_CHROMOSOME and "X" in regions)
    )
