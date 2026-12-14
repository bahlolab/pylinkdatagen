"""Option values shared by the command line and the library.

This module imports nothing heavy, so `cli.py` can use it without loading NumPy or
Polars.
"""

from enum import StrEnum

ABSENT_WINDOW = 10_000
"""Default of `--absent-window` and `RunConfig.absent_window`, in bp."""

MAX_REF_MISMATCH = 0.01
"""Default of `--max-ref-mismatch` and `VcfFilters.max_ref_mismatch`, a fraction."""

MIN_SPAN_AF = 0.01
"""Default of `--min-span-af` and `AnnotConfig.min_span_af`."""


class SexCheckPolicy(StrEnum):
    """What to do when an individual fails the sex check."""

    FAIL = "fail"
    WARN = "warn"
    OFF = "off"


class MendelAction(StrEnum):
    """What to do with SNPs that show a Mendelian error (r997 `-MendelErrors`)."""

    KEEP = "keep"
    REMOVE_SNPS = "removeSNPs"
    REMOVE_GPF = "removeGPF"


class PopHetMode(StrEnum):
    """How much `--pop-het-test` reports (r997 `-popHetTest`).

    `summary` writes the genome and autosome chi-square of each individual. The other modes also write
    `popHetTestDetails.txt`: `verbose` adds the observed and expected genotype counts
    of the autosomes and of the genome, `per-chr` the observed counts of each
    chromosome, and `per-chr-verbose` both.
    """

    SUMMARY = "summary"
    VERBOSE = "verbose"
    PER_CHR = "per-chr"
    PER_CHR_VERBOSE = "per-chr-verbose"


class Program(StrEnum):
    """Linkage programs `run` writes inputs for."""

    MERLIN = "merlin"
    PLINK = "plink"


class WfhbsMode(StrEnum):
    """Which within-family homozygous-by-state markers to remove (r997 `-removeWFHBS`).

    `union` removes a marker that is homozygous by state in any family, `intersection`
    only one that is homozygous by state in every family.
    """

    OFF = "off"
    UNION = "union"
    INTERSECTION = "intersection"


RelatednessCheckPolicy = SexCheckPolicy
"""What to do when a pair's relatedness disagrees with the pedigree (same values)."""
