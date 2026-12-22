"""Option values shared by the command line and the library.

Imports nothing heavy, so `cli.py` can use it without loading NumPy or Polars.
"""

from enum import StrEnum

ABSENT_WINDOW = 10_000  # bp
MAX_REF_MISMATCH = 0.01  # a fraction
MIN_SPAN_AF = 0.01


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

    Every detail mode (all but `summary`) writes the autosome and genome rows. The
    `per-chr` modes add a row for each chromosome and the `verbose` modes add the
    observed counts.
    """

    SUMMARY = "summary"
    VERBOSE = "verbose"
    PER_CHR = "per-chr"
    PER_CHR_VERBOSE = "per-chr-verbose"


class Program(StrEnum):
    """Linkage programs `run` writes inputs for."""

    MERLIN = "merlin"
    PLINK = "plink"
    MORGAN = "morgan"


class WfhbsMode(StrEnum):
    """Which within-family homozygous-by-state markers to remove (r997 `-removeWFHBS`)."""

    OFF = "off"
    UNION = "union"
    INTERSECTION = "intersection"


RelatednessCheckPolicy = SexCheckPolicy
