"""MERLIN's bit complexity for the pedigree a run writes.

MERLIN works over every pattern of gene flow in a family, and the work grows as 2 to
the power 2n - f, where n is the number of non-founders and f the number of founders.
By default it skips a family above `MERLIN_MAX_BITS` bits. MERLIN 1.1.2 prints a count
that is one bit lower for a founder couple in a family with more than one generation,
so 2n - f is an upper bound on what MERLIN uses. MINX counts fewer bits again on X;
this module gives the autosomal count.
"""

from collections import Counter

import polars as pl

MERLIN_MAX_BITS = 24
"""The largest bit count MERLIN analyses without `--bits:<n>`."""

NO_PARENT = "0"


def family_bits(pedigree: pl.DataFrame) -> dict[str, int]:
    """2n - f of each family in the pedigree, in file order.

    A founder is a row with both parents `0`; every other row is a non-founder.
    """
    founders: Counter[str] = Counter()
    non_founders: Counter[str] = Counter()
    for fid, _, pid, mid, _, _ in pedigree.iter_rows():
        founders[fid] += 0
        non_founders[fid] += 0
        if pid == NO_PARENT and mid == NO_PARENT:
            founders[fid] += 1
        else:
            non_founders[fid] += 1
    return {fid: 2 * non_founders[fid] - founders[fid] for fid in founders}


def bit_warnings(bits: dict[str, int]) -> list[str]:
    """One warning for each family above MERLIN's default limit."""
    return [
        f"family {fid} needs up to {count} bits (2n - f), and MERLIN skips a family "
        f"above {MERLIN_MAX_BITS} bits by default; MERLIN's own count can be a bit "
        "lower. Raise the limit with MERLIN's --bits:<n> option or make the family "
        'smaller, see "MERLIN runs out of memory or is too slow on a large '
        'pedigree" in the troubleshooting guide'
        for fid, count in bits.items()
        if count > MERLIN_MAX_BITS
    ]
