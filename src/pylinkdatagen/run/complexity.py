"""MERLIN's bit complexity for the pedigree a run writes.

MERLIN works over every pattern of gene flow in a family, and the work grows as 2 to
the power 2n - f, where n is the number of non-founders and f the number of founders.
By default it skips a family above `MERLIN_MAX_BITS` bits. In a family with more than
two generations, MERLIN 1.1.2 prints a count one bit lower for each founder couple, so
2n - f is an upper bound on what MERLIN uses. MERLIN does not subtract a bit for a
founder with no children in the family, so such a founder is left out of f. MINX
counts fewer bits again on X; this module gives the autosomal count.
"""

from collections import Counter

import polars as pl

MERLIN_MAX_BITS = 24
"""The largest bit count MERLIN analyses without `--bits:<n>`."""

NO_PARENT = "0"


def family_bits(pedigree: pl.DataFrame) -> dict[str, int]:
    """2n - f of each family in the pedigree, in file order.

    A founder is a row with both parents `0`; every other row is a non-founder. Only a
    founder who is a parent of someone in the family is subtracted, as MERLIN does not
    subtract a childless one. Each non-founder has at most two parents, so the count
    is never below 0.
    """
    founder_ids: dict[str, set[str]] = {}
    parent_ids: dict[str, set[str]] = {}
    non_founders: Counter[str] = Counter()
    for fid, iid, pid, mid, _, _ in pedigree.iter_rows():
        founder_ids.setdefault(fid, set())
        parent_ids.setdefault(fid, set())
        if pid == NO_PARENT and mid == NO_PARENT:
            founder_ids[fid].add(iid)
        else:
            non_founders[fid] += 1
            parent_ids[fid].update(p for p in (pid, mid) if p != NO_PARENT)
    return {
        fid: 2 * non_founders[fid] - len(founder_ids[fid] & parent_ids[fid])
        for fid in founder_ids
    }


def bit_warnings(bits: dict[str, int]) -> list[str]:
    """One warning for each family above MERLIN's default limit."""
    return [
        f"family {fid} needs up to {count} bits (2n - f), and MERLIN skips a family "
        f"above {MERLIN_MAX_BITS} bits by default; MERLIN's own count is lower by one "
        "bit for each founder couple in a family of more than two generations. Raise the limit with MERLIN's --bits:<n> option or make the family "
        'smaller, see "MERLIN runs out of memory or is too slow on a large '
        'pedigree" in the troubleshooting guide'
        for fid, count in bits.items()
        if count > MERLIN_MAX_BITS
    ]
