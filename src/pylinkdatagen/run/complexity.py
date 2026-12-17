"""MERLIN's bit complexity for the pedigree a run writes.

Work grows as 2^(2n - f): n non-founders, f founders with children in the family.
2n - f is an upper bound, because MERLIN 1.1.2 counts one bit less per founder couple
in families of over two generations. This is the autosomal count (MINX counts fewer).
"""

from collections import Counter

import polars as pl

# The largest bit count MERLIN analyses without `--bits:<n>`.
MERLIN_MAX_BITS = 24

NO_PARENT = "0"


def family_bits(pedigree: pl.DataFrame) -> dict[str, int]:
    """2n - f of each family, in file order. Childless founders are not subtracted."""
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
