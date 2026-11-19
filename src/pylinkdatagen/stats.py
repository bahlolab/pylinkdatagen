"""The few statistics r997 computes, in its order of floating-point operations."""

import numpy as np
import polars as pl


def heterozygosity(p: pl.Expr) -> pl.Expr:
    """Expected heterozygosity of a biallelic marker, 2p(1 - p)."""
    return 2 * p * (1 - p)


def sequential_mean(values: np.ndarray) -> float:
    """Mean summed left to right, as r997 accumulates it.

    Not `np.sum` or `math.fsum`: both round differently from a running sum.
    """
    total = 0.0
    for value in values.tolist():
        total += value
    return total / len(values)
