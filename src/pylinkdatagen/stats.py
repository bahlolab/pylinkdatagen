"""The few statistics r997 computes, in its order of floating-point operations."""

import itertools
import operator

import numpy as np
import polars as pl


def heterozygosity(p: pl.Expr) -> pl.Expr:
    """Expected heterozygosity of a biallelic marker, 2p(1 - p)."""
    return 2 * p * (1 - p)


def sequential_mean(values: np.ndarray) -> float:
    """Mean summed left to right, as r997 accumulates it."""
    total = list(itertools.accumulate(values.tolist(), operator.add, initial=0.0))[-1]
    return total / len(values)
