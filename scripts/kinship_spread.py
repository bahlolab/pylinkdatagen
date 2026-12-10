#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy>=2", "polars>=1"]
# ///
"""Measure how far realized kinship of true relatives spreads around the pedigree value.

    uv run scripts/kinship_spread.py [--pairs 100000] [--seed 119]

Each relationship is simulated by dropping founder haplotypes down a pedigree with
Haldane meioses (crossovers as a Poisson process, no interference) over the 22
autosomes. The genome is cut into 1 cM bins; between neighbouring bins a gamete
switches parental haplotype with the Haldane recombination fraction, and each
chromosome starts on a random parental haplotype. The realized kinship of a pair is
the share of bins at which a random allele of one is identical by descent to a random
allele of the other (a quarter of the mean number of matching haplotype pairs).

Estimator noise is added as a normal term with SD 0.005, a rough allowance for
the KING-robust estimator on 100,000 markers, so the table is a spread of observed
kinship, not only of the true sharing.

Autosomal genetic lengths, in cM, are the extent of the deCODE sex-averaged map in
the public LINKDATAGEN annotation `annotHapMap2U.txt.gz` (the map the port reads),
rounded to 0.1 cM. They total 3,545 cM; the length only sets the number of
crossovers, so small differences between maps hardly move the result.

The script prints, per relationship, the mean, SD and the 0.05% and 99.95% quantiles
of kinship, then fits SD = a * kinship**b over the non-first-degree relationships.
It then finds the smallest multiplier z such that, with a margin of
max(0.03, z * a * kinship**b), no relationship has more than 0.1% of its true
pairs outside, and prints the per-relationship rates.
"""

import argparse
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
import polars as pl

CHROMOSOME_CM = (
    286.2, 268.8, 223.4, 214.7, 204.1, 191.9, 187.2, 168.0, 166.3, 181.1, 158.2,
    174.7, 125.7, 119.7, 141.9, 134.0, 128.5, 117.7, 107.7, 108.3, 62.8, 74.1,
)  # fmt: skip
"""Autosomal lengths in cM, chromosomes 1 to 22 (see the module docstring)."""
GENOME_CM = sum(CHROMOSOME_CM)
"""Autosomal length the spread was fitted on, in cM."""
MIN_SPAN_CM = 1_750
"""Least coverage at which the relatedness check classifies a pair."""
SUBSET_RELATIONSHIPS = (
    "grandparent-grandchild",
    "half-siblings",
    "first cousins",
    "great-grandparent",
)
BIN_CM = 1.0
NOISE_SD = 0.005
"""SD of the normal estimator noise added to every realized kinship."""
KINSHIP_MARGIN = 0.03
"""The fixed margin of `relatedness.KINSHIP_MARGIN`, kept as a floor."""
TARGET_RATE = 0.001
"""Share of true pairs allowed outside the margin, for the largest-spread relative."""

Haplotypes = tuple[np.ndarray, np.ndarray]
"""Founder labels of an individual's two haplotypes, each of shape (pairs, bins)."""


@dataclass
class Simulator:
    """Draws founders and gametes for a batch of `n` pairs."""

    n: int
    rng: np.random.Generator
    lengths: tuple[float, ...] = CHROMOSOME_CM
    next_label: int = 0

    def __post_init__(self) -> None:
        bins = [round(length / BIN_CM) for length in self.lengths]
        self.bins = bins
        self.recombination = 0.5 * (1 - np.exp(-2 * BIN_CM / 100))

    def founder(self) -> Haplotypes:
        """An unrelated individual: two haplotypes, each with its own label."""
        total = sum(self.bins)
        first = np.full((self.n, total), self.next_label, dtype=np.int32)
        second = np.full((self.n, total), self.next_label + 1, dtype=np.int32)
        self.next_label += 2
        return first, second

    def gamete(self, parent: Haplotypes) -> np.ndarray:
        """One transmitted haplotype with Haldane crossovers."""
        out = np.empty_like(parent[0])
        start = 0
        for size in self.bins:
            switch = self.rng.random((self.n, size)) < self.recombination
            switch[:, 0] = self.rng.random(self.n) < 0.5
            on_second = np.logical_xor.accumulate(switch, axis=1)
            stop = start + size
            out[:, start:stop] = np.where(
                on_second, parent[1][:, start:stop], parent[0][:, start:stop]
            )
            start = stop
        return out

    def child(self, father: Haplotypes, mother: Haplotypes) -> Haplotypes:
        return self.gamete(father), self.gamete(mother)


def kinship(first: Haplotypes, second: Haplotypes) -> np.ndarray:
    """Realized kinship of each pair: a quarter of the mean matching haplotype pairs."""
    matches = sum((a == b).mean(axis=1) for a in first for b in second)
    return matches / 4


def parent_offspring(sim: Simulator) -> tuple[Haplotypes, Haplotypes]:
    father, mother = sim.founder(), sim.founder()
    return father, sim.child(father, mother)


def full_siblings(sim: Simulator) -> tuple[Haplotypes, Haplotypes]:
    father, mother = sim.founder(), sim.founder()
    return sim.child(father, mother), sim.child(father, mother)


def half_siblings(sim: Simulator) -> tuple[Haplotypes, Haplotypes]:
    father = sim.founder()
    return sim.child(father, sim.founder()), sim.child(father, sim.founder())


def grandparent_grandchild(sim: Simulator) -> tuple[Haplotypes, Haplotypes]:
    grandfather, grandmother = sim.founder(), sim.founder()
    parent = sim.child(grandfather, grandmother)
    return grandfather, sim.child(parent, sim.founder())


def avuncular(sim: Simulator) -> tuple[Haplotypes, Haplotypes]:
    grandfather, grandmother = sim.founder(), sim.founder()
    uncle = sim.child(grandfather, grandmother)
    parent = sim.child(grandfather, grandmother)
    return uncle, sim.child(parent, sim.founder())


def great_grandparent(sim: Simulator) -> tuple[Haplotypes, Haplotypes]:
    ancestor = sim.founder()
    person = ancestor
    for _ in range(3):
        person = sim.child(person, sim.founder())
    return ancestor, person


def cousin_line(
    sim: Simulator, top: tuple[Haplotypes, Haplotypes], generations: int
) -> Haplotypes:
    """A descendant `generations` below the couple `top`, with founder spouses."""
    person = sim.child(*top)
    for _ in range(generations - 1):
        person = sim.child(person, sim.founder())
    return person


def first_cousins(sim: Simulator) -> tuple[Haplotypes, Haplotypes]:
    top = (sim.founder(), sim.founder())
    return cousin_line(sim, top, 2), cousin_line(sim, top, 2)


def second_cousins(sim: Simulator) -> tuple[Haplotypes, Haplotypes]:
    top = (sim.founder(), sim.founder())
    return cousin_line(sim, top, 3), cousin_line(sim, top, 3)


def first_cousins_once_removed(sim: Simulator) -> tuple[Haplotypes, Haplotypes]:
    top = (sim.founder(), sim.founder())
    return cousin_line(sim, top, 2), cousin_line(sim, top, 3)


def half_first_cousins(sim: Simulator) -> tuple[Haplotypes, Haplotypes]:
    father = sim.founder()
    first = sim.child(father, sim.founder())
    second = sim.child(father, sim.founder())
    return (
        sim.child(first, sim.founder()),
        sim.child(second, sim.founder()),
    )


RELATIONSHIPS: dict[str, tuple[float, Callable]] = {
    "parent-offspring": (0.25, parent_offspring),
    "full siblings": (0.25, full_siblings),
    "grandparent-grandchild": (0.125, grandparent_grandchild),
    "half-siblings": (0.125, half_siblings),
    "avuncular": (0.125, avuncular),
    "great-grandparent": (0.0625, great_grandparent),
    "first cousins": (0.0625, first_cousins),
    "half first cousins": (0.03125, half_first_cousins),
    "first cousins once removed": (0.03125, first_cousins_once_removed),
    "second cousins": (0.015625, second_cousins),
}
REFERENCE = ("parent-offspring", "full siblings")
"""First-degree relationships, kept for reference and left out of the fit."""
BATCH = 2_500


def simulate(
    name: str,
    pairs: int,
    rng: np.random.Generator,
    lengths: tuple[float, ...] = CHROMOSOME_CM,
) -> np.ndarray:
    """Observed kinship (realized plus noise) of `pairs` pairs of one relationship.

    Only the chromosomes whose lengths are given are simulated.
    """
    build = RELATIONSHIPS[name][1]
    parts = []
    for start in range(0, pairs, BATCH):
        sim = Simulator(min(BATCH, pairs - start), rng, lengths)
        parts.append(kinship(*build(sim)))
    values = np.concatenate(parts)
    return values + rng.normal(0, NOISE_SD, size=values.size)


def fit_power_law(expected: np.ndarray, sd: np.ndarray) -> tuple[float, float]:
    """a and b of SD = a * kinship**b by least squares on the logs."""
    b, log_a = np.polyfit(np.log(expected), np.log(sd), 1)
    return float(np.exp(log_a)), float(b)


def margin_for(
    expected: float, a: float, b: float, z: float, covered_cm: float = GENOME_CM
) -> float:
    """max(0.03, z * a * expected**b * sqrt(GENOME_CM / covered_cm)), factor >= 1."""
    scale = max(1.0, np.sqrt(GENOME_CM / covered_cm))
    return max(KINSHIP_MARGIN, z * a * expected**b * scale)


def outside_rate(
    values: np.ndarray,
    expected: float,
    a: float,
    b: float,
    z: float,
    covered_cm: float = GENOME_CM,
) -> float:
    """Share of `values` further from `expected` than `margin_for`."""
    margin = margin_for(expected, a, b, z, covered_cm)
    return float((np.abs(values - expected) > margin).mean())


def choose_multiplier(draws: dict[str, np.ndarray], a: float, b: float) -> float:
    """Smallest z on a 0.05 grid with every fitted relationship at or below the target."""
    fitted = {k: v for k, v in draws.items() if k not in REFERENCE}
    for z in np.arange(1.0, 10.0, 0.05):
        rates = [
            outside_rate(v, RELATIONSHIPS[k][0], a, b, z) for k, v in fitted.items()
        ]
        if max(rates) <= TARGET_RATE:
            return float(z)
    raise SystemExit("no multiplier below 10 reaches the target rate")


def subset_lengths(target_cm: float) -> tuple[float, ...]:
    """The first chromosomes whose lengths add up to just under `target_cm`.

    The check classifies a pair once its markers cover `MIN_SPAN_CM`, so this is
    the least coverage at which the margin is used.
    """
    chosen: list[float] = []
    for length in CHROMOSOME_CM:
        if sum(chosen) + length > target_cm:
            break
        chosen.append(length)
    return tuple(chosen)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--pairs", type=int, default=100_000)
    parser.add_argument("--seed", type=int, default=119)
    args = parser.parse_args()
    rng = np.random.default_rng(args.seed)

    draws = {name: simulate(name, args.pairs, rng) for name in RELATIONSHIPS}
    rows = [
        {
            "relationship": name,
            "expected": RELATIONSHIPS[name][0],
            "mean": float(v.mean()),
            "sd": float(v.std()),
            "q0.05%": float(np.quantile(v, 0.0005)),
            "q99.95%": float(np.quantile(v, 0.9995)),
        }
        for name, v in draws.items()
    ]
    table = pl.DataFrame(rows)
    fit = table.filter(~pl.col("relationship").is_in(REFERENCE))
    a, b = fit_power_law(fit["expected"].to_numpy(), fit["sd"].to_numpy())
    z = choose_multiplier(draws, a, b)

    pl.Config.set_tbl_rows(50)
    pl.Config.set_tbl_cols(10)
    pl.Config.set_fmt_float("full")
    print(f"pairs per relationship: {args.pairs}, seed {args.seed}")
    print(table.with_columns(pl.col(pl.Float64).round(4)))
    print(f"\nSD = {a:.4f} * kinship**{b:.3f}  (non-first-degree, noise SD {NOISE_SD})")
    print(f"multiplier z = {z:.2f}; margin = max({KINSHIP_MARGIN}, z * SD(kinship))")
    print("\nshare of true pairs outside the margin, whole genome")
    print("(first-degree rows use the strict rule and are left out):")
    for name, v in draws.items():
        if name in REFERENCE:
            continue
        k = RELATIONSHIPS[name][0]
        print(
            f"  {name:28s} margin {margin_for(k, a, b, z):.4f}"
            f"  rate {outside_rate(v, k, a, b, z):.5f}"
        )

    subset = subset_lengths(MIN_SPAN_CM)
    covered = sum(subset)
    print(f"\nsubset of the first {len(subset)} chromosomes, {covered:.1f} cM covered:")
    print("rate outside with and without the sqrt(GENOME_CM / covered) scaling")
    for name in SUBSET_RELATIONSHIPS:
        k = RELATIONSHIPS[name][0]
        v = simulate(name, args.pairs, rng, subset)
        print(
            f"  {name:28s} unscaled margin {margin_for(k, a, b, z):.4f}"
            f" rate {outside_rate(v, k, a, b, z):.5f};"
            f" scaled margin {margin_for(k, a, b, z, covered):.4f}"
            f" rate {outside_rate(v, k, a, b, z, covered):.5f}"
        )


if __name__ == "__main__":
    main()
