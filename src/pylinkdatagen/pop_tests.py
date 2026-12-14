"""Goodness-of-fit of the genotypes to a population's allele frequencies.

This is r997's `-popHetTest` and `-bestPopTest`. For each individual the test compares
the observed counts of AA, AB and BB genotypes with the counts expected from the
population's frequencies under Hardy-Weinberg proportions, at the markers whose
frequency of allele A is from 0.4 to 0.6, and sums the chi-square terms. A better
fitting population gives a smaller value. The test runs on the genotypes as called,
after the sex check and before the X masking, the Mendel action and marker selection
change anything, so it sees every marker in the window (divergences 2 and 14). It never changes the data a
run goes on to use.

The expected counts of a male on the X chromosome follow r997: his hemizygous calls
are expected as AA with probability p and BB with probability 1 - p, and a
heterozygous male X call is an error, which counts as missing.

`population_fit` is a different test. It scores every population's frequencies by
likelihood over the founders at all autosomal markers, and warns when the chosen
population fits clearly worse than another.
"""

from dataclasses import dataclass

import numpy as np
import polars as pl

from pylinkdatagen.chromosomes import X_CHROMOSOME
from pylinkdatagen.model import MISSING, Genotypes, Markers

WINDOW = (0.4, 0.6)
"""Frequencies of allele A inside this closed interval are tested."""

AUTOSOME = "autosome"
GENOME = "genome"
X_CODE = X_CHROMOSOME
"""The chromosome number r997 gives X."""

NO_CHI_SQUARE = -9.0
"""The value of a chromosome's chi-square that cannot be computed, as in r997."""

SEXES = {"1": "Male", "2": "Female"}
UNKNOWN_SEX = "Unknown"


@dataclass(frozen=True)
class Individual:
    """A genotyped individual, as the tables name them."""

    fid: str
    iid: str
    sex: str
    """`Male`, `Female` or `Unknown`."""
    column: int
    """The individual's column in the genotype matrix."""

    @property
    def male(self) -> bool:
        """Whether the pedigree records the individual as male."""
        return self.sex == SEXES["1"]


def individual(fid: str, iid: str, sex_code: str, column: int) -> Individual:
    """An `Individual` from the pedigree's sex code (1, 2 or 0)."""
    return Individual(fid, iid, SEXES.get(sex_code, UNKNOWN_SEX), column)


@dataclass(frozen=True)
class Tally:
    """One individual's observed and expected genotype counts over a set of markers."""

    geno: int
    """Markers with a call."""
    miss: int
    hom_aa: int
    het: int
    hom_bb: int
    exp_aa: float
    exp_het: float
    exp_bb: float
    chi2: float | None
    """None when an expected count is 0."""
    hemizygous: bool = False
    """Whether this is a male's X chromosome, which has no heterozygous genotype."""


@dataclass(frozen=True)
class Block:
    """The markers of one chromosome, of all autosomes, or of the genome."""

    label: str
    """A chromosome (`1` to `22`, `X`), `autosome` or `genome`."""
    snps: int
    mean_het: float
    """Mean expected heterozygosity, or -9 for a chromosome with no markers."""
    exp_aa: float
    exp_het: float
    exp_bb: float
    tallies: tuple[Tally, ...]
    """One for each individual, in the order of `PopHetTest.individuals`."""


@dataclass(frozen=True)
class PopHetTest:
    """One population's test of every genotyped individual."""

    population: str
    individuals: tuple[Individual, ...]
    chromosomes: tuple[Block, ...]
    """Chromosomes 1 to 22 and X, each with its markers (maybe none)."""
    autosome: Block | None
    """None when no autosomal marker is in the window."""
    genome: Block

    def autosome_chi2(self) -> tuple[float | None, ...]:
        """Each individual's autosomal chi-square, `None` if there is none."""
        if self.autosome is None:
            return (None,) * len(self.individuals)
        return tuple(t.chi2 for t in self.autosome.tallies)


@dataclass(frozen=True)
class BestPopTest:
    """Every population's test, in the annotation's population order."""

    populations: tuple[str, ...]
    individuals: tuple[Individual, ...]
    tests: tuple[PopHetTest | None, ...]
    """None for a population with no marker in the window."""

    def best(self, row: int) -> str:
        """The population with the smallest autosomal chi-square for individual `row`.

        The first population wins a tie. Populations with no value are skipped, so
        `N/A` is returned when none has one. r997 names the first population whenever
        the first has no value (divergence 54).
        """
        best: int | None = None
        best_value: float | None = None
        for index, test in enumerate(self.tests):
            value = None if test is None else test.autosome_chi2()[row]
            if value is not None and (best_value is None or value < best_value):
                best, best_value = index, value
        return "N/A" if best is None else self.populations[best]


def window_rows(markers: Markers, population: str) -> np.ndarray:
    """Which markers have a frequency of `population` inside `WINDOW`."""
    low, high = WINDOW
    inside = markers.frame[population].is_between(low, high).fill_null(False)
    return inside.to_numpy()


def allele_a_frequency(markers: Markers, population: str) -> np.ndarray:
    """The frequency of allele A, whose homozygotes are coded 0, at every marker."""
    frequency = markers.frame[population].cast(pl.Float64).to_numpy()
    return frequency if markers.freq_allele == "A" else 1 - frequency


def chromosome_codes(markers: Markers) -> np.ndarray:
    """The chromosome number of each marker, with X as 23."""
    codes = markers.frame.select(
        pl.when(pl.col("chrom") == "X")
        .then(pl.lit(X_CODE))
        .otherwise(pl.col("chrom").cast(pl.Int64))
    )
    return codes.to_series().to_numpy()


@dataclass(frozen=True)
class Counts:
    """Observed and expected genotype counts for each individual over some markers.

    Every array has one entry for each individual.
    """

    geno: np.ndarray
    miss: np.ndarray
    hom_aa: np.ndarray
    het: np.ndarray
    hom_bb: np.ndarray
    exp_aa: np.ndarray
    exp_het: np.ndarray
    exp_bb: np.ndarray

    def __add__(self, other: "Counts") -> "Counts":
        return Counts(*(a + b for a, b in zip(self.arrays, other.arrays, strict=True)))

    def __sub__(self, other: "Counts") -> "Counts":
        return Counts(*(a - b for a, b in zip(self.arrays, other.arrays, strict=True)))

    @property
    def arrays(self) -> tuple[np.ndarray, ...]:
        """The eight arrays, in field order."""
        return (
            self.geno,
            self.miss,
            self.hom_aa,
            self.het,
            self.hom_bb,
            self.exp_aa,
            self.exp_het,
            self.exp_bb,
        )


@dataclass(frozen=True)
class Frequencies:
    """What the population expects at a set of markers, summed."""

    snps: int
    hom_aa: float
    het: float
    hom_bb: float

    def __add__(self, other: "Frequencies") -> "Frequencies":
        return Frequencies(
            self.snps + other.snps,
            self.hom_aa + other.hom_aa,
            self.het + other.het,
            self.hom_bb + other.hom_bb,
        )

    def __sub__(self, other: "Frequencies") -> "Frequencies":
        return Frequencies(
            self.snps - other.snps,
            self.hom_aa - other.hom_aa,
            self.het - other.het,
            self.hom_bb - other.hom_bb,
        )


def expected_frequencies(p: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Hardy-Weinberg AA, AB and BB probabilities at each frequency `p` of A."""
    hom_aa, hom_bb = p**2, (1 - p) ** 2
    return hom_aa, 1 - (hom_aa + hom_bb), hom_bb


def chromosome_counts(
    calls: np.ndarray, p: np.ndarray, males: np.ndarray, on_x: bool
) -> Counts:
    """Each individual's counts at the markers of one chromosome.

    `calls` has a row for each marker and a column for each individual, `p` is the
    frequency of allele A at each marker and `males` flags the male individuals. A
    male on X is expected AA with probability p and BB with 1 - p, and his
    heterozygous calls count as missing.
    """
    hom_aa, het, hom_bb = expected_frequencies(p)
    hemizygous = males if on_x else np.zeros_like(males)
    called = (calls != MISSING) & ~(hemizygous[None, :] & (calls == 1))
    weight = called.astype(np.float64)
    geno = called.sum(axis=0)
    zero = np.zeros(calls.shape[1])
    return Counts(
        geno=geno,
        miss=p.size - geno,
        hom_aa=(calls == 0).sum(axis=0),
        het=(called & (calls == 1)).sum(axis=0),
        hom_bb=(calls == 2).sum(axis=0),
        exp_aa=np.where(hemizygous, weight.T @ p, weight.T @ hom_aa),
        exp_het=np.where(hemizygous, zero, weight.T @ het),
        exp_bb=np.where(hemizygous, weight.T @ (1 - p), weight.T @ hom_bb),
    )


def tallies(
    counts: Counts, males: np.ndarray, *, per_chromosome: bool, hemizygous: bool = False
) -> tuple[Tally, ...]:
    """Each individual's `Tally`, with its chi-square.

    A chromosome's chi-square that cannot be computed is -9, as in r997; a male's on
    X uses the AA and BB counts alone. The autosomes' and the genome's is `None`.
    """
    result = []
    for k in range(counts.geno.size):
        observed = (int(counts.hom_aa[k]), int(counts.het[k]), int(counts.hom_bb[k]))
        expected = (
            float(counts.exp_aa[k]),
            float(counts.exp_het[k]),
            float(counts.exp_bb[k]),
        )
        if hemizygous and males[k]:
            chi = chi_square(observed[::2], expected[::2])
        else:
            chi = chi_square(observed, expected)
        if chi is None and per_chromosome:
            chi = NO_CHI_SQUARE
        result.append(
            Tally(
                int(counts.geno[k]),
                int(counts.miss[k]),
                *observed,
                *expected,
                chi,
                bool(hemizygous and males[k]),
            )
        )
    return tuple(result)


def chi_square(observed: tuple[int, ...], expected: tuple[float, ...]) -> float | None:
    """The chi-square of observed against expected counts; None if one is 0."""
    if not all(e > 0 for e in expected):
        return None
    return sum((o - e) ** 2 / e for o, e in zip(observed, expected, strict=True))


def block(
    label: str,
    counts: Counts,
    expected: Frequencies,
    males: np.ndarray,
    *,
    per_chromosome: bool,
    hemizygous: bool = False,
) -> Block:
    """A `Block` from its counts and the population's expectation."""
    mean = expected.het / expected.snps if expected.snps else NO_CHI_SQUARE
    return Block(
        label,
        expected.snps,
        mean,
        expected.hom_aa,
        expected.het,
        expected.hom_bb,
        tallies(counts, males, per_chromosome=per_chromosome, hemizygous=hemizygous),
    )


def pop_het_test(
    markers: Markers,
    genotypes: Genotypes,
    individuals: tuple[Individual, ...],
    population: str,
    codes: np.ndarray | None = None,
) -> PopHetTest | None:
    """Test every individual's genotypes against `population`'s frequencies.

    `markers` and `genotypes` are row-aligned. Only markers with a frequency of A
    inside `WINDOW` count. Returns None when there are none. `codes` is
    `chromosome_codes(markers)`, which a caller testing several populations can
    compute once.
    """
    inside = window_rows(markers, population)
    if not inside.any():
        return None
    p = allele_a_frequency(markers, population)[inside]
    if codes is None:
        codes = chromosome_codes(markers)
    codes = codes[inside]
    calls = genotypes.calls[inside][:, [i.column for i in individuals]]
    males = np.array([i.male for i in individuals], dtype=bool)
    counts: dict[int, Counts] = {}
    expected: dict[int, Frequencies] = {}
    for chromosome in range(1, X_CODE + 1):
        rows = codes == chromosome
        counts[chromosome] = chromosome_counts(
            calls[rows], p[rows], males, chromosome == X_CODE
        )
        aa, het, bb = (float(v.sum()) for v in expected_frequencies(p[rows]))
        expected[chromosome] = Frequencies(int(rows.sum()), aa, het, bb)
    chromosomes = tuple(
        block(
            "X" if c == X_CODE else str(c),
            counts[c],
            expected[c],
            males,
            per_chromosome=True,
            hemizygous=c == X_CODE,
        )
        for c in counts
    )
    genome_counts = sum(counts.values(), start=counts[1] - counts[1])
    genome_expected = sum(expected.values(), start=Frequencies(0, 0.0, 0.0, 0.0))
    autosome_expected = genome_expected - expected[X_CODE]
    autosome = None
    if autosome_expected.snps:
        autosome = block(
            AUTOSOME,
            genome_counts - counts[X_CODE],
            autosome_expected,
            males,
            per_chromosome=False,
        )
    return PopHetTest(
        population,
        individuals,
        chromosomes,
        autosome,
        block(GENOME, genome_counts, genome_expected, males, per_chromosome=False),
    )


def best_pop_test(
    markers: Markers,
    genotypes: Genotypes,
    individuals: tuple[Individual, ...],
    populations: tuple[str, ...],
    done: dict[str, PopHetTest | None] | None = None,
) -> BestPopTest:
    """Test every individual against each of `populations`.

    `done` holds tests that are already made, by population, and are reused.
    """
    done = done or {}
    codes = chromosome_codes(markers)
    tests = tuple(
        done[population]
        if population in done
        else pop_het_test(markers, genotypes, individuals, population, codes)
        for population in populations
    )
    return BestPopTest(populations, individuals, tests)
