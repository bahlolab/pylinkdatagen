"""Perl's `srand`/`rand`, so r997 `-randomSNP` selections can be replayed exactly.

Since Perl 5.20, `rand` uses Perl's own drand48 on every platform: a 48-bit linear
congruential generator. `srand(s)` keeps `int(abs(s))` modulo 2**32 and sets the state
to `(s << 16) + 0x330E`; each `rand(n)` advances the state and returns `n * x / 2**48`.
"""

MULTIPLIER = 0x5DEECE66D
INCREMENT = 0xB
MASK = (1 << 48) - 1
SEED_LOW_BITS = 0x330E


class PerlRand:
    """A Perl random number stream, seeded as `srand(seed)` would seed it."""

    def __init__(self, seed: float) -> None:
        self.state = ((int(abs(seed)) & 0xFFFFFFFF) << 16) + SEED_LOW_BITS

    def rand(self, n: float = 1.0) -> float:
        """The next value of Perl's `rand(n)`, uniform on [0, n)."""
        self.state = (MULTIPLIER * self.state + INCREMENT) & MASK
        return n * (self.state / 2**48)
