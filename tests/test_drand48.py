# Expected values were printed by Perl 5.36 in the oracle image, for example:
#   perl -e 'srand(12345); printf("%.17g\n", rand()) for 1..3'
import pytest

from pylinkdatagen.legacy.drand48 import PerlRand

PERL_FIRST_THREE = {
    0: (0.17082803610628972, 0.74990198048496381, 0.09637165562356742),
    1: (0.041630344771878214, 0.45449244472862915, 0.8348172181669149),
    7: (0.2664441967654092, 0.68203523019062118, 0.26549059342699977),
    12345: (0.22532851279629895, 0.91918306853355602, 0.20684125324818226),
    2026: (0.4163053925885869, 0.25018253815093772, 0.18708136844555767),
    4294967295: (0.30002572744070122, 0.045311516241298477, 0.35792609308021994),
}
# Perl reduces these to the seed 5: modulo 2**32, absolute value, truncation.
SEEDS_EQUIVALENT_TO_5 = [4294967301, -5, 5.9]
PERL_SEED_5 = (0.52483957943423221, 0.2728543017032905, 0.78859946834030481)


@pytest.mark.parametrize(("seed", "expected"), PERL_FIRST_THREE.items())
def test_stream_matches_perl(seed, expected):
    # Arrange
    rng = PerlRand(seed)

    # Act
    values = tuple(rng.rand() for _ in expected)

    # Assert
    assert values == expected


@pytest.mark.parametrize("seed", SEEDS_EQUIVALENT_TO_5)
def test_seed_is_folded_like_perl(seed):
    # Arrange
    rng = PerlRand(seed)

    # Act
    values = tuple(rng.rand() for _ in PERL_SEED_5)

    # Assert
    assert values == PERL_SEED_5


def test_stream_matches_perl_after_many_draws():
    # Arrange
    rng = PerlRand(12345)

    # Act
    for _ in range(999):
        rng.rand()
    thousandth = rng.rand()

    # Assert
    assert thousandth == 0.45924588284011492


def test_scaled_integer_draws_match_perl():
    # Arrange: perl -e 'srand(12345); print join(",", map { int(rand($_)) } 1..12)'
    rng = PerlRand(12345)

    # Act
    draws = [int(rng.rand(n)) for n in range(1, 13)]

    # Assert
    assert draws == [0, 1, 0, 2, 3, 5, 2, 6, 3, 1, 7, 6]
