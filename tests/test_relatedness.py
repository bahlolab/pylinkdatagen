"""Relatedness check on small simulated families.

Founders are drawn from known allele frequencies and children by Mendelian
transmission at unlinked markers, with a fixed seed. Each test simulates the true
relationships, then records a pedigree that may disagree with them.
"""

import importlib.util
import json
import warnings
from collections.abc import Sequence
from dataclasses import asdict
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from builders import markers_from

from pylinkdatagen.errors import InputError
from pylinkdatagen.io.pedigree import build_pedigree
from pylinkdatagen.model import MISSING, Genotypes, Markers, Pedigree, SampleMap
from pylinkdatagen.options import RelatednessCheckPolicy
from pylinkdatagen.relatedness import (
    GENOME_CM,
    KINSHIP_MARGIN,
    MIN_SPAN_CM,
    Recorded,
    RelatednessCheck,
    RelatednessWarning,
    covered_cm,
    enforce_relatedness_check,
    is_flagged,
    king_expectation,
    kinship_matrix,
    observed_label,
    pair_message,
    relatedness_check,
    span_bins,
    spread_margin,
    summarise_relatedness,
    write_relatedness,
)

N_MARKERS = 20_000
POP = "ALL"
SPAN_CM = 2_000.0
"""Genetic length the unlinked simulated markers are spread over."""

# A three-generation family: grandparents, their two children with spouses, two
# grandchildren through A (S1 affected) and one through B (K1, cousin of S1).
FAMILY = [
    ("F", "GF", "0", "0", "1", "1"),
    ("F", "GM", "0", "0", "2", "1"),
    ("F", "A", "GF", "GM", "1", "1"),
    ("F", "SA", "0", "0", "2", "1"),
    ("F", "B", "GF", "GM", "2", "1"),
    ("F", "SB", "0", "0", "1", "1"),
    ("F", "S1", "A", "SA", "1", "2"),
    ("F", "S2", "A", "SA", "2", "1"),
    ("F", "K1", "SB", "B", "1", "1"),
]


class Simulation:
    """Genotypes of simulated individuals at unlinked markers."""

    def __init__(self, seed: int = 68, n: int = N_MARKERS) -> None:
        self.rng = np.random.default_rng(seed)
        self.freq = self.rng.uniform(0.2, 0.8, n)
        self.haplotypes: dict[str, np.ndarray] = {}
        self.span_cm = SPAN_CM

    def founder(self, name: str) -> None:
        """Two haplotypes drawn from the allele frequencies."""
        draws = self.rng.random((2, self.freq.size)) < self.freq
        self.haplotypes[name] = draws.astype(np.int8)

    def child(self, name: str, father: str, mother: str) -> None:
        """One haplotype from each parent, picked at random at each marker."""
        self.haplotypes[name] = np.stack([self.transmit(father), self.transmit(mother)])

    def transmit(self, parent: str) -> np.ndarray:
        """One of the parent's two alleles at each marker."""
        pick = self.rng.integers(0, 2, self.freq.size)
        return self.haplotypes[parent][pick, np.arange(self.freq.size)]

    def calls(self, name: str) -> np.ndarray:
        """Copies of allele B."""
        return self.haplotypes[name].sum(axis=0).astype(np.int8)

    def markers(self) -> Markers:
        """The markers, evenly spread over `span_cm`."""
        n = self.freq.size
        return markers_from({"id": [f"snp{i}" for i in range(n)],
                             "chrom": ["1"] * n,
                             "cm": np.linspace(0.0, self.span_cm, n).tolist(),
                             "ALL": self.freq.tolist()})  # fmt: skip


def simulate(
    rows: Sequence[tuple[str, ...]], seed: int = 68, n: int = N_MARKERS
) -> Simulation:
    """Founders and children of `rows`, in order (parents come first)."""
    sim = Simulation(seed, n)
    for _, iid, father, mother, *_ in rows:
        if father == "0":
            sim.founder(iid)
        else:
            sim.child(iid, father, mother)
    return sim


def make_pedigree(rows: Sequence[tuple[str, ...]]) -> Pedigree:
    frame = pl.DataFrame(
        rows, schema=["fid", "iid", "pid", "mid", "sex", "affection"], orient="row"
    )
    return build_pedigree(frame)


def check(
    rows: Sequence[tuple[str, ...]],
    sim: Simulation,
    sources: dict[str, str] | None = None,
    genotyped: Sequence[str] | None = None,
    called: dict[str, int] | None = None,
    homozygous: Sequence[str] = (),
) -> RelatednessCheck:
    """The check of pedigree `rows`.

    Each genotyped individual holds the calls of the simulated individual `sources`
    names (itself by default); `called` keeps only an individual's first calls,
    and individuals in `homozygous` have their heterozygous calls made homozygous.
    """
    sources, called = sources or {}, called or {}
    genotyped = genotyped if genotyped is not None else [row[1] for row in rows]
    pedigree = make_pedigree(rows)
    columns, sample_ids, calls = [], [], []
    for fid, iid, *_ in rows:
        if iid not in genotyped:
            columns.append(0)
            continue
        own = sim.calls(sources.get(iid, iid))
        own[called.get(iid, own.size) :] = MISSING
        if iid in homozygous:
            own[own == 1] = 0
        calls.append(own)
        sample_ids.append((fid, iid))
        columns.append(len(sample_ids))
    markers = sim.markers()
    genotypes = Genotypes(
        marker_ids=markers.frame["id"],
        sample_ids=tuple(sample_ids),
        calls=np.stack(calls, axis=1),
    )
    return relatedness_check(
        markers, genotypes, pedigree, SampleMap(columns=tuple(columns)), POP
    )


def flagged_pairs(result: RelatednessCheck) -> set[frozenset[str]]:
    return {
        frozenset((row["iid1"], row["iid2"]))
        for row in result.flagged.iter_rows(named=True)
    }


def pair(result: RelatednessCheck, a: str, b: str) -> dict:
    rows = result.pairs.filter(
        ((pl.col("iid1") == a) & (pl.col("iid2") == b))
        | ((pl.col("iid1") == b) & (pl.col("iid2") == a))
    )
    return rows.row(0, named=True)


def test_kinship_matrix_follows_the_pedigree() -> None:
    # Arrange
    pedigree = make_pedigree(FAMILY)
    index = {row[1]: i for i, row in enumerate(FAMILY)}

    # Act
    phi = kinship_matrix(pedigree.father_idx, pedigree.mother_idx)

    # Assert
    def kin(a: str, b: str) -> float:
        return phi[index[a], index[b]]

    assert kin("GF", "GF") == 0.5
    assert kin("GF", "GM") == 0.0
    assert kin("GF", "A") == 0.25
    assert kin("A", "B") == 0.25
    assert kin("S1", "S2") == 0.25
    assert kin("GF", "S1") == 0.125
    assert kin("B", "S1") == 0.125
    assert kin("S1", "K1") == 0.0625
    assert kin("SA", "SB") == 0.0


def test_kinship_matrix_handles_a_first_cousin_marriage() -> None:
    # Arrange
    rows = [*FAMILY, ("F", "C1", "K1", "S2", "1", "2"), ("F", "C2", "K1", "S2", "2", "1")]  # fmt: skip
    pedigree = make_pedigree(rows)

    # Act
    phi = kinship_matrix(pedigree.father_idx, pedigree.mother_idx)

    # Assert
    c1, c2 = len(rows) - 2, len(rows) - 1
    assert phi[c1, c1] == pytest.approx(0.5 * (1 + 1 / 16))
    assert phi[c1, c2] == pytest.approx(0.25 + 1 / 32)


def test_king_expectation_matches_kinship_unless_inbred() -> None:
    # Arrange
    rows = [*FAMILY, ("F", "C1", "K1", "S2", "1", "2")]
    pedigree = make_pedigree(rows)
    phi = kinship_matrix(pedigree.father_idx, pedigree.mother_idx)
    c1, gf = len(rows) - 1, 0

    # Act
    king = king_expectation(phi)

    # Assert
    outbred = np.arange(len(FAMILY))
    np.testing.assert_allclose(
        king[np.ix_(outbred, outbred)], phi[np.ix_(outbred, outbred)]
    )
    assert king[c1, c1] == pytest.approx(0.5)
    # Great-grandparent through both parents: kinship 1/8, inbreeding 1/16.
    assert king[gf, c1] == pytest.approx(0.5 - (2 + 1 / 16 - 0.5) / (4 * 15 / 16))


def test_correct_pedigree_flags_no_pair() -> None:
    # Arrange
    sim = simulate(FAMILY)

    # Act
    result = check(FAMILY, sim)

    # Assert
    assert result.flagged.is_empty()
    assert result.pairs.height == len(FAMILY) * (len(FAMILY) - 1) // 2
    assert pair(result, "S1", "S2")["observed"] == "full siblings"
    assert pair(result, "A", "S1")["observed"] == "parent-offspring"
    assert pair(result, "S1", "K1")["observed"] == "third degree"
    assert pair(result, "GF", "S1")["observed"] == "second degree"
    assert pair(result, "SA", "SB")["observed"] == "unrelated"


def test_affected_sibling_swapped_with_a_first_cousin_is_flagged() -> None:
    # Arrange
    sim = simulate(FAMILY)

    # Act
    result = check(FAMILY, sim, sources={"S1": "K1", "K1": "S1"})

    # Assert
    flagged = flagged_pairs(result)
    assert frozenset(("S1", "S2")) in flagged
    assert frozenset(("S1", "SA")) in flagged
    assert frozenset(("K1", "SB")) in flagged
    row = pair(result, "S1", "S2")
    assert row["expected"] == "full siblings"
    assert row["observed"] == "third degree"


def test_duplicate_sample_is_flagged_across_families() -> None:
    # Arrange
    rows = [*FAMILY, ("G", "X1", "0", "0", "1", "1"), ("G", "X2", "0", "0", "2", "1")]  # fmt: skip
    sim = simulate(rows)

    # Act
    result = check(rows, sim, sources={"X2": "S2"})

    # Assert
    row = pair(result, "S2", "X2")
    assert row["flagged"]
    assert row["expected"] == "unrelated"
    assert row["observed"] == "duplicate"


def test_non_paternity_is_flagged() -> None:
    # Arrange
    truth = [*FAMILY[:7], ("F", "NP", "0", "0", "1", "1"), ("F", "S2", "NP", "SA", "2", "1"), FAMILY[8]]  # fmt: skip
    sim = simulate(truth)

    # Act
    result = check(FAMILY, sim)

    # Assert
    flagged = flagged_pairs(result)
    assert frozenset(("A", "S2")) in flagged
    assert frozenset(("S1", "S2")) in flagged
    assert pair(result, "A", "S2")["observed"] == "unrelated"
    assert pair(result, "S1", "S2")["observed"] == "second degree"
    assert frozenset(("SA", "S2")) not in flagged


def test_half_sibling_entered_as_full_sibling_is_flagged() -> None:
    # Arrange
    truth = [*FAMILY[:7], ("F", "M2", "0", "0", "2", "1"), ("F", "S2", "A", "M2", "2", "1"), FAMILY[8]]  # fmt: skip
    sim = simulate(truth)

    # Act
    result = check(FAMILY, sim, genotyped=["S1", "S2", "K1"])

    # Assert
    assert flagged_pairs(result) == {frozenset(("S1", "S2"))}
    row = pair(result, "S1", "S2")
    assert row["expected"] == "full siblings"
    assert row["observed"] == "second degree"


def test_full_siblings_entered_as_parent_and_child_are_flagged_by_ibs0() -> None:
    # Arrange
    rows = [("F", "P", "0", "0", "1", "1"), ("F", "Q", "0", "0", "2", "1"),
            ("F", "C", "P", "Q", "1", "2")]  # fmt: skip
    truth = [*rows, ("F", "D", "P", "Q", "1", "1")]
    sim = simulate(truth)

    # Act
    result = check(rows, sim, sources={"P": "D"}, genotyped=["P", "C"])

    # Assert
    row = pair(result, "P", "C")
    assert row["flagged"]
    assert row["expected"] == "parent-offspring"
    assert row["observed"] == "full siblings"
    assert row["ibs0"] > 0.01


def test_first_cousin_marriage_is_reported_and_not_flagged() -> None:
    # Arrange
    rows = [*FAMILY, ("F", "C1", "K1", "S2", "1", "2"), ("F", "C2", "K1", "S2", "2", "1")]  # fmt: skip
    sim = simulate(rows)

    # Act
    result = check(rows, sim)

    # Assert
    assert result.flagged.is_empty()
    spouses = pair(result, "S2", "K1")
    assert spouses["expected_kinship"] == pytest.approx(1 / 16)
    siblings = pair(result, "C1", "C2")
    assert siblings["expected_kinship"] == pytest.approx(0.28125)
    assert siblings["expected_king"] < siblings["expected_kinship"]
    gap = (pl.col("observed_kinship") - pl.col("expected_king")).abs().max()
    assert result.pairs.select(gap).item() < 0.03


def test_pairs_with_few_shared_calls_are_not_classified() -> None:
    # Arrange
    sim = simulate(FAMILY)

    # Act
    result = check(FAMILY, sim, sources={"S2": "SB"}, called={"S2": 50})

    # Assert
    row = pair(result, "S1", "S2")
    assert row["observed"] == "NA"
    assert not row["flagged"]


def flagged_check() -> RelatednessCheck:
    return check(FAMILY, simulate(FAMILY), sources={"S1": "K1", "K1": "S1"})


def test_fail_policy_stops_naming_the_pair() -> None:
    # Arrange
    result = flagged_check()

    # Act, Assert
    with pytest.raises(
        InputError, match=r"F S1 and F S2 .*full siblings.*third degree"
    ):
        enforce_relatedness_check(result, RelatednessCheckPolicy.FAIL)


def test_warn_policy_warns_once_per_flagged_pair() -> None:
    # Arrange
    result = flagged_check()

    # Act
    with pytest.warns(RelatednessWarning) as record:
        enforce_relatedness_check(result, RelatednessCheckPolicy.WARN)

    # Assert
    assert len(record) == result.flagged.height
    assert any("F S1 and F S2" in str(w.message) for w in record)


def test_off_policy_is_silent() -> None:
    # Arrange
    result = flagged_check()

    # Act, Assert
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        enforce_relatedness_check(result, RelatednessCheckPolicy.OFF)


def test_relatedness_table_has_a_header_and_every_pair(tmp_path: Path) -> None:
    # Arrange
    result = flagged_check()
    path = tmp_path / "relatedness.txt"

    # Act
    write_relatedness(path, result)

    # Assert
    lines = path.read_text().splitlines()
    assert lines[0].split("\t") == [
        "FID1", "IID1", "FID2", "IID2", "ExpectedKinship", "ExpectedKING", "Expected",
        "ObservedKinship", "IBS0", "Markers", "SpanCM", "Observed", "Flagged",
    ]  # fmt: skip
    assert len(lines) == 1 + result.pairs.height


def test_sample_without_heterozygous_calls_is_reported_not_estimated(
    tmp_path: Path,
) -> None:
    # Arrange
    sim = simulate(FAMILY)
    path = tmp_path / "relatedness.txt"

    # Act
    result = check(FAMILY, sim, homozygous=["S2"])
    write_relatedness(path, result)
    summary = summarise_relatedness(result, RelatednessCheckPolicy.WARN)

    # Assert
    assert result.no_heterozygous == (("F", "S2"),)
    row = pair(result, "S1", "S2")
    assert np.isnan(row["observed_kinship"])
    assert row["observed"] == "NA"
    assert not row["flagged"]
    assert "inf" not in path.read_text()
    json.dumps(asdict(summary), allow_nan=False)
    assert summary.no_heterozygous == ["F S2"]
    with pytest.raises(InputError, match="F S2 has no heterozygous calls"):
        enforce_relatedness_check(result, RelatednessCheckPolicy.FAIL)


def test_parent_in_a_sibling_tube_is_flagged_without_typed_parents() -> None:
    # Arrange
    rows = [("F", "P", "0", "0", "1", "1"), ("F", "Q", "0", "0", "2", "1"),
            ("F", "C1", "P", "Q", "1", "2"), ("F", "C2", "P", "Q", "2", "1")]  # fmt: skip
    sim = simulate(rows)

    # Act
    result = check(rows, sim, sources={"C2": "P"}, genotyped=["C1", "C2"])

    # Assert
    row = pair(result, "C1", "C2")
    assert row["expected"] == "full siblings"
    assert row["observed"] == "parent-offspring"
    assert row["flagged"]


def test_expected_label_and_message_use_the_pedigree_kinship() -> None:
    # Arrange
    rows = [*FAMILY, ("F", "C1", "K1", "S2", "1", "2")]
    result = check(rows, simulate(rows))
    row = pair(result, "GF", "C1")

    # Act
    message = pair_message(row)

    # Assert
    assert row["expected"] == "second degree"
    assert "pedigree kinship 0.125" in message
    assert "expected KING-robust 0.083" in message


def test_relatives_across_families_are_reported_but_only_duplicates_flagged() -> None:
    # Arrange
    truth = [*FAMILY, ("F", "S3", "A", "SA", "1", "1")]
    rows = [*FAMILY, ("G", "S3", "0", "0", "1", "1"), ("H", "X1", "0", "0", "2", "1")]  # fmt: skip
    sim = simulate(truth)
    sim.founder("X1")

    # Act
    related = check(rows, sim)
    duplicate = check(rows, sim, sources={"X1": "S2"})

    # Assert
    assert related.flagged.is_empty()
    assert pair(related, "S1", "S3")["observed"] == "full siblings"
    cross = {frozenset((r["iid1"], r["iid2"])) for r in related.cross_family.to_dicts()}
    assert frozenset(("S1", "S3")) in cross
    assert frozenset(("A", "S3")) in cross
    with pytest.warns(RelatednessWarning, match="in different families") as record:
        enforce_relatedness_check(related, RelatednessCheckPolicy.FAIL)
    assert len(record) == 1
    assert flagged_pairs(duplicate) == {frozenset(("S2", "X1"))}
    with pytest.raises(InputError, match="F S2 and H X1"):
        enforce_relatedness_check(duplicate, RelatednessCheckPolicy.FAIL)


@pytest.mark.parametrize(
    ("n", "called", "status"),
    [
        (500, {}, "not run: 500 markers"),
        (N_MARKERS, dict.fromkeys(("S1", "S2", "K1"), 200), "not run: no pair"),
    ],
)
def test_check_without_enough_markers_says_it_did_not_run(
    n: int, called: dict[str, int], status: str
) -> None:
    # Arrange
    sim = simulate(FAMILY, n=n)

    # Act
    result = check(FAMILY, sim, genotyped=["S1", "S2", "K1"], called=called)

    # Assert
    assert result.status.startswith(status)
    summary = summarise_relatedness(result, RelatednessCheckPolicy.WARN)
    assert summary.status == result.status
    with pytest.warns(RelatednessWarning, match="not run"):
        enforce_relatedness_check(result, RelatednessCheckPolicy.FAIL)


NON_PATERNITY = [*FAMILY[:7], ("F", "NP", "0", "0", "1", "1"), ("F", "S2", "NP", "SA", "2", "1"), FAMILY[8]]  # fmt: skip
"""The truth when S2's recorded father A is not her father, which the check flags."""


def test_markers_over_too_short_a_genome_classify_no_pair() -> None:
    # Arrange: 0 to 119 cM fills 24 bins of 5 cM.
    sim = simulate(NON_PATERNITY)
    sim.span_cm = 119.0

    # Act
    result = check(FAMILY, sim)

    # Assert
    assert result.status == (
        f"not run: the markers cover 120 cM of autosomes (at least {MIN_SPAN_CM} cM needed)"
    )
    assert result.flagged.is_empty()
    assert (result.pairs["observed"] == "NA").all()
    assert result.pairs["observed_kinship"].is_finite().all()


def test_too_short_a_genome_is_recorded_and_only_warns() -> None:
    # Arrange
    sim = simulate(NON_PATERNITY)
    sim.span_cm = 119.0
    result = check(FAMILY, sim)

    # Act
    summary = summarise_relatedness(result, RelatednessCheckPolicy.FAIL)
    with pytest.warns(RelatednessWarning, match="not run: the markers cover 120 cM"):
        enforce_relatedness_check(result, RelatednessCheckPolicy.FAIL)

    # Assert
    assert summary.span_cm == 120


def test_pair_called_over_a_short_stretch_is_not_classified() -> None:
    # Arrange: S2 is called only over the first 200 cM, in 2,000 markers.
    sim = simulate(NON_PATERNITY)

    # Act
    result = check(FAMILY, sim, called={"S2": 2_000})

    # Assert
    assert result.status == "run"
    row = pair(result, "A", "S2")
    assert row["markers"] == 2_000
    assert row["span_cm"] == 200
    assert row["observed"] == "NA"
    assert not row["flagged"]
    assert pair(result, "A", "S1")["observed"] == "parent-offspring"
    assert pair(result, "A", "S1")["span_cm"] == covered_cm(
        span_bins(sim.markers(), np.arange(N_MARKERS))
    )


def test_coverage_counts_filled_autosomal_bins_only() -> None:
    # Arrange: chromosome 1 filled from 0 to 99 cM, chromosome 2 only at its
    # ends, X filled, and one marker without a position.
    filled = np.arange(100.0)
    ends = [0.0, 1.0, 2.0, 197.0, 198.0, 199.0]
    cm = [*filled, *ends, *filled, None]
    chrom = ["1"] * 100 + ["2"] * len(ends) + ["X"] * 100 + ["1"]
    markers = markers_from({"id": [f"m{i}" for i in range(len(cm))],
                            "chrom": chrom, "cm": cm,
                            "ALL": [0.3] * len(cm)})  # fmt: skip

    # Act
    span = covered_cm(span_bins(markers, np.arange(len(cm))))

    # Assert
    assert span == 100 + 2 * 5


def test_check_with_enough_markers_has_run() -> None:
    # Arrange
    sim = simulate(FAMILY)

    # Act
    result = check(FAMILY, sim)

    # Assert
    assert result.status == "run"


def distant(kinship: float) -> Recorded:
    return Recorded(kinship, kinship, False, False, True)


def flagged_at(recorded: float, observed: float, ibs0: float = 0.1) -> bool:
    """Whether a distant pair is flagged, at whole-genome coverage."""
    span = int(GENOME_CM)
    label = observed_label(observed, ibs0, 100_000, span)
    return is_flagged(distant(recorded), observed, ibs0, label, span)


def test_consanguineous_first_degree_range_pair_uses_the_spread_margin() -> None:
    # Arrange
    half_siblings_and_cousins = Recorded(0.1875, 0.1875, False, False, True)
    span = int(GENOME_CM)
    near_label = observed_label(0.15, 0.1, 100_000, span)
    far_label = observed_label(0.0, 0.1, 100_000, span)

    # Act
    near = is_flagged(half_siblings_and_cousins, 0.15, 0.1, near_label, span)
    far = is_flagged(half_siblings_and_cousins, 0.0, 0.1, far_label, span)

    # Assert
    assert not near
    assert far


def test_kinship_spread_script_constants_match_the_package() -> None:
    # Arrange
    path = Path(__file__).parent.parent / "scripts" / "kinship_spread.py"
    spec = importlib.util.spec_from_file_location("kinship_spread", path)
    assert spec is not None
    assert spec.loader is not None
    script = importlib.util.module_from_spec(spec)

    # Act
    spec.loader.exec_module(script)

    # Assert
    assert script.GENOME_CM == pytest.approx(GENOME_CM, abs=0.05)
    assert script.MIN_SPAN_CM == MIN_SPAN_CM
    assert script.KINSHIP_MARGIN == KINSHIP_MARGIN


@pytest.mark.parametrize(
    ("recorded", "observed"),
    [
        (0.125, 0.077),  # grandparent and grandchild, public family
        (0.125, 0.080),
        (0.125, 0.083),
        (0.0156, 0.002),  # second cousins
        (0.0156, -0.005),
        (0.156, 0.20),  # half-siblings whose mothers are half-sisters
    ],
)
def test_true_distant_relatives_within_the_spread_are_not_flagged(
    recorded: float, observed: float
) -> None:
    # Arrange, Act
    flagged = flagged_at(recorded, observed)

    # Assert
    assert not flagged


@pytest.mark.parametrize(
    ("recorded", "observed"),
    [
        (0.0625, 0.0),  # first cousins, swap with an unrelated sample
        (0.0625, -0.01),
        (0.0625, 0.125),  # cousins who are really half-siblings
        (0.125, 0.25),  # grandparent seen as parent and child
        (0.125, 0.0),  # grandparent swapped with an unrelated sample
    ],
)
def test_distant_relatives_outside_the_spread_are_flagged(
    recorded: float, observed: float
) -> None:
    # Arrange, Act
    flagged = flagged_at(recorded, observed)

    # Assert
    assert flagged


def test_spouses_seen_as_related_are_flagged_by_the_strict_rule() -> None:
    # Arrange, Act
    related = flagged_at(0.0, 0.06)
    near = flagged_at(0.0, 0.025)

    # Assert
    assert related
    assert not near


def test_distant_pair_margin_never_falls_below_the_kinship_margin() -> None:
    # Arrange
    expected = 0.01

    # Act
    spread = spread_margin(expected)
    flagged = flagged_at(expected, 0.046)
    near = flagged_at(expected, expected + 0.015)

    # Assert
    assert spread < KINSHIP_MARGIN
    assert flagged
    assert not near


def test_spread_margin_is_safe_for_kinship_at_or_below_zero() -> None:
    # Arrange
    kinships = (0.0, -0.0167)

    # Act
    margins = [spread_margin(kinship) for kinship in kinships]

    # Assert
    assert margins == [KINSHIP_MARGIN, KINSHIP_MARGIN]


def test_spread_margin_widens_when_coverage_is_partial() -> None:
    # Arrange
    kinship = 0.125

    # Act
    whole = spread_margin(kinship)
    half = spread_margin(kinship, GENOME_CM / 2)
    more = spread_margin(kinship, 2 * GENOME_CM)

    # Assert
    assert half == pytest.approx(whole * 2**0.5)
    assert more == whole


def test_grandparent_pair_at_partial_coverage_uses_the_wider_margin() -> None:
    # Arrange
    pedigree_pair = distant(0.125)
    label = observed_label(0.05, 0.1, 100_000, 1_800)

    # Act
    whole_genome = is_flagged(pedigree_pair, 0.05, 0.1, label)
    partial = is_flagged(pedigree_pair, 0.05, 0.1, label, 1_800)

    # Assert
    assert whole_genome
    assert not partial


def test_distant_pair_of_an_inbred_individual_does_not_raise() -> None:
    # Arrange
    inbred = Recorded(0.03125, -0.0167, False, False, True)

    # Act
    far = is_flagged(inbred, 0.0, 0.1, "unrelated")
    related = is_flagged(inbred, 0.125, 0.1, "second degree")

    # Assert
    assert not far
    assert related


@pytest.mark.parametrize(
    ("recorded", "observed"),
    [(0.0156, -0.02), (0.0156, -0.05), (0.0078, -0.02), (0.0078, -0.05)],
)
def test_distant_cousins_with_negative_kinship_are_not_flagged(
    recorded: float, observed: float
) -> None:
    # Arrange, Act
    flagged = flagged_at(recorded, observed)

    # Assert
    assert not flagged


@pytest.mark.parametrize("recorded", [0.125, 0.0625])
def test_distant_pair_that_looks_like_parent_and_child_is_flagged(
    recorded: float,
) -> None:
    # Arrange
    label = observed_label(0.18, 0.0, 100_000, 2_800)

    # Act
    flagged = is_flagged(distant(recorded), 0.18, 0.0, label)

    # Assert
    assert label == "parent-offspring"
    assert flagged


def test_first_degree_rules_are_unchanged() -> None:
    # Arrange
    siblings = Recorded(0.25, 0.25, False, True, True)
    parent = Recorded(0.25, 0.25, True, False, True)

    # Act
    siblings_second = is_flagged(siblings, 0.125, 0.1, "second degree")
    parent_ibs0 = is_flagged(parent, 0.25, 0.01, "full siblings")

    # Assert
    assert siblings_second
    assert parent_ibs0


def test_in_law_swapped_into_a_grandchild_is_flagged() -> None:
    # Arrange
    sim = simulate(FAMILY)

    # Act
    result = check(FAMILY, sim, sources={"S2": "SB", "SB": "S2"})

    # Assert
    flagged = flagged_pairs(result)
    assert frozenset(("A", "S2")) in flagged
    assert frozenset(("SB", "K1")) in flagged


def test_swap_among_typed_grandparent_and_grandchild_only_is_flagged() -> None:
    # Arrange
    sim = simulate(FAMILY)

    # Act
    result = check(FAMILY, sim, sources={"S1": "SB"}, genotyped=["GF", "S1"])

    # Assert
    assert frozenset(("GF", "S1")) in flagged_pairs(result)


def test_cousin_swap_is_flagged_at_whole_genome_coverage_only() -> None:
    # Arrange
    cousins = distant(0.0625)
    label = observed_label(0.0, 0.1, 100_000, 3_500)

    # Act
    whole_genome = is_flagged(cousins, 0.0, 0.1, label, 3_500)
    partial = is_flagged(cousins, 0.0, 0.1, label, 2_000)

    # Assert
    assert whole_genome
    assert not partial


def test_swap_among_typed_distant_relatives_only_is_flagged() -> None:
    # Arrange
    sim = simulate(FAMILY)

    # Act
    result = check(FAMILY, sim, sources={"K1": "SA"}, genotyped=["GF", "S2", "K1"])

    # Assert
    flagged = flagged_pairs(result)
    assert frozenset(("GF", "K1")) in flagged
    assert frozenset(("S2", "K1")) in flagged
