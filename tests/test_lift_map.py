"""`scripts/annotation/lift_map.py` on tiny synthetic maps and chain files."""

import gzip
import hashlib
import importlib.util
from collections.abc import Sequence
from pathlib import Path
from types import ModuleType

import numpy as np
import polars as pl
import pytest

from pylinkdatagen.resources.build import read_eagle_map

SCRIPT = Path(__file__).parents[1] / "scripts" / "annotation" / "lift_map.py"


@pytest.fixture(scope="module")
def lift_map() -> ModuleType:
    spec = importlib.util.spec_from_file_location("lift_map", SCRIPT)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# hg38 position -> hits on hg19. 1000 is unmapped, 2000 maps to chromosome 2, 3000
# maps twice, 6000 and 7000 sit in a segment that is moved upstream on hg19 (in order, so
# they come before every other point out of cM order), and 9500 is on the minus strand.
HITS: dict[int, list[tuple[str, int, str]]] = {
    500: [("chr1", 400, "+")],
    1000: [],
    2000: [("chr2", 2100, "+")],
    3000: [("chr1", 2900, "+"), ("chr5", 10, "+")],
    4000: [("chr1", 3900, "+")],
    5000: [("chr1", 4900, "+")],
    6000: [("chr1", 300, "+")],
    7000: [("chr1", 310, "+")],
    8000: [("chr1", 5900, "+")],
    9000: [("chr1", 8900, "+")],
    9500: [("chr1", 9400, "-")],
}


def fake_lift(chrom: str, pos: int) -> Sequence[tuple[str, int, str]]:
    return HITS[pos] if chrom == "1" else []


def synthetic_map() -> pl.DataFrame:
    positions = sorted(HITS)
    return pl.DataFrame(
        {
            "chrom": ["1"] * len(positions),
            "pos": positions,
            "cm": [0.1 * i for i in range(len(positions))],
        }
    )


def test_monotone_subset_drops_the_fewest_points(lift_map: ModuleType) -> None:
    # Arrange: points 3 and 4 (cM 5 and 6) moved before point 2.
    pos = np.array([10, 20, 15, 16, 30, 40])
    cm = np.array([1.0, 2.0, 5.0, 6.0, 3.0, 4.0])

    # Act
    keep = lift_map.monotone_subset(pos, cm)

    # Assert
    assert keep.tolist() == [True, True, False, False, True, True]


def test_monotone_subset_keeps_one_point_per_position(lift_map: ModuleType) -> None:
    # Arrange
    pos = np.array([10, 20, 20, 20, 30])
    cm = np.array([1.0, 2.0, 2.0, 2.5, 3.0])

    # Act
    keep = lift_map.monotone_subset(pos, cm)

    # Assert
    assert keep.sum() == 3
    assert sorted(pos[keep].tolist()) == [10, 20, 30]


def test_monotone_subset_is_not_padded_by_repeated_pairs(lift_map: ModuleType) -> None:
    # Arrange: four copies of one (position, cM) pair after a run of three.
    pos = np.array([1, 2, 3, 10, 10, 10, 10])
    cm = np.array([5.0, 6.0, 7.0, 1.0, 1.0, 1.0, 1.0])

    # Act
    keep = lift_map.monotone_subset(pos, cm)

    # Assert
    assert keep.tolist() == [True, True, True, False, False, False, False]


def test_monotone_subset_keeps_the_first_of_repeated_pairs(
    lift_map: ModuleType,
) -> None:
    # Arrange
    pos = np.array([10, 20, 20, 30])
    cm = np.array([1.0, 2.0, 2.0, 3.0])

    # Act
    keep = lift_map.monotone_subset(pos, cm)

    # Assert
    assert keep.tolist() == [True, True, False, True]


def test_lift_map_counts_each_kind_of_drop(lift_map: ModuleType) -> None:
    # Act
    lifted, counts = lift_map.lift_map(synthetic_map(), fake_lift)

    # Assert
    assert counts.row(0, named=True) == {
        "chrom": "1",
        "input": 11,
        "unmapped": 1,
        "multiple": 1,
        "other_chrom": 1,
        "inverted": 1,
        "duplicate": 0,
        "non_monotone": 2,
        "kept": 5,
    }
    assert lifted["pos"].to_list() == [400, 3900, 4900, 5900, 8900]
    assert lifted["cm"].to_list() == pytest.approx([0.0, 0.4, 0.5, 0.8, 0.9])


def test_lift_map_drops_points_of_an_inverted_segment(lift_map: ModuleType) -> None:
    # Arrange: 400 to 600 are inverted in place, so 400 and 600 swap places.
    hits = {
        300: [("chr1", 300, "+")],
        400: [("chr1", 600, "-")],
        500: [("chr1", 500, "-")],
        600: [("chr1", 400, "-")],
        700: [("chr1", 700, "+")],
    }
    genetic_map = pl.DataFrame(
        {"chrom": ["1"] * 5, "pos": list(hits), "cm": [0.2, 1.0, 2.0, 3.0, 3.1]}
    )

    # Act
    lifted, counts = lift_map.lift_map(genetic_map, lambda _, pos: hits[pos])

    # Assert
    assert lifted["pos"].to_list() == [300, 700]
    assert counts.row(0, named=True)["inverted"] == 3
    assert counts.row(0, named=True)["non_monotone"] == 0


def test_lift_points_tests_chromosome_and_hit_count_before_strand(
    lift_map: ModuleType,
) -> None:
    # Arrange
    hits = {
        1: [("chr2", 10, "-")],
        2: [("chr1", 20, "-"), ("chr1", 30, "+")],
    }

    # Act
    _, reasons = lift_map.lift_points("1", [1, 2], lambda _, pos: hits[pos])

    # Assert
    assert reasons.tolist() == ["other_chrom", "multiple"]


def test_lift_map_recomputes_the_rate_to_the_next_point(lift_map: ModuleType) -> None:
    # Act
    lifted, _ = lift_map.lift_map(synthetic_map(), fake_lift)

    # Assert: 0.4 cM over 3,500 bp, ..., and 0 at the last point.
    expected = [0.4 / 3500 * 1e6, 0.1 / 1000 * 1e6, 0.3 / 1000 * 1e6, 0.1 / 3000 * 1e6]
    assert lifted["rate"].to_list() == pytest.approx([*expected, 0.0])


def test_written_map_reads_back_as_an_ordered_eagle_map(
    lift_map: ModuleType, tmp_path: Path
) -> None:
    # Arrange
    lifted, _ = lift_map.lift_map(synthetic_map(), fake_lift)
    path = tmp_path / "decode2019_avg_hg19.txt.gz"

    # Act
    lift_map.write_map(path, lifted)

    # Assert
    with gzip.open(path, "rt") as handle:
        assert handle.readline() == lift_map.HEADER
    read = read_eagle_map(path)
    assert read["pos"].to_list() == lifted["pos"].to_list()
    assert read["chrom"].unique().to_list() == ["1"]


def test_chain_lifter_reads_one_based_positions_from_a_chain_file(
    lift_map: ModuleType, tmp_path: Path
) -> None:
    # Arrange: chr1 bases 1-200 map 100 bases on, a 50-base gap opens on the hg19 side,
    # and bases 201-500 follow; chr2 maps to chr2 on the minus strand.
    chain = tmp_path / "toy.over.chain"
    chain.write_text(
        "chain 1000 chr1 1000 + 0 500 chr1 1000 + 100 650 1\n200 0 50\n300\n\n"
        "chain 1000 chr2 1000 + 0 100 chr2 1000 - 0 100 2\n100\n\n"
    )

    # Act
    lift = lift_map.chain_lifter(chain)

    # Assert
    assert lift("1", 1)[0][:2] == ("chr1", 101)
    assert lift("1", 201)[0][:2] == ("chr1", 351)
    assert lift("1", 501) == []
    assert lift("2", 1)[0] == ("chr2", 1000, "-")
    assert lift("3", 1) == []


def test_lift_map_keeps_going_when_no_point_of_a_chromosome_lifts(
    lift_map: ModuleType,
) -> None:
    # Arrange: chromosome 7 has no hits at all (fake_lift maps only chromosome 1).
    lost = pl.DataFrame({"chrom": ["7", "7"], "pos": [100, 200], "cm": [0.0, 0.5]})
    genetic_map = pl.concat([synthetic_map(), lost])

    # Act
    lifted, counts = lift_map.lift_map(genetic_map, fake_lift)

    # Assert
    assert lifted.schema == pl.Schema(lift_map.MAP_SCHEMA)
    assert lifted["chrom"].unique().to_list() == ["1"]
    assert counts.filter(pl.col("chrom") == "7").row(0, named=True) == {
        "chrom": "7",
        "input": 2,
        "unmapped": 2,
        "multiple": 0,
        "other_chrom": 0,
        "inverted": 0,
        "duplicate": 0,
        "non_monotone": 0,
        "kept": 0,
    }


def test_monotone_subset_of_no_points_is_empty(lift_map: ModuleType) -> None:
    # Act
    keep = lift_map.monotone_subset(np.zeros(0, dtype=np.int64), np.zeros(0))

    # Assert
    assert keep.shape == (0,)


def test_lift_map_counts_repeated_pairs_as_duplicates(lift_map: ModuleType) -> None:
    # Arrange: hg38 points 10 and 20 land on one hg19 position with the same cM.
    hits = {
        10: [("chr1", 100, "+")],
        20: [("chr1", 100, "+")],
        30: [("chr1", 300, "+")],
    }
    genetic_map = pl.DataFrame(
        {"chrom": ["1"] * 3, "pos": [10, 20, 30], "cm": [0.0, 0.0, 1.0]}
    )

    # Act
    lifted, counts = lift_map.lift_map(genetic_map, lambda chrom, pos: hits[pos])

    # Assert
    row = counts.row(0, named=True)
    assert (row["duplicate"], row["non_monotone"], row["kept"]) == (1, 0, 2)
    assert lifted["pos"].to_list() == [100, 300]


def test_verify_chain_stops_on_an_unexpected_checksum(
    lift_map: ModuleType, tmp_path: Path
) -> None:
    # Arrange
    chain = tmp_path / "hg38ToHg19.over.chain.gz"
    chain.write_bytes(b"not the UCSC chain")

    # Act and assert
    with pytest.raises(SystemExit, match="--chain-sha256"):
        lift_map.verify_chain(chain, lift_map.CHAIN_SHA256)


def test_verify_chain_accepts_a_deliberate_checksum(
    lift_map: ModuleType, tmp_path: Path
) -> None:
    # Arrange
    chain = tmp_path / "hg38ToHg19.over.chain.gz"
    chain.write_bytes(b"a newer chain")
    expected = hashlib.sha256(b"a newer chain").hexdigest()

    # Act
    result = lift_map.verify_chain(chain, expected)

    # Assert
    assert result is None
