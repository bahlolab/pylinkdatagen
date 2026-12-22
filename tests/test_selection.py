from pathlib import Path

import numpy as np
import polars as pl
import pytest

from pylinkdatagen.chromosomes import OTHER
from pylinkdatagen.errors import InputError
from pylinkdatagen.io.annotation import to_markers
from pylinkdatagen.legacy.drand48 import PerlRand
from pylinkdatagen.model import AnnotationFormat, Genotypes, Markers
from pylinkdatagen.selection import (
    best_candidate,
    bin_walk,
    default_min_dist,
    map_positions,
    random_candidate,
    select_markers,
    sort_markers,
)
from pylinkdatagen.selection_tables import (
    average_het,
    missing_marker_lines,
    write_missing_markers,
    write_ordered_snps,
    write_selected_counts,
    write_selected_snps,
    write_total_counts,
)


def make_markers(rows: list[tuple[str, str, int, float, float]]) -> Markers:
    """Universal-layout markers from `(id, chrom, pos, cm, CEU frequency)` rows."""
    frame = pl.DataFrame(
        {
            "id": [r[0] for r in rows],
            "chrom": [r[1] for r in rows],
            "pos": [str(r[2]) for r in rows],
            "cm": [str(r[3]) for r in rows],
            "allele_a": ["A"] * len(rows),
            "allele_b": ["G"] * len(rows),
            "CEU": [str(r[4]) for r in rows],
        }
    )
    return to_markers(frame, AnnotationFormat.UNIVERSAL)


def selected_ids(markers: Markers, **options) -> list[str]:
    """IDs chosen by `select_markers` on chromosome-ordered markers, CEU frequencies."""
    ordered = sort_markers(markers)
    selection = select_markers(ordered, "CEU", **options)
    return ordered.markers.frame["id"].gather(selection.rows).to_list()


class FixedDraws:
    """A `Uniform` that returns `n * u` for each value `u` in turn."""

    def __init__(self, *values: float) -> None:
        self.values = list(values)
        self.calls: list[float] = []

    def rand(self, n: float = 1.0) -> float:
        self.calls.append(n)
        return n * self.values.pop(0)


def test_sort_orders_by_chromosome_position_then_id():
    # Arrange
    markers = make_markers(
        [
            ("rsY", "Y", 1, 0.0, 0.5),
            ("rsX", "X", 5, 0.1, 0.5),
            ("rs_b", "2", 300, 0.3, 0.5),
            ("rs_c", "10", 100, 0.1, 0.5),
            ("rs_a", "2", 300, 0.3, 0.5),
            ("rs_d", "2", 200, 0.2, 0.5),
        ]
    )

    # Act
    ordered = sort_markers(markers)

    # Assert
    assert ordered.markers.frame["id"].to_list() == [
        "rs_d",
        "rs_a",
        "rs_b",
        "rs_c",
        "rsX",
        "rsY",
    ]
    assert ordered.chromosome.tolist() == [2, 2, 2, 10, 23, OTHER]
    assert ordered.rows(2) == range(3)
    assert ordered.rows(5) == range(0)
    assert ordered.rows(23) == range(4, 5)
    assert ordered.rows(OTHER) == range(5, 6)
    assert ordered.present() == {2, 10, 23}


def test_bin_walk_reports_empty_bins():
    # Act
    bins = [(start, stop) for _, start, stop in bin_walk([0.1, 0.7], 0.3, False)]

    # Assert
    assert bins == [(0, 1), (1, 1), (1, 2)]


def test_bin_walk_running_end_accumulates_like_perl():
    # Act
    uppers = [upper for upper, _, _ in bin_walk([0.0, 0.95], 0.3, False)]

    # Assert
    assert uppers == [0.6, 0.8999999999999999, 1.2, 1.5]


def test_bin_walk_puts_last_marker_alone_like_r997():
    # Act
    bins = [(start, stop) for _, start, stop in bin_walk([0.1, 0.2, 0.25], 0.3, True)]

    # Assert
    assert bins == [(0, 2), (2, 3)]


@pytest.mark.divergence(4)
def test_last_marker_is_binned_with_its_neighbours():
    # Arrange
    markers = make_markers(
        [
            ("rs1", "1", 1, 0.1, 0.1),
            ("rs2", "1", 2, 0.2, 0.5),
            ("rs3", "1", 3, 0.28, 0.4),
        ]
    )

    # Act
    fixed = selected_ids(markers, binsize=0.3, min_dist=0.05)
    r997 = selected_ids(markers, binsize=0.3, min_dist=0.05, last_marker_alone=True)

    # Assert
    assert fixed == ["rs2"]
    assert r997 == ["rs2", "rs3"]


def test_selects_most_heterozygous_marker_per_bin():
    # Arrange
    markers = make_markers(
        [
            ("rs1", "1", 1, 0.20, 0.1),
            ("rs2", "1", 2, 0.25, 0.5),
            ("rs3", "1", 3, 0.40, 0.3),
            ("rs4", "1", 4, 0.50, 0.45),
        ]
    )

    # Act
    ids = selected_ids(markers, binsize=0.3, min_dist=0.1)

    # Assert
    assert ids == ["rs2", "rs4"]


def test_equal_heterozygosity_goes_to_earlier_position():
    # Arrange
    markers = make_markers(
        [("rs_late", "1", 20, 0.2, 0.3), ("rs_early", "1", 10, 0.2, 0.3)]
    )

    # Act
    ids = selected_ids(markers, binsize=0.3, min_dist=0.1)

    # Assert
    assert ids == ["rs_early"]


def test_min_dist_skips_markers_too_close_to_previous_selection():
    # Arrange
    markers = make_markers(
        [
            ("rs1", "1", 1, 0.25, 0.5),
            ("rs2", "1", 2, 0.35, 0.5),
            ("rs3", "1", 3, 0.50, 0.2),
        ]
    )

    # Act
    ids = selected_ids(markers, binsize=0.3, min_dist=0.2)

    # Assert
    assert ids == ["rs1", "rs3"]


def test_first_selection_measures_min_dist_from_zero():
    # Arrange
    markers = make_markers([("rs1", "1", 1, 0.05, 0.5), ("rs2", "1", 2, 0.4, 0.5)])

    # Act
    ordered = sort_markers(markers)
    selection = select_markers(ordered, "CEU", 0.3, 0.1)

    # Assert
    assert [b.chosen for b in selection.bins] == [None, 1]


@pytest.mark.divergence(1)
def test_min_dist_zero_selects_best_marker():
    # Arrange
    markers = make_markers([("rs1", "1", 1, 0.1, 0.1), ("rs2", "1", 2, 0.11, 0.5)])

    # Act
    ids = selected_ids(markers, binsize=0.3, min_dist=0.0)

    # Assert
    assert ids == ["rs2"]


def test_binsize_zero_keeps_every_marker():
    # Arrange
    markers = make_markers([("rs1", "1", 1, 0.1, 0.1), ("rsY", "Y", 2, 0.0, 0.5)])

    # Act
    ordered = sort_markers(markers)
    selection = select_markers(ordered, "CEU", 0, 0)

    # Assert
    assert selection.rows.tolist() == [0, 1]
    assert selection.bins == ()


def test_other_chromosomes_and_excluded_regions_are_not_selected():
    # Arrange
    markers = make_markers(
        [
            ("rs1", "1", 1, 0.1, 0.5),
            ("rs2", "2", 1, 0.1, 0.5),
            ("rsY", "Y", 1, 0.1, 0.5),
        ]
    )

    # Act
    ordered = sort_markers(markers, {"2": []})
    selection = select_markers(ordered, "CEU", 0.3, 0.05)

    # Assert
    assert ordered.markers.frame["id"].gather(selection.rows).to_list() == ["rs2"]


def test_random_choice_draws_among_markers_past_min_dist():
    # Arrange
    markers = make_markers(
        [
            ("rs1", "1", 1, 0.01, 0.5),
            ("rs2", "1", 2, 0.10, 0.5),
            ("rs3", "1", 3, 0.20, 0.5),
            ("rs4", "1", 4, 0.25, 0.5),
        ]
    )
    draws = FixedDraws(0.99)

    # Act
    ids = selected_ids(markers, binsize=0.3, min_dist=0.05, random=draws)

    # Assert: rs1 is too close to 0 cM, so the draw is over the three markers left.
    assert draws.calls == [3]
    assert ids == ["rs4"]


def test_random_choice_skips_bin_without_eligible_marker():
    # Arrange
    markers = make_markers([("rs1", "1", 1, 0.25, 0.5), ("rs2", "1", 2, 0.35, 0.5)])
    draws = FixedDraws(0.0)

    # Act
    ids = selected_ids(markers, binsize=0.3, min_dist=0.2, random=draws)

    # Assert
    assert ids == ["rs1"]
    assert draws.calls == [1]


def test_nan_map_position_is_rejected():
    # Arrange
    markers = make_markers([("rs1", "1", 1, float("nan"), 0.5)])

    # Act and assert
    with pytest.raises(InputError, match="NaN"):
        selected_ids(markers, binsize=0.3, min_dist=0.1)


@pytest.mark.parametrize(("binsize", "expected"), [(0.3, 0.15), (1.0, 0.2), (0, 0)])
def test_default_min_dist(binsize, expected):
    # Act
    min_dist = default_min_dist(binsize)

    # Assert
    assert min_dist == expected


@pytest.fixture
def two_chromosomes() -> Markers:
    return make_markers(
        [
            ("rs1", "1", 100, 0.5, 0.5),
            ("rs2", "1", 200, 0.55, 0.1),
            ("rs3", "1", 300, 1.0, 0.2),
            ("rsY", "Y", 50, 0.0, 0.5),
        ]
    )


def test_write_total_counts(tmp_path: Path, two_chromosomes):
    # Arrange
    ordered = sort_markers(two_chromosomes, {"1": [], "X": []})

    # Act
    write_total_counts(tmp_path / "total.txt", ordered)

    # Assert
    assert (tmp_path / "total.txt").read_text() == "Chr\t#_SNPs\n1\t3\n23\t0\n"


def test_write_ordered_snps(tmp_path: Path, two_chromosomes):
    # Arrange
    ordered = sort_markers(two_chromosomes, {"1": [], "X": []})

    # Act
    write_ordered_snps(tmp_path / "ordered.txt", ordered, "CEU")

    # Assert
    lines = (tmp_path / "ordered.txt").read_text().splitlines()
    assert lines[1] == "1\trs1\t1\tA\t0.5\t0.5\t0.5\trs1\t100\t"
    assert lines[4:] == ["-" * 25, "3", "-" * 25]


def test_write_selection_tables(tmp_path: Path, two_chromosomes):
    # Arrange
    ordered = sort_markers(two_chromosomes, {"1": [], "X": []})
    selection = select_markers(ordered, "CEU", 0.3, 0.6)

    # Act
    write_missing_markers(tmp_path / "missing.txt", ordered, selection)
    write_selected_counts(tmp_path / "counts.txt", ordered, selection)
    write_selected_snps(tmp_path / "selected.txt", ordered, selection)

    # Assert
    assert (tmp_path / "missing.txt").read_text() == (
        "Chromosome\tInterval\n"
        "1chr1 bin (0.6,0.9)\n"
        "There is no marker in this bin with distance from previous SNP greater "
        "than or equal to 0.6 cM.\n"
        "1chr1 bin (1.2,1.5)\n"
        "# of Snps chosen from chromosome 1 is 1\n"
        "Average heterozygosity of chosen snps = 0.3200\n\n"
        "# of Snps chosen from chromosome 23 is 0\n"
        "Average heterozygosity of chosen snps = na\n\n"
    )
    assert (tmp_path / "counts.txt").read_text() == (
        "Chr\t#_SNPs\tAverage_Heterozygosity\n1\t1\t0.3200\n23\t0\tna\n"
    )
    assert (tmp_path / "selected.txt").read_text() == "rs3\n"


def test_write_missing_markers_random_mode(tmp_path: Path, two_chromosomes):
    # Arrange
    ordered = sort_markers(two_chromosomes, {"1": []})
    selection = select_markers(ordered, "CEU", 0.3, 0.1, FixedDraws(0.0, 0.0))

    # Act
    write_missing_markers(tmp_path / "missing.txt", ordered, selection)

    # Assert
    assert (tmp_path / "missing.txt").read_text().splitlines()[:3] == [
        "Chromosome\tInterval",
        "1No snp in interval (0.3,0.6)",
        "1No snp in interval (0.9,1.2)",
    ]


def test_write_missing_markers_binsize_zero_is_header_only(tmp_path: Path):
    # Arrange
    ordered = sort_markers(make_markers([("rs1", "1", 1, 0.1, 0.5)]))
    selection = select_markers(ordered, "CEU", 0, 0)

    # Act
    write_missing_markers(tmp_path / "missing.txt", ordered, selection)

    # Assert
    assert (tmp_path / "missing.txt").read_text() == "Chromosome\tInterval\n"


def test_rows_rejects_a_chromosome_number_above_x() -> None:
    # Arrange
    ordered = sort_markers(make_markers([("rs1", "1", 100, 0.1, 0.5)]))

    # Act and assert
    with pytest.raises(ValueError, match="1 to 23 or OTHER"):
        ordered.rows(24)


@pytest.mark.divergence(67)
def test_random_choice_lies_in_its_bin_and_keeps_the_minimum_distance():
    # Arrange
    rows = [
        (f"rs{i}", "1", i + 1, i * 0.05, 0.1 + 0.4 * (i % 3) / 2) for i in range(80)
    ]
    ordered = sort_markers(make_markers(rows))
    cm = ordered.markers.frame["cm"].to_numpy()

    # Act
    selection = select_markers(ordered, "CEU", 0.3, 0.1, PerlRand(12345))

    # Assert
    chosen = cm[selection.rows]
    assert selection.random
    assert len(chosen) > 5
    assert np.all(np.diff(chosen) >= 0.1 - 1e-9)
    picked = [b for b in selection.bins if b.chosen is not None]
    assert len(picked) == len(chosen)
    assert all(b.chosen in b.rows for b in picked)


def test_random_mode_missing_markers_lists_only_empty_bins():
    # Arrange
    markers = make_markers(
        [
            ("rs1", "1", 1, 0.1, 0.4),
            ("rs2", "1", 2, 0.2, 0.5),
            ("rs3", "1", 3, 1.0, 0.5),
        ]
    )
    ordered = sort_markers(markers)
    selection = select_markers(ordered, "CEU", 0.3, 0.0, PerlRand(7))

    # Act
    text = "".join(missing_marker_lines(ordered, selection))

    # Assert
    assert text.startswith("1No snp in interval (")
    assert "chr1 bin" not in text
    assert "There is no marker in this bin" not in text
    assert (
        "# of Snps chosen from chromosome 1 is 2\n"
        f"Average heterozygosity of chosen snps = {average_het(selection.het)}\n\n"
    ) in text


# Tests added to kill mutants found with mutmut (see docs/testing.md).


def test_present_lists_chromosome_one() -> None:
    # Arrange
    markers = make_markers([("rs1", "1", 1, 0.1, 0.5), ("rs2", "2", 1, 0.1, 0.5)])

    # Act
    present = sort_markers(markers).present()

    # Assert
    assert present == {1, 2}


def test_sort_keeps_source_rows_and_one_start_per_chromosome() -> None:
    # Arrange
    markers = make_markers([("b", "2", 5, 0.1, 0.5), ("a", "1", 9, 0.1, 0.5)])

    # Act
    ordered = sort_markers(markers)

    # Assert
    assert ordered.source_rows.tolist() == [1, 0]
    assert len(ordered.starts) == 24
    assert ordered.starts[:3].tolist() == [0, 1, 2]


def test_missing_position_sorts_as_zero_before_position_one() -> None:
    # Arrange
    frame = pl.DataFrame(
        {
            "id": ["a", "z"],
            "chrom": ["1", "1"],
            "pos": [1, None],
            "cm": ["0.1", "0.1"],
            "allele_a": ["A", "A"],
            "allele_b": ["G", "G"],
            "CEU": ["0.5", "0.5"],
        }
    )

    # Act
    ordered = sort_markers(to_markers(frame, AnnotationFormat.UNIVERSAL))

    # Assert
    assert ordered.markers.frame["id"].to_list() == ["z", "a"]


def test_bin_walk_rejects_a_zero_bin_size() -> None:
    # Act and assert
    with pytest.raises(ValueError, match="bin size must be positive, not 0"):
        list(bin_walk([0.1], 0, False))


def test_bin_walk_closes_a_bin_at_its_upper_edge() -> None:
    # Act
    walk = list(bin_walk([0.5, 1.0, 1.5], 1.0, False))

    # Assert
    assert walk == [(2.0, 0, 1), (3.0, 1, 3)]


def test_best_candidate_with_zero_min_dist_ignores_the_previous_position() -> None:
    # Arrange: both rows lie before the last selection
    het, cm = [0.5, 0.4], [1.0, 2.0]

    # Act
    chosen = best_candidate(range(2), het, cm, 3.0, 0.0)

    # Assert
    assert chosen == 0


def test_best_candidate_of_an_empty_bin_is_none() -> None:
    # Act and assert
    assert best_candidate(range(0), [], [], 0.0, 0.0) is None


def test_best_candidate_accepts_a_marker_exactly_min_dist_away() -> None:
    # Act
    chosen = best_candidate(range(1), [0.5], [1.0], 0.5, 0.5)

    # Assert
    assert chosen == 0


def test_random_candidate_accepts_a_marker_exactly_min_dist_away() -> None:
    # Act
    chosen = random_candidate(range(1), [1.0], 0.5, 0.5, FixedDraws(0.0))

    # Assert
    assert chosen == 0


def test_missing_map_position_counts_as_zero() -> None:
    # Arrange
    markers = make_markers([("rs1", "1", 1, 0.5, 0.5)])
    frame = markers.frame.with_columns(pl.lit(None, dtype=pl.Float64).alias("cm"))

    # Act
    cm = map_positions(markers.with_frame(frame))

    # Assert
    assert cm == [0.0]


def test_nan_message_is_exact() -> None:
    # Arrange
    markers = make_markers([("rs1", "1", 1, float("nan"), 0.5)])

    # Act and assert
    with pytest.raises(InputError, match=r"^Genetic map positions must not be NaN\.$"):
        map_positions(markers)


@pytest.mark.parametrize(("binsize", "min_dist"), [(-1.0, 0.0), (1.0, -0.1)])
def test_negative_bin_size_or_min_dist_is_rejected(
    binsize: float, min_dist: float
) -> None:
    # Arrange
    ordered = sort_markers(make_markers([("rs1", "1", 1, 0.1, 0.5)]))

    # Act and assert
    with pytest.raises(
        InputError, match=r"^bin size and minimum distance must not be negative$"
    ):
        select_markers(ordered, "CEU", binsize, min_dist)


def test_binsize_zero_selection_records_its_settings() -> None:
    # Arrange
    ordered = sort_markers(make_markers([("rs1", "1", 1, 0.1, 0.5)]))

    # Act
    selection = select_markers(ordered, "CEU", 0, 0.25)

    # Assert
    assert selection.het.tolist() == [0.5]
    assert selection.chromosomes == ordered.included
    assert selection.binsize == 0
    assert selection.min_dist == 0.25
    assert selection.random is False


def test_empty_selection_has_integer_rows() -> None:
    # Arrange: the only marker is closer to 0 than min_dist
    ordered = sort_markers(make_markers([("rs1", "1", 1, 0.1, 0.5)]))

    # Act
    selection = select_markers(ordered, "CEU", 1.0, 0.5)

    # Assert
    assert selection.rows.dtype == np.int64
    assert selection.rows.size == 0


def test_ordered_genotypes_follow_the_sorted_marker_order() -> None:
    # Arrange
    markers = make_markers([("b", "2", 5, 0.1, 0.5), ("a", "1", 9, 0.1, 0.5)])
    genotypes = Genotypes(
        marker_ids=markers.frame["id"],
        sample_ids=(("F", "s"),),
        calls=np.array([[2], [0]], dtype=np.int8),
    )

    # Act
    ordered = sort_markers(markers).genotypes(genotypes)

    # Assert
    assert ordered.calls[:, 0].tolist() == [0, 2]
