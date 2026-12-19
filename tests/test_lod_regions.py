"""Tests for scripts/lod_regions.py: where two LOD curves differ and why."""

import gzip
from pathlib import Path

import lod_check
import lod_regions as lr
import numpy as np
import polars as pl
import pytest
from oracle_support import oracle_run_dir

GRID = 100_000
POSITIONS = list(range(100_000, 2_000_000, GRID))
HG19_SELECTED = [300_000, 900_000, 1_000_000, 1_100_000, 1_700_000]
PORT_SELECTED = [300_000, 900_000, 1_100_000, 1_700_000]
HET_POSITION = 1_000_000


def curve(positions: list[int], lods: list[float]) -> pl.DataFrame:
    return pl.DataFrame({"chrom": "1", "pos38": positions, "lod": lods})


def row(**fields: object) -> dict:
    """A markers.tsv row with every field present, as `region_markers` builds it."""
    base = {
        "role": "inside",
        "pos38": 1,
        "marker_hg19": None,
        "marker_grch38": None,
        "cm_hg19": None,
        "cm_grch38": None,
        "freq1_hg19": None,
        "freq1_grch38": None,
        "gt_hg19": None,
        "gt_grch38": None,
        "fate_in_hg19": "selected",
        "fate_in_grch38": "selected",
    }
    return base | fields


def shared(pos: int, cm: float, f_h: float, f_p: float, gt: str = "3=1/1") -> dict:
    return row(
        pos38=pos,
        marker_hg19=f"rs{pos}",
        marker_grch38=f"1:{pos}:A:G",
        cm_hg19=cm,
        cm_grch38=cm,
        freq1_hg19=f_h,
        freq1_grch38=f_p,
        gt_hg19=gt,
        gt_grch38=gt,
    )


# Curves and regions


def lod_file(tmp_path: Path, last: str) -> Path:
    path = tmp_path / "lods.tsv"
    path.write_text(
        f"chrom\tcm\tmarker\tlod\n1\t0.1\t1:100:A:G\t0.5\n1\t0.2\t1:200:A:G\t{last}\n"
    )
    return path


@pytest.mark.parametrize("bad", ["NaN", "inf"])
def test_read_curve_stops_on_a_lod_that_is_not_usable(tmp_path: Path, bad: str) -> None:
    # Arrange
    path = lod_file(tmp_path, bad)

    # Act
    with pytest.raises(SystemExit) as stop:
        lr.read_curve(path, None)

    # Assert
    assert "lods.tsv" in str(stop.value) and "1 autosomal" in str(stop.value)


def test_read_curve_reads_minus_infinity_far_below_the_floor(tmp_path: Path) -> None:
    # Arrange
    path = lod_file(tmp_path, "-inf")

    # Act
    curve = lr.read_curve(path, None)

    # Assert
    assert curve["lod"].to_list() == [0.5, lr.MINUS_INFINITY_LOD]


def test_minus_infinity_trough_is_at_least_as_wide_as_minus_ten() -> None:
    # Arrange
    def curve(middle: float) -> pl.DataFrame:
        return pl.DataFrame(
            {"chrom": ["1"] * 3, "pos38": [0, 1000, 2000], "lod": [1.0, middle, 1.0]}
        )

    flat = curve(1.0)

    # Act
    widths = []
    for middle in (-10.0, lr.MINUS_INFINITY_LOD):
        points = lr.apply_floor(lr.common_grid(curve(middle), flat, 10), -2.0)
        widths.append(points.filter(pl.col("lod_hg19") <= -2.0).height)

    # Assert
    assert widths[1] >= widths[0] > 0


def test_interpolate_does_not_extrapolate() -> None:
    # Arrange
    pos, lod = np.array([100.0, 200.0]), np.array([0.0, 1.0])
    grid = np.array([50.0, 100.0, 150.0, 200.0, 250.0])

    # Act
    out = lr.interpolate(pos, lod, grid)

    # Assert
    assert np.isnan(out[0]) and np.isnan(out[4])
    assert out[1:4].tolist() == [0.0, 0.5, 1.0]


def test_common_grid_covers_only_the_span_of_both_curves() -> None:
    # Arrange
    first = curve([120_000, 520_000], [0.0, 4.0])
    second = curve([200_000, 800_000], [1.0, 1.0])

    # Act
    points = lr.common_grid(first, second, GRID)

    # Assert
    assert points["pos"].to_list() == [200_000, 300_000, 400_000, 500_000]
    assert points["lod_hg19"].to_list() == pytest.approx([0.8, 1.8, 2.8, 3.8])


def agreement_points() -> pl.DataFrame:
    return pl.DataFrame(
        {
            "chrom": "1",
            "pos": [1, 2, 3, 4],
            "lod_hg19": [0.0, 1.0, 2.0, 3.0],
            "lod_grch38": [0.0, 1.0, 2.0, 0.0],
        }
    )


def test_agreement_gives_the_share_of_points_that_differ() -> None:
    # Arrange
    points = agreement_points()

    # Act
    share, _ = lr.agreement(points, 0.5)

    # Assert
    assert share == 0.25


def test_agreement_gives_the_pearson_correlation() -> None:
    # Arrange
    points = agreement_points()

    # Act
    _, corr = lr.agreement(points, 0.5)

    # Assert
    assert corr == pytest.approx(np.corrcoef([0, 1, 2, 3], [0, 1, 2, 0])[0, 1])


def test_apply_floor_raises_low_values_of_both_curves() -> None:
    # Arrange
    points = pl.DataFrame(
        {
            "chrom": ["1", "1"],
            "pos": [100, 200],
            "lod_hg19": [-2.8, 0.4],
            "lod_grch38": [-1.7, -3.0],
        }
    )

    # Act
    floored = lr.apply_floor(points, -2.0)

    # Assert
    assert floored["lod_hg19"].to_list() == [-2.0, 0.4]
    assert floored["lod_grch38"].to_list() == [-1.7, -2.0]


def ranked_regions() -> pl.DataFrame:
    # points 2 and 3 differ by 1.0, point 6 by 3.0, and 4 and 5 are close
    points = pl.DataFrame(
        {
            "chrom": "1",
            "pos": [i * GRID for i in range(1, 8)],
            "lod_hg19": [0.0] * 7,
            "lod_grch38": [0.0, 1.0, -1.0, 0.0, 0.2, 3.0, 0.0],
        }
    )
    return lr.find_regions(points, 0.5, GRID)


def test_find_regions_joins_adjacent_points() -> None:
    # Arrange, Act
    regions = ranked_regions()

    # Assert
    assert regions["start"].to_list() == [550_000, 150_000]
    assert regions["end"].to_list() == [650_000, 350_000]
    assert regions["length"].to_list() == [100_000, 200_000]


def test_find_regions_ranks_by_difference_times_length() -> None:
    # Arrange, Act
    regions = ranked_regions()

    # Assert
    assert regions["max_diff"].to_list() == [3.0, 1.0]
    assert regions["mean_lod_grch38"].to_list() == [3.0, 0.0]


def test_find_regions_splits_at_a_gap_in_the_grid() -> None:
    # Arrange: two far points one grid step and one gap apart
    points = pl.DataFrame(
        {
            "chrom": "1",
            "pos": [100_000, 200_000, 400_000],
            "lod_hg19": [0.0, 0.0, 0.0],
            "lod_grch38": [1.0, 1.0, 1.0],
        }
    )

    # Act
    regions = lr.find_regions(points, 0.5, GRID)

    # Assert
    assert regions.height == 2


# Markers


def test_pick_markers_adds_the_nearest_marker_when_none_is_near() -> None:
    # Arrange: the neighbours are 600 kb and more away
    selected = pl.DataFrame(
        {"pos38": [100_000, 700_000, 1_000_000, 1_700_000, 2_400_000]}
    )

    # Act
    picked = lr.pick_markers(selected, 900_000, 1_100_000)

    # Assert
    assert picked["pos38"].to_list() == [700_000, 1_000_000, 1_700_000]
    assert picked["role"].to_list() == ["left_flank", "inside", "right_flank"]


def test_pick_markers_adds_every_marker_within_500_kb_of_the_ends() -> None:
    # Arrange
    selected = pl.DataFrame(
        {
            "pos38": [
                100_000,
                600_000,
                700_000,
                1_000_000,
                1_400_000,
                1_550_000,
                1_700_000,
            ]
        }
    )

    # Act
    picked = lr.pick_markers(selected, 900_000, 1_100_000)

    # Assert
    assert picked["pos38"].to_list() == [
        600_000, 700_000, 1_000_000, 1_400_000, 1_550_000,
    ]  # fmt: skip
    assert picked["role"].to_list() == [
        "left_flank", "left_flank", "inside", "right_flank", "right_flank",
    ]  # fmt: skip


def test_canonical_gt_puts_the_smaller_allele_first() -> None:
    # Arrange
    token = "2/1"

    # Act
    result = lr.canonical_gt(token)

    # Assert
    assert result == "1/2"


def test_flip_gt_swaps_alleles_1_and_2_and_keeps_missing() -> None:
    # Arrange
    gt = "3=1/1;4=2/1;5=0/0"

    # Act
    result = lr.flip_gt(gt)

    # Assert
    assert result == "3=2/2;4=1/2;5=0/0"


def test_pattern_ignores_which_allele_is_called_1() -> None:
    # Arrange
    same_allele, other_allele = "3=1/1;4=2/2", "3=2/2;4=1/1"
    different = "3=1/1;4=1/1"

    # Act
    flipped = lr.pattern(same_allele) == lr.pattern(other_allele)
    distinct = lr.pattern(same_allele) != lr.pattern(different)

    # Assert
    assert flipped and distinct


def test_has_pattern_needs_a_call_for_every_called_member() -> None:
    # Arrange
    marker = "3=1/1;4=0/0"

    # Act
    with_call = lr.has_pattern(marker, "3=2/2;4=1/1")
    with_missing = lr.has_pattern("3=1/1;4=1/1", marker)
    nothing_called = lr.has_pattern("3=0/0;4=0/0", "3=1/1;4=1/1")

    # Assert
    assert with_call
    assert not with_missing
    assert not nothing_called


def selected(name: str, pos: int, allele1: str, gt: str, f1: float) -> pl.DataFrame:
    return pl.DataFrame(
        {
            "marker": name,
            "cm": pos / 1e6,
            "freq1": f1,
            "freq2": 1 - f1,
            "gt": gt,
            "pos38": pos,
            "allele1": allele1,
        }
    )


def empty_evidence(**sets: object) -> lr.Evidence:
    base = {
        "rs_at": {},
        "hg19_no_call": set(),
        "hg19_mendel": set(),
        "hg19_ordered": set(),
        "vcf_sites": set(),
        "vcf_no_call": set(),
        "port_mendel": set(),
        "port_ordered": set(),
    }
    return lr.Evidence(**(base | sets))  # ty: ignore[invalid-argument-type]


def paired_rows() -> list[dict]:
    # r997's allele 1 is G, the port's is A, so the genotype is flipped
    hg19 = selected("rs5", 500, "G", "3=1/1", 0.8)
    port = selected("1:500:A:G", 500, "A", "3=2/2", 0.2)
    ev = empty_evidence(rs_at={("1", 500): "rs5"})
    return lr.region_markers(1, "1", 400, 600, hg19, port, ev)


def test_region_markers_pair_a_marker_by_position() -> None:
    # Arrange, Act
    rows = paired_rows()

    # Assert
    assert len(rows) == 1
    assert rows[0]["fate_in_hg19"] == rows[0]["fate_in_grch38"] == "selected"


def test_region_markers_put_hg19_in_the_ports_allele_order() -> None:
    # Arrange, Act
    rows = paired_rows()

    # Assert
    assert rows[0]["gt_hg19"] == rows[0]["gt_grch38"] == "3=2/2"
    assert rows[0]["freq1_hg19"] == pytest.approx(0.2)


def test_two_markers_at_one_position_are_not_paired_unless_the_vcf_names_r997s() -> (
    None
):
    # Arrange: r997 selected rsA, but the VCF row and the port marker come from rsB
    hg19 = selected("rsA", 500, "G", "3=1/1", 0.8)
    port = selected("1:500:A:G", 500, "A", "3=1/1", 0.2)
    ev = empty_evidence(rs_at={("1", 500): "rsB"}, vcf_sites={("1", 500)})

    # Act
    rows = lr.region_markers(1, "1", 400, 600, hg19, port, ev)

    # Assert
    assert [r["pos38"] for r in rows] == [500, 500]
    assert rows[0]["marker_hg19"] == "rsA" and rows[0]["marker_grch38"] is None
    assert rows[0]["gt_hg19"] == "3=1/1"
    assert rows[0]["fate_in_grch38"] == "not_in_annotation"
    assert rows[1]["marker_hg19"] is None and rows[1]["marker_grch38"]
    assert rows[1]["fate_in_hg19"] == "not_ordered"


@pytest.mark.parametrize(
    ("site", "evidence", "fate"),
    [
        (("1", 5), {"rs_at": {("1", 5): "rs5"}}, "not_in_annotation"),
        (
            ("1", 5),
            {
                "rs_at": {("1", 5): "rs5"},
                "vcf_sites": {("1", 5)},
                "vcf_no_call": {("1", 5)},
            },
            "no_call",
        ),
        (
            ("1", 5),
            {
                "rs_at": {("1", 5): "rs5"},
                "vcf_sites": {("1", 5)},
                "port_mendel": {("1", 5)},
            },
            "removed_mendel",
        ),
        (
            ("1", 5),
            {
                "rs_at": {("1", 5): "rs5"},
                "vcf_sites": {("1", 5)},
                "port_ordered": {("1", 5)},
            },
            "ordered_not_selected",
        ),
        (
            ("1", 5),
            {"rs_at": {("1", 5): "rs5"}, "vcf_sites": {("1", 5)}},
            "not_ordered",
        ),
    ],
)
def test_fate_in_port(site: tuple[str, int], evidence: dict, fate: str) -> None:
    # Arrange
    ev = empty_evidence(**evidence)

    # Act
    result = lr.fate_in_port(site, ev)

    # Assert
    assert result == fate


@pytest.mark.parametrize(
    ("evidence", "fate"),
    [
        ({"rs_at": {("1", 5): "rs5"}, "hg19_no_call": {"rs5"}}, "no_call"),
        ({"rs_at": {("1", 5): "rs5"}, "hg19_mendel": {"rs5"}}, "removed_mendel"),
        (
            {"rs_at": {("1", 5): "rs5"}, "hg19_ordered": {"rs5"}},
            "ordered_not_selected",
        ),
        ({"rs_at": {("1", 5): "rs5"}}, "not_ordered"),
    ],
)
def test_fate_in_hg19(evidence: dict, fate: str) -> None:
    # Arrange
    ev = empty_evidence(**evidence)

    # Act
    result = lr.fate_in_hg19(("1", 5), ev)

    # Assert
    assert result == fate


def test_a_marker_both_selected_is_not_shown_as_selected_by_one() -> None:
    # Arrange: r997's fallback flank is at 9.2 Mb; the port has flanks at 9.7 Mb
    # and, as its own marker, at 9.2 Mb
    hg19 = selected("rs92", 9_200_000, "A", "3=1/1", 0.5)
    port = pl.concat(
        [
            selected("1:9200000:A:G", 9_200_000, "A", "3=1/1", 0.5),
            selected("1:9700000:A:G", 9_700_000, "A", "3=1/1", 0.5),
        ]
    )
    ev = empty_evidence(rs_at={("1", 9_700_000): "rs97", ("1", 9_200_000): "rs92"})

    # Act
    rows = lr.region_markers(1, "1", 10_000_000, 10_100_000, hg19, port, ev)

    # Assert
    by_pos = {r["pos38"]: r for r in rows}
    assert by_pos[9_200_000]["marker_hg19"] == "rs92"
    assert by_pos[9_200_000]["marker_grch38"] == "1:9200000:A:G"
    assert by_pos[9_200_000]["fate_in_hg19"] == "selected"
    assert by_pos[9_200_000]["fate_in_grch38"] == "selected"
    assert by_pos[9_700_000]["marker_hg19"] is None


def test_the_rs_name_of_a_site_is_the_id_of_the_vcf_row(tmp_path: Path) -> None:
    # Arrange: the VCF row at the first position has an ID that lifted.tsv does not have
    fam = make_family(tmp_path)
    pos = POSITIONS[0]
    vcf = fam / "famA.grch38.vcf"
    vcf.write_text(vcf.read_text().replace(f"rs{pos}", "rsFromVcf"))

    # Act
    ids = lr.read_vcf_ids(vcf)

    # Assert
    assert ids[("1", pos)] == "rsFromVcf"
    assert ids[("1", POSITIONS[1])] == f"rs{POSITIONS[1]}"


def test_shared_genotype_counts_are_distinct_by_position() -> None:
    # Arrange: one shared marker with equal genotypes listed twice, one that differs
    rows = [
        {
            "chrom": "1",
            "pos38": 100,
            "marker_hg19": "a",
            "marker_grch38": "b",
            "gt_hg19": "3=1/1",
            "gt_grch38": "3=1/1",
        },
        {
            "chrom": "1",
            "pos38": 100,
            "marker_hg19": "a",
            "marker_grch38": "b",
            "gt_hg19": "3=1/1",
            "gt_grch38": "3=1/1",
        },
        {
            "chrom": "1",
            "pos38": 200,
            "marker_hg19": "c",
            "marker_grch38": "d",
            "gt_hg19": "3=1/1",
            "gt_grch38": "3=2/2",
        },
        {
            "chrom": "1",
            "pos38": 300,
            "marker_hg19": "e",
            "marker_grch38": None,
            "gt_hg19": "3=1/1",
            "gt_grch38": None,
        },
    ]
    markers = pl.DataFrame(rows)

    # Act
    counts = lr.shared_genotype_counts(markers)

    # Assert
    assert counts == (2, 1)


def test_regions_of_equal_score_are_ranked_by_chromosome_and_start() -> None:
    # Arrange: equal differences and lengths on chromosome 2 and then chromosome 1
    points = pl.DataFrame(
        {
            "chrom": ["2", "1", "1"],
            "pos": [100_000, 100_000, 500_000],
            "lod_hg19": [0.0, 0.0, 0.0],
            "lod_grch38": [1.0, 1.0, 1.0],
        }
    )

    # Act
    regions = lr.find_regions(points, 0.5, GRID)

    # Assert
    assert regions["chrom"].to_list() == ["1", "1", "2"]
    assert regions["start"].to_list() == [50_000, 450_000, 50_000]


# Causes


def test_cause_marker_one_side_when_the_other_pipeline_has_no_such_pattern() -> None:
    # Arrange: r997 alone selected a heterozygous child
    rows = [
        shared(100, 0.1, 0.5, 0.5),
        row(
            pos38=200,
            marker_hg19="rs200",
            gt_hg19="3=1/2",
            fate_in_grch38="ordered_not_selected",
        ),
    ]

    # Act
    cause, detail = lr.classify_region(rows)

    # Assert
    assert cause == "marker_one_side"
    assert "rs200" in detail and "ordered_not_selected" in detail


def test_one_sided_marker_with_a_pattern_the_other_side_has_is_not_the_cause() -> None:
    # Arrange: both pipelines have a homozygous child at the shared marker
    rows = [
        shared(100, 0.1, 0.5, 0.5),
        row(pos38=200, marker_hg19="rs200", gt_hg19="3=2/2"),
    ]

    # Act
    cause, _ = lr.classify_region(rows)

    # Assert
    assert cause == "unexplained"


def one_sided(pos: int, pipeline: str, gt: str) -> dict:
    """A marker that only `pipeline` (hg19 or grch38) selected."""
    return row(pos38=pos, **{f"marker_{pipeline}": f"m{pos}", f"gt_{pipeline}": gt})


def test_each_pipeline_can_have_a_heterozygous_marker_that_the_other_lacks() -> None:
    # Arrange: both pipelines selected one heterozygous marker, at different places
    rows = [
        shared(100_000, 0.1, 0.5, 0.5),
        one_sided(400_000, "grch38", "3=1/2"),
        shared(700_000, 0.7, 0.5, 0.5),
        one_sided(1_000_000, "hg19", "3=1/2"),
        shared(1_300_000, 1.3, 0.5, 0.5),
    ]

    # Act
    cause, detail = lr.classify_region(rows)

    # Assert
    assert cause == "marker_one_side"
    assert "m400000" in detail
    assert "2 such markers, 1 of them only in r997" in detail


def test_a_one_sided_marker_next_to_the_same_pattern_is_not_the_cause() -> None:
    # Arrange: the port's heterozygous marker lies next to r997's heterozygous flank
    rows = [
        one_sided(100, "hg19", "3=1/2") | {"role": "left_flank"},
        one_sided(200, "grch38", "3=1/2"),
        shared(300, 0.3, 0.5, 0.5),
    ]

    # Act
    cause, _ = lr.classify_region(rows)

    # Assert
    assert cause == "unexplained"


def test_a_far_marker_with_the_same_pattern_does_not_count() -> None:
    # Arrange: r997's heterozygous marker is more than 500 kb from the port's
    rows = [
        one_sided(100_000, "hg19", "3=1/2") | {"role": "left_flank"},
        one_sided(900_000, "grch38", "3=1/2"),
        shared(1_000_000, 1.0, 0.5, 0.5),
    ]

    # Act
    cause, detail = lr.classify_region(rows)

    # Assert
    assert cause == "marker_one_side"
    assert "m900000" in detail


def test_a_missing_genotype_is_not_a_pattern() -> None:
    # Arrange: the shared marker has the call of member 3 but nothing for 4
    rows = [
        shared(100, 0.1, 0.5, 0.5, gt="3=1/1;4=1/1"),
        one_sided(200, "hg19", "3=1/1;4=0/0"),
    ]

    # Act
    cause, _ = lr.classify_region(rows)

    # Assert
    assert cause == "unexplained"


def test_a_pattern_missing_in_the_called_members_is_the_cause() -> None:
    # Arrange: member 4 is homozygous 2/2 in r997 and has no call next to it
    rows = [
        shared(100, 0.1, 0.5, 0.5, gt="3=1/1;4=0/0"),
        one_sided(200, "hg19", "3=1/1;4=2/2"),
    ]

    # Act
    cause, _ = lr.classify_region(rows)

    # Assert
    assert cause == "marker_one_side"


def test_a_one_sided_marker_without_a_call_is_never_a_cause() -> None:
    # Arrange
    rows = [shared(100, 0.1, 0.5, 0.5), one_sided(200, "hg19", "3=0/0")]

    # Act
    cause, _ = lr.classify_region(rows)

    # Assert
    assert cause == "unexplained"


def test_any_marker_within_500_kb_with_the_pattern_is_enough() -> None:
    # Arrange: the port's heterozygous marker has a homozygous one at 950 kb and a
    # heterozygous one at 800 kb in r997
    rows = [
        one_sided(800_000, "hg19", "3=1/2") | {"role": "left_flank"},
        shared(950_000, 0.95, 0.5, 0.5),
        one_sided(1_000_000, "grch38", "3=1/2"),
    ]

    # Act
    cause, _ = lr.classify_region(rows)

    # Assert
    assert cause == "unexplained"


def test_a_marker_with_no_marker_of_the_other_pipeline_near_is_a_gap() -> None:
    # Arrange: the other pipeline's nearest markers are 600 kb away on each side
    rows = [
        shared(400_000, 0.4, 0.5, 0.5) | {"role": "left_flank"},
        one_sided(1_000_000, "hg19", "3=1/1"),
        shared(1_600_000, 1.6, 0.5, 0.5) | {"role": "right_flank"},
    ]

    # Act
    cause, detail = lr.classify_region(rows)

    # Assert
    assert cause == "marker_gap"
    assert "m1000000" in detail and "1000000" in detail
    assert "(3=1/1)" in detail and "only by r997" in detail
    assert "selected" in detail


def test_one_side_wins_over_a_gap_in_the_same_region() -> None:
    # Arrange: a gap marker at 1.0 Mb and a one-sided marker at 3.0 Mb
    rows = [
        one_sided(1_000_000, "hg19", "3=1/1"),
        shared(3_000_000, 3.0, 0.5, 0.5),
        one_sided(3_100_000, "hg19", "3=1/2"),
    ]

    # Act
    cause, detail = lr.classify_region(rows)

    # Assert
    assert cause == "marker_one_side"
    assert "m3100000" in detail


def test_siblings_with_different_alleles_are_a_pattern_of_their_own() -> None:
    # Arrange: r997 alone selected a marker where the two siblings share no allele
    rows = [
        shared(100, 0.1, 0.5, 0.5, gt="3=1/1;4=1/1"),
        one_sided(200, "hg19", "3=1/1;4=2/2"),
        shared(300, 0.3, 0.5, 0.5, gt="3=2/2;4=2/2"),
    ]

    # Act
    cause, detail = lr.classify_region(rows)

    # Assert
    assert cause == "marker_one_side"
    assert "selected only by r997" in detail


def test_a_shared_marker_with_different_genotypes_is_named() -> None:
    # Arrange
    rows = [shared(100, 0.1, 0.5, 0.5)]
    rows[0]["gt_hg19"] = "3=1/2"

    # Act
    cause, detail = lr.classify_region(rows)

    # Assert
    assert cause == "unexplained"
    assert "1:100:A:G has different genotypes" in detail


def test_cause_frequency() -> None:
    # Arrange
    rows = [shared(100, 0.1, 0.5, 0.5), shared(200, 0.2, 0.9, 0.7)]

    # Act
    cause, detail = lr.classify_region(rows)

    # Assert
    assert cause == "frequency"
    assert "1:200:A:G" in detail


def test_cause_map() -> None:
    # Arrange
    rows = [shared(100, 0.1, 0.5, 0.5), shared(200, 0.2, 0.5, 0.5)]
    rows[1]["cm_grch38"] = 0.6

    # Act
    cause, _ = lr.classify_region(rows)

    # Assert
    assert cause == "map"


def test_cause_unexplained_when_everything_agrees() -> None:
    # Arrange
    rows = [shared(100, 0.1, 0.5, 0.52), shared(200, 0.2, 0.5, 0.5)]

    # Act
    cause, _ = lr.classify_region(rows)

    # Assert
    assert cause == "unexplained"


def test_flank_rows_do_not_decide_the_cause() -> None:
    # Arrange: the only differing frequency is in a flank
    rows = [
        shared(100, 0.1, 0.9, 0.1) | {"role": "left_flank"},
        shared(200, 0.2, 0.5, 0.5),
    ]

    # Act
    cause, _ = lr.classify_region(rows)

    # Assert
    assert cause == "unexplained"


# A whole synthetic family folder


def write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def write_merlin(
    folder: Path, stem: str, markers: list[tuple[str, float, str]]
) -> None:
    """MERLIN map, ped and freq files; the child (3) has the given genotype per marker."""
    prefix = folder / f"merlin_1_{stem}"
    write(
        prefix.with_suffix(".map"),
        "CHROMOSOME\tMARKER\tPOSITION\n"
        + "".join(f"1\t{m}\t{cm:.4f}\n" for m, cm, _ in markers),
    )
    write(
        prefix.with_suffix(".freq"),
        "".join(f"M {m}\nF 0.600 0.400\n" for m, _, _ in markers),
    )
    missing = "\t".join("0/0" for _ in markers)
    child = "\t".join(g for _, _, g in markers)
    write(
        prefix.with_suffix(".ped"),
        f"A\t1\t0\t0\t1\t{missing}\nA\t2\t0\t0\t2\t{missing}\nA\t3\t1\t2\t1\t{child}\n",
    )


def make_family(root: Path) -> Path:
    """Tiny family A on chromosome 1 in the formats the job writes."""
    fam = root / "famA"
    rs = {p: f"rs{p}" for p in POSITIONS}
    port_name = {p: f"1:{p}:A:G" for p in POSITIONS}
    lods = {p: -1.0 if 800_000 <= p <= 1_200_000 else 0.0 for p in POSITIONS}
    for name, label, lod in (
        ("lods_hg19.tsv", rs, {p: 0.0 for p in POSITIONS}),
        ("lods_grch38.tsv", port_name, lods),
    ):
        write(
            fam / name,
            "chrom\tcm\tmarker\tlod\n"
            + "".join(f"1\t{p / 1e6}\t{label[p]}\t{lod[p]}\n" for p in POSITIONS),
        )
    write(
        fam / "lifted.tsv",
        "rs\tchrom\tpos\tchrom38\tpos38\ta38\tb38\n"
        + "".join(f"{rs[p]}\t1\t{p - 5}\t1\t{p}\tA\tG\n" for p in POSITIONS),
    )
    write(
        fam / "famA.grch38.vcf",
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t3\n"
        + "".join(
            f"chr1\t{p}\t{rs[p]}\tA\tG\t.\tPASS\t.\tGT\t0/0\n" for p in POSITIONS
        ),
    )
    perl = fam / "perl"
    write(perl / "famA.ped", "A\t1\t0\t0\t1\t0\nA\t2\t0\t0\t2\t0\nA\t3\t1\t2\t1\t2\n")
    write(perl / "famA.ws", "0 0 1\n")
    write(perl / "calls.brlmm", "".join(f"{rs[p]}\t0\n" for p in POSITIONS))
    hg19 = [
        (rs[p], p / 1e6, "1/2" if p == HET_POSITION else "1/1") for p in HG19_SELECTED
    ]
    write_merlin(perl / "out_merlin", "famA", hg19)
    header = "Chr\tSNP\tChr(annot)\tAllele\tPos(cM)\tAllele freq\tHet\trs\tbppos\n"
    write(
        perl / "out_tables/orderedSNPs.txt",
        header
        + "".join(
            f"1\t{rs[p]}\t1\tA\t{p / 1e6}\t0.4\t0.48\t{rs[p]}\t{p}\t\n"
            for p in POSITIONS
        )
        + "-------------------------\n19\n-------------------------\n",
    )
    write(perl / "out_tables/MendelErrors.txt", "Chr\tcM\tbp\tSNP_rsID\n====\n====\n")
    port = fam / "port"
    write_merlin(
        port / "merlin",
        "famA",
        [(port_name[p], p / 1e6, "1/1") for p in PORT_SELECTED],
    )
    write(
        port / "orderedSNPs.txt",
        header
        + "".join(
            f"1\t{port_name[p]}\t1\tA\t{p / 1e6}\t0.4\t0.48\tNA\t{p}\t\n"
            for p in POSITIONS
        ),
    )
    write(port / "MendelErrors.txt", "Chr\tcM\tbp\tSNP_rsID\n====\n====\n")
    return fam


def test_main_runs_end_to_end_on_a_synthetic_family(tmp_path: Path) -> None:
    # Arrange
    fam = make_family(tmp_path)
    out = tmp_path / "out"

    # Act
    status = lr.main(
        [
            "--family-dir", str(fam), "--family", "A", "--out", str(out),
            "--grid", str(GRID), "--top", "5",
        ]
    )  # fmt: skip

    # Assert
    assert status == 0
    regions = pl.read_csv(out / "regions.tsv", separator="\t")
    assert regions.height == 1
    assert regions["start"].to_list() == [750_000]
    assert regions["end"].to_list() == [1_250_000]
    assert regions["cause"].to_list() == ["marker_one_side"]
    markers = pl.read_csv(
        out / "markers.tsv", separator="\t", schema_overrides={"chrom": pl.String}
    )
    assert markers["pos38"].to_list() == [
        300_000,
        900_000,
        1_000_000,
        1_100_000,
        1_700_000,
    ]
    assert markers["role"].to_list() == [
        "left_flank", "inside", "inside", "inside", "right_flank",
    ]  # fmt: skip
    het = markers.filter(pl.col("pos38") == HET_POSITION).row(0, named=True)
    assert het["marker_grch38"] is None
    assert het["fate_in_grch38"] == "ordered_not_selected"
    assert het["gt_hg19"] == "3=1/2"
    report = (out / "report.md").read_text()
    assert "marker_one_side: 1" in report and "Pearson" in report
    assert "floor of -2" in report


def test_selected_port_takes_the_alphabetically_first_allele_as_allele_1(
    tmp_path: Path,
) -> None:
    # Arrange: REF is T, so allele 1 (A) is the ALT allele C
    write_merlin(tmp_path, "famA", [("1:500:T:C", 0.5, "1/1")])

    # Act
    markers = lr.selected_port(tmp_path, "1")

    # Assert
    assert markers["pos38"].to_list() == [500]
    assert markers["allele1"].to_list() == ["C"]


def test_main_with_curves_that_agree_writes_no_regions(tmp_path: Path) -> None:
    # Arrange
    fam = make_family(tmp_path)
    lines = ["chrom\tcm\tmarker\tlod"] + [
        f"1\t{p / 1e6}\t1:{p}:A:G\t0.0" for p in POSITIONS
    ]
    (fam / "lods_grch38.tsv").write_text("\n".join(lines) + "\n")

    # Act
    status = lr.main(
        ["--family-dir", str(fam), "--family", "A", "--out", str(tmp_path / "o")]
        + ["--grid", str(GRID)]
    )

    # Assert
    assert status == 0
    assert pl.read_csv(tmp_path / "o" / "regions.tsv", separator="\t").height == 0
    assert (tmp_path / "o" / "markers.tsv").read_text().startswith("region\t")


def test_main_stops_when_the_lift_table_has_no_a38_column(tmp_path: Path) -> None:
    # Arrange
    fam = make_family(tmp_path)
    table = pl.read_csv(fam / "lifted.tsv", separator="\t", infer_schema=False)
    table.drop("a38").write_csv(fam / "lifted.tsv", separator="\t")

    # Act
    with pytest.raises(SystemExit) as stop:
        lr.main(
            ["--family-dir", str(fam), "--family", "A", "--out", str(tmp_path / "o")]
        )

    # Assert
    assert "no a38 column" in str(stop.value) and "MODE=all" in str(stop.value)


def test_describe_regions_limits_the_causes_to_top(tmp_path: Path) -> None:
    # Arrange
    fam = make_family(tmp_path)
    lifted = lr.read_lifted(fam / "lifted.tsv")
    regions = pl.DataFrame(
        {
            "chrom": ["1", "1"],
            "start": [750_000, 1_550_000],
            "end": [1_250_000, 1_650_000],
            "length": [500_000, 100_000],
            "mean_lod_hg19": [0.0, 0.0],
            "mean_lod_grch38": [-1.0, -1.0],
            "max_diff": [1.0, 1.0],
            "score": [5.0, 1.0],
        }
    )

    # Act
    every, _ = lr.classify_regions(regions, None, fam, "A", lifted)
    first, _ = lr.classify_regions(regions, 1, fam, "A", lifted)

    # Assert
    assert "not_examined" not in [r["cause"] for r in every]
    assert first[1]["cause"] == "not_examined"


# The real r997 files


@pytest.mark.oracle
def test_readers_on_real_r997_output() -> None:
    # Arrange
    run = oracle_run_dir("mps_famM")

    # Act
    markers = lr.read_merlin(run / "out_merlin", "22")
    ordered = lr.ordered_names(run / "out_tables" / "orderedSNPs.txt")
    mendel = lr.table_rows(run / "out_tables" / "MendelErrors.txt", 4)

    # Assert
    assert markers.height > 100
    assert markers["marker"][0].startswith("rs")
    assert all(0 <= f <= 1.001 for f in markers["freq1"])
    first = markers["gt"][0].split(";")
    assert [item.split("=")[0] for item in first] == ["M-3", "M-4"]
    assert set(markers["marker"]) <= ordered
    assert [r[3] for r in mendel] == ["rs2238867"]
    assert lr.pattern(markers["gt"][0]).count("=") == 2


# The lift of scripts/lod_check.py


def test_lift_without_a_chain_keeps_every_position() -> None:
    # Arrange
    markers = pl.DataFrame({"chrom": ["1", "22"], "pos": [1000, 2000]})

    # Act
    lifted = lod_check.lift(markers, None)

    # Assert
    assert lifted["chrom38"].to_list() == ["1", "22"]
    assert lifted["pos38"].to_list() == [1000, 2000]
    assert lifted["chain_strand"].to_list() == ["+", "+"]


def write_annotation(path: Path, lines: list[str]) -> Path:
    path.write_text("\n".join(lines) + "\n")
    return path


@pytest.mark.parametrize("gzipped", [False, True])
def test_annotation_build_reads_the_build_line(tmp_path: Path, gzipped: bool) -> None:
    # Arrange
    lines = ["##format=2", "##build=GRCh38", "#chrom\tpos"]
    path = write_annotation(tmp_path / "a.tsv", lines)
    if gzipped:
        gz = tmp_path / "a.tsv.gz"
        gz.write_bytes(gzip.compress(path.read_bytes()))
        path = gz

    # Act
    build = lod_check.annotation_build(path)

    # Assert
    assert build == "GRCh38"


def test_annotation_build_is_none_without_a_build_line(tmp_path: Path) -> None:
    # Arrange
    path = write_annotation(tmp_path / "a.tsv", ["##format=2", "#chrom\tpos"])

    # Act
    build = lod_check.annotation_build(path)

    # Assert
    assert build is None


def test_a_grch38_annotation_without_a_chain_stops() -> None:
    # Arrange, Act
    with pytest.raises(SystemExit) as stop:
        lod_check.check_build_matches_chain("GRCh38", None)

    # Assert
    assert "give --chain" in str(stop.value)


def test_a_grch37_annotation_with_a_chain_stops() -> None:
    # Arrange, Act
    with pytest.raises(SystemExit) as stop:
        lod_check.check_build_matches_chain("GRCh37", Path("hg19ToHg38.chain"))

    # Assert
    assert "drop --chain" in str(stop.value)


def test_a_missing_build_without_a_chain_stops() -> None:
    # Arrange, Act
    with pytest.raises(SystemExit) as stop:
        lod_check.check_build_matches_chain(None, None)

    # Assert
    assert "not known" in str(stop.value) and "--chain" in str(stop.value)


@pytest.mark.parametrize(
    ("build", "chain"),
    [("GRCh38", True), ("GRCh37", False), (None, True)],
)
def test_matching_builds_and_a_missing_build_with_a_chain_do_not_stop(
    build: str | None, chain: bool
) -> None:
    # Arrange
    path = Path("hg19ToHg38.chain") if chain else None

    # Act
    lod_check.check_build_matches_chain(build, path)

    # Assert: no stop


@pytest.mark.parametrize(
    ("text", "build"),
    [
        ("hg38", "GRCh38"),
        ("GRCh38.p14", "GRCh38"),
        ("hg19", "GRCh37"),
        ("b37", "GRCh37"),
        ("GRCH37", "GRCh37"),
        ("T2T-CHM13", None),
    ],
)
def test_canonical_build_knows_the_aliases(text: str, build: str | None) -> None:
    # Arrange, Act
    result = lod_check.canonical_build(text)

    # Assert
    assert result == build


def test_annotation_build_turns_an_alias_to_the_build(tmp_path: Path) -> None:
    # Arrange
    path = write_annotation(tmp_path / "a.tsv", ["##build=hg38", "#chrom\tpos"])

    # Act
    build = lod_check.annotation_build(path)

    # Assert
    assert build == "GRCh38"


def test_read_lods_turns_minus_infinity_text_to_minus_inf(tmp_path: Path) -> None:
    # Arrange
    table = tmp_path / "t.tbl"
    table.write_text(
        "CHR\tPOS\tLABEL\tLOD\n1\t0.1\tm1\t-INFINITY\n1\t0.2\tm2\t-INF\n1\t0.3\tm3\t1.5\n"
    )

    # Act
    lods = lod_check.read_lods(table)

    # Assert
    assert lods["lod"].to_list() == [float("-inf"), float("-inf"), 1.5]
