"""Tests for scripts/lod_regions.py: where two LOD curves differ and why."""

from pathlib import Path

import lod_regions as lr
import numpy as np
import polars as pl
import pytest
from oracle_support import RUNS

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


def test_agreement_gives_share_and_correlation() -> None:
    # Arrange
    points = pl.DataFrame(
        {
            "chrom": "1",
            "pos": [1, 2, 3, 4],
            "lod_hg19": [0.0, 1.0, 2.0, 3.0],
            "lod_grch38": [0.0, 1.0, 2.0, 0.0],
        }
    )

    # Act
    share, corr = lr.agreement(points, 0.5)

    # Assert
    assert share == 0.25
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


def test_find_regions_joins_adjacent_points_and_ranks_by_size() -> None:
    # Arrange: points 2 and 3 differ by 1.0, point 6 by 3.0, and 4 and 5 are close
    points = pl.DataFrame(
        {
            "chrom": "1",
            "pos": [i * GRID for i in range(1, 8)],
            "lod_hg19": [0.0] * 7,
            "lod_grch38": [0.0, 1.0, -1.0, 0.0, 0.2, 3.0, 0.0],
        }
    )

    # Act
    regions = lr.find_regions(points, 0.5, GRID)

    # Assert
    assert regions["start"].to_list() == [550_000, 150_000]
    assert regions["end"].to_list() == [650_000, 350_000]
    assert regions["length"].to_list() == [100_000, 200_000]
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


def test_pick_markers_adds_the_nearest_marker_on_each_side() -> None:
    # Arrange
    selected = pl.DataFrame({"pos38": [10, 20, 30, 40, 50]})

    # Act
    picked = lr.pick_markers(selected, 25, 45)

    # Assert
    assert picked["pos38"].to_list() == [20, 30, 40, 50]
    assert picked["role"].to_list() == [
        "left_flank",
        "inside",
        "inside",
        "right_flank",
    ]


def test_genotype_helpers() -> None:
    assert lr.canonical_gt("2/1") == "1/2"
    assert lr.flip_gt("3=1/1;4=2/1;5=0/0") == "3=2/2;4=1/2;5=0/0"
    assert lr.pattern("3=1/1;4=2/2") == lr.pattern("3=2/2;4=1/1")
    assert lr.pattern("3=1/1;4=2/2") != lr.pattern("3=1/1;4=1/1")


def marker_frame(**columns: list) -> pl.DataFrame:
    return pl.DataFrame(columns)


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


def test_region_markers_match_by_position_and_put_hg19_in_the_ports_allele_order() -> (
    None
):
    # Arrange: r997's allele 1 is G, the port's is A, so the genotype is flipped
    hg19 = selected("rs5", 500, "G", "3=1/1", 0.8)
    port = selected("1:500:A:G", 500, "A", "3=2/2", 0.2)
    ev = empty_evidence()

    # Act
    rows = lr.region_markers(1, "1", 400, 600, hg19, port, ev)

    # Assert
    assert len(rows) == 1
    assert rows[0]["gt_hg19"] == rows[0]["gt_grch38"] == "3=2/2"
    assert rows[0]["freq1_hg19"] == pytest.approx(0.2)
    assert rows[0]["fate_in_hg19"] == rows[0]["fate_in_grch38"] == "selected"


@pytest.mark.parametrize(
    ("site", "evidence", "fate"),
    [
        (("1", 5), {}, "not_lifted"),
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
        ({}, "no_hg19_marker"),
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
        shared(100, 0.1, 0.5, 0.5),
        one_sided(200, "grch38", "3=1/2"),
        shared(300, 0.3, 0.5, 0.5),
        one_sided(400, "hg19", "3=1/2"),
        shared(500, 0.5, 0.5, 0.5),
    ]

    # Act
    cause, detail = lr.classify_region(rows)

    # Assert
    assert cause == "marker_one_side"
    assert "m200" in detail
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
        shared(100, 0.1, 0.5, 0.5) | {"role": "left_flank"},
        shared(200, 0.2, 0.9, 0.1),
    ]
    rows[1]["freq1_grch38"] = 0.9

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


# The real r997 files


def test_readers_on_real_r997_output() -> None:
    # Arrange
    run = RUNS / "mps_famM"
    if not (run / "out_merlin").is_dir():
        pytest.skip("no cached r997 run of mps_famM")

    # Act
    markers = lr.read_merlin(run / "out_merlin", "22")
    ordered = lr.ordered_sites(run / "out_tables" / "orderedSNPs.txt", True)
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
