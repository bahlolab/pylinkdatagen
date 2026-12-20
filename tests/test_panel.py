"""Tests for dropping annotation sites that conflict with the full panel."""

import gzip
from pathlib import Path

import polars as pl
import pytest
from typer.testing import CliRunner

from pylinkdatagen.cli import app
from pylinkdatagen.resources.build import build_annotation
from pylinkdatagen.resources.panel import (
    RECORD_SCHEMA,
    allele_frequency,
    allele_length,
    panel_exclusions,
    read_panel_records,
    same_position_conflicts,
    spanning_conflicts,
)

PANEL = Path(__file__).parent / "data" / "panel_conflicts.vcf"

SITE_ROWS = [
    (100, "A", "G"),  # alone: kept
    (200, "C", "T"),  # rare C>A at the same position: same_pos_snv
    (300, "G", "T"),  # G>GA at the same position: same_pos_other
    (400, "A", "G"),  # inside a deletion with AF 0.2: dropped
    (500, "A", "G"),  # inside the same deletion with AF 0.001: kept
    (600, "C", "T"),  # inside a <DEL> with AF 0.05: dropped
    (800, "G", "A"),  # inside a <DUP>: kept
    (900, "T", "C"),  # end of the <DUP>, beside an insertion: kept
    (954, "G", "A"),  # one base past TACG>T at 950: kept
]


@pytest.fixture
def records() -> pl.DataFrame:
    return read_panel_records([PANEL])


def sites_frame() -> pl.DataFrame:
    pos, ref, alt = zip(*SITE_ROWS, strict=True)
    n = len(pos)
    return pl.DataFrame(
        {
            "chrom": ["chr1"] * n,
            "pos": list(pos),
            "id": ["."] * n,
            "ref": list(ref),
            "alt": list(alt),
            "ALL": [0.3] * n,
        }
    )


def bare_sites() -> pl.DataFrame:
    return sites_frame().with_columns(pl.lit("1").alias("chrom"))


def test_read_panel_records_gives_one_row_per_record(records: pl.DataFrame) -> None:
    # Act
    deletion = records.filter(pl.col("pos") == 550).row(0, named=True)

    # Assert
    assert records.height == 17
    assert records["chrom"].unique().to_list() == ["1"]
    assert deletion == {
        "chrom": "1",
        "pos": 550,
        "ref": "G",
        "alt": "<DEL>",
        "svtype": "DEL",
        "end": 700,
        "af": pytest.approx(0.05),
        "svlen": None,
    }


def test_read_panel_records_rejects_a_fractional_end(tmp_path: Path) -> None:
    # Arrange
    vcf = tmp_path / "float_end.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=1>\n"
        '##INFO=<ID=END,Number=1,Type=Float,Description="End">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t5\t.\tA\t<DEL>\t.\t.\tEND=10.5\n"
    )

    # Act and assert
    with pytest.raises(TypeError):
        read_panel_records([vcf])


PHASE3_STYLE = """\
##fileformat=VCFv4.2
##contig=<ID=22>
##INFO=<ID=AF,Number=A,Type=Float,Description="ALT allele frequency">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Structural variant type">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">
##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="SV length">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
22\t100\t.\tA\t<CN0>\t.\tPASS\tSVTYPE=DEL;END=200;AF=0.05
22\t300\t.\tC\t<CN0>,<CN2>\t.\tPASS\tSVTYPE=CNV;END=400;AF=0.02,0.3
22\t500\t.\tG\t<CN2>\t.\tPASS\tSVTYPE=DUP;END=600;AF=0.3
22\t700\t.\tT\t<DEL>\t.\tPASS\tSVLEN=-100;AF=0.05
22\t900\t.\tA\t<INS:ME:ALU>\t.\tPASS\tSVTYPE=ALU;SVLEN=280;AF=0.3
22\t1100\t.\tG\t<CN2>,<CN0>\t.\tPASS\tSVTYPE=CNV;SVLEN=100;AF=0.3,0.3
"""
"""Structural variants as 1000 Genomes phase 3 writes them: deletions as `<CN0>`,
copy-number records with several alleles, an END-less deletion with SVLEN, and a
copy-number record whose one SVLEN cannot say which ALT it belongs to."""


def phase3_records(tmp_path: Path) -> pl.DataFrame:
    vcf = tmp_path / "phase3.vcf"
    vcf.write_text(PHASE3_STYLE)
    return read_panel_records([vcf])


def test_read_panel_records_keeps_end_as_written(tmp_path: Path) -> None:
    # Act
    records = phase3_records(tmp_path)

    # Assert
    ends = dict(zip(records["pos"], records["end"], strict=True))
    assert ends[100] == 200
    assert ends[700] is None
    assert ends[900] is None  # an insertion gets no end from its SVLEN


def test_read_panel_records_gives_each_alt_its_svlen(tmp_path: Path) -> None:
    # Act
    records = phase3_records(tmp_path)

    # Assert
    lengths = records.select("pos", "alt", "svlen").rows()
    assert (700, "<DEL>", 100) in lengths
    assert (900, "<INS:ME:ALU>", 280) in lengths


def test_read_panel_records_ignores_a_scalar_svlen_on_several_alts(
    tmp_path: Path,
) -> None:
    # Act
    records = phase3_records(tmp_path)

    # Assert
    assert records.filter(pl.col("pos") == 1100)["svlen"].to_list() == [None, None]


def test_read_panel_records_accepts_an_unparseable_svlen(
    tmp_path: Path,
) -> None:
    # Arrange
    vcf = tmp_path / "string_svlen.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=1>\n"
        '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n'
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">\n'
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
        '##INFO=<ID=SVLEN,Number=1,Type=String,Description="Length">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t5\t.\tA\t<DEL>\t.\t.\tSVTYPE=DEL;END=50;SVLEN=NA;AF=0.2\n"
    )

    # Act
    records = read_panel_records([vcf])

    # Assert
    assert records["end"].to_list() == [50]
    assert records["svlen"].to_list() == [None]


# <CN0> DEL, the <CN0> allele of a CNV, and a <DEL> with only SVLEN; then a gap,
# a site inside a <CN2>, one inside an insertion's SVLEN, and one after a CNV whose
# single SVLEN is not used.
PHASE3_COVERED = [150, 350, 750]
PHASE3_OUTSIDE = [250, 550, 950, 1150]


def phase3_sites() -> pl.DataFrame:
    positions = PHASE3_COVERED + PHASE3_OUTSIDE
    return pl.DataFrame({"chrom": ["22"] * len(positions), "pos": positions})


def test_spanning_conflicts_with_phase3_deletions_follow_cn0_alleles(
    tmp_path: Path,
) -> None:
    # Arrange: without the SVLEN-only deletion at 700.
    records = phase3_records(tmp_path).filter(pl.col("pos") != 700)

    # Act
    conflicts = spanning_conflicts(
        phase3_sites(), records, min_af=0.01, phase3_deletions=True
    )

    # Assert
    assert set(conflicts["pos"]) == {150, 350}


def test_spanning_conflicts_with_phase3_deletions_end_at_svlen_without_end(
    tmp_path: Path,
) -> None:
    # Arrange: only the records without END (and 1100's scalar SVLEN is unused).
    records = phase3_records(tmp_path).filter(pl.col("end").is_null())

    # Act
    conflicts = spanning_conflicts(
        phase3_sites(), records, min_af=0.01, phase3_deletions=True
    )

    # Assert
    assert set(conflicts["pos"]) == {750}


def test_spanning_conflicts_with_phase3_deletions_cover_only_deletions(
    tmp_path: Path,
) -> None:
    # Arrange
    records = phase3_records(tmp_path)

    # Act
    conflicts = spanning_conflicts(
        phase3_sites(), records, min_af=0.01, phase3_deletions=True
    )

    # Assert
    assert set(conflicts["pos"]) == set(PHASE3_COVERED)


def test_spanning_conflicts_by_default_follow_only_svtype_del_with_end(
    tmp_path: Path,
) -> None:
    # Arrange
    records = phase3_records(tmp_path)

    # Act
    conflicts = spanning_conflicts(phase3_sites(), records, min_af=0.01)

    # Assert
    assert conflicts["pos"].to_list() == [150]


def test_annot_build_rejects_phase3_deletions_without_a_panel(
    tmp_path: Path,
) -> None:
    # Arrange
    sites = tmp_path / "sites.tsv"
    sites_frame().write_csv(sites, separator="\t")
    gmap = tmp_path / "map.txt"
    gmap.write_text(
        "chr position COMBINED_rate(cM/Mb) Genetic_Map(cM)\n1 0 1 0\n1 1000 1 1\n"
    )
    out = tmp_path / "annot.tsv.gz"
    args = ["annot", "build", str(sites), "--map", str(gmap), "--out", str(out)]

    # Act
    result = CliRunner().invoke(app, [*args, "--phase3-deletions"])

    # Assert
    assert result.exit_code != 0
    assert "--panel-vcf" in result.output
    assert "--phase3-deletions" in result.output
    assert not out.exists()


def test_allele_frequency_picks_the_alt_from_a_tuple() -> None:
    # Act
    values = [allele_frequency((0.1, 0.2), 1), allele_frequency(0.5, 0)]

    # Assert
    assert values == [pytest.approx(0.2), 0.5]
    assert allele_frequency(None, 0) is None


def test_same_position_conflicts_flag_other_records_at_any_af(
    records: pl.DataFrame,
) -> None:
    # Act
    conflicts = same_position_conflicts(bare_sites(), records)

    # Assert
    assert sorted(conflicts.select("pos", "cause").rows()) == [
        (200, "same_pos_snv"),
        (300, "same_pos_other"),
    ]


def test_spanning_conflicts_respect_the_af_floor_and_svtype(
    records: pl.DataFrame,
) -> None:
    # Act
    conflicts = spanning_conflicts(bare_sites(), records, min_af=0.01)

    # Assert
    assert sorted(conflicts["pos"].to_list()) == [400, 600]
    assert set(conflicts["cause"]) == {"inside_deletion"}


def test_spanning_conflicts_with_zero_floor_include_rare_deletions(
    records: pl.DataFrame,
) -> None:
    # Act
    conflicts = spanning_conflicts(bare_sites(), records, min_af=0.0)

    # Assert
    assert sorted(conflicts["pos"].to_list()) == [400, 500, 600]


def test_spanning_conflicts_stay_on_their_own_chromosome() -> None:
    # Arrange
    records = pl.DataFrame(
        [
            ("1", 100, "A", "<DEL>", "DEL", 10_000, 0.5, None),
            ("3", 1000, "C", "<DEL>", "DEL", 5000, 0.5, None),
            ("3", 1200, "G", "<DEL>", "DEL", 1300, 0.5, None),
        ],
        schema=RECORD_SCHEMA,
        orient="row",
    )
    sites = pl.DataFrame(
        {"chrom": ["1", "2", "3", "3", "3"], "pos": [500, 500, 500, 3000, 6000]}
    )

    # Act
    conflicts = spanning_conflicts(sites, records, min_af=0.01)

    # Assert
    assert sorted(conflicts.select("chrom", "pos").rows()) == [("1", 500), ("3", 3000)]


def test_panel_exclusions_accept_prefixed_chromosomes(records: pl.DataFrame) -> None:
    # Act
    exclusions = panel_exclusions(sites_frame(), records, min_af=0.01)

    # Assert
    assert exclusions.rows() == [
        ("1", 200, "same_pos_snv"),
        ("1", 300, "same_pos_other"),
        ("1", 400, "inside_deletion"),
        ("1", 600, "inside_deletion"),
    ]


def test_build_annotation_drops_exclusions_and_duplicate_positions(
    records: pl.DataFrame,
) -> None:
    # Arrange
    duplicate = pl.DataFrame(
        {
            "chrom": ["chr1"],
            "pos": [954],
            "id": ["."],
            "ref": ["G"],
            "alt": ["C"],
            "ALL": [0.2],
        }
    )
    sites = pl.concat([sites_frame(), duplicate])
    genetic_map = pl.DataFrame(
        {"chrom": ["1", "1"], "pos": [0, 1000], "cm": [0.0, 1.0]}
    )
    exclusions = panel_exclusions(sites, records, min_af=0.01)

    # Act
    annotation = build_annotation(sites, genetic_map, exclusions=exclusions)

    # Assert
    assert annotation["pos"].to_list() == [100, 500, 800, 900]


def test_annot_build_with_panel_vcf_drops_markers_and_records_the_rule(
    tmp_path: Path,
) -> None:
    # Arrange
    sites = tmp_path / "sites.tsv"
    sites_frame().write_csv(sites, separator="\t")
    gmap = tmp_path / "map.txt"
    gmap.write_text(
        "chr position COMBINED_rate(cM/Mb) Genetic_Map(cM)\n1 0 1 0\n1 1000 1 1\n"
    )
    out = tmp_path / "annot.tsv.gz"
    args = ["annot", "build", str(sites), "--map", str(gmap), "--out", str(out)]

    # Act
    plain = CliRunner().invoke(app, args)
    with_panel = CliRunner().invoke(app, [*args, "--panel-vcf", str(PANEL)])

    # Assert
    assert plain.exit_code == 0, plain.output
    assert with_panel.exit_code == 0, with_panel.output
    assert "Wrote 9 markers" in plain.output
    assert "Wrote 5 markers" in with_panel.output
    assert "inside_deletion: 2 positions" in with_panel.output
    with gzip.open(out, "rt") as handle:
        header = [line for line in handle if line.startswith("##panel")]
    assert header == [
        "##panel=1000G_30x_biallelic_snv_maf0.05\n",
        "##panel_filter=conflicts_removed; min_span_af=0.01\n",
    ]


def test_annot_build_reports_panel_conflicts_before_a_map_failure(
    tmp_path: Path,
) -> None:
    # Arrange: the map has no chromosome 1, so the build fails after the panel scan.
    sites = tmp_path / "sites.tsv"
    sites_frame().write_csv(sites, separator="\t")
    gmap = tmp_path / "map.txt"
    gmap.write_text(
        "chr position COMBINED_rate(cM/Mb) Genetic_Map(cM)\n2 0 1 0\n2 1000 1 1\n"
    )
    out = tmp_path / "annot.tsv.gz"
    args = ["annot", "build", str(sites), "--map", str(gmap), "--out", str(out)]

    # Act
    result = CliRunner().invoke(app, [*args, "--panel-vcf", str(PANEL)])

    # Assert
    assert result.exit_code != 0
    assert "Panel conflicts, total:" in result.output
    assert not out.exists()


def test_annot_build_with_phase3_deletions_records_it_in_the_header(
    tmp_path: Path,
) -> None:
    # Arrange
    sites = tmp_path / "sites.tsv"
    sites_frame().write_csv(sites, separator="\t")
    gmap = tmp_path / "map.txt"
    gmap.write_text(
        "chr position COMBINED_rate(cM/Mb) Genetic_Map(cM)\n1 0 1 0\n1 1000 1 1\n"
    )
    out = tmp_path / "annot.tsv.gz"
    args = ["annot", "build", str(sites), "--map", str(gmap), "--out", str(out)]

    # Act
    result = CliRunner().invoke(
        app, [*args, "--panel-vcf", str(PANEL), "--phase3-deletions"]
    )

    # Assert
    assert result.exit_code == 0, result.output
    with gzip.open(out, "rt") as handle:
        header = [line for line in handle if line.startswith("##panel_filter")]
    assert header == [
        "##panel_filter=conflicts_removed; min_span_af=0.01; phase3_deletions\n"
    ]


@pytest.mark.parametrize(
    ("value", "index", "alts", "expected"),
    [
        (-300, 0, ["<DEL>"], 300),
        (300.0, 0, ["<DEL>"], 300),
        ((-300, -50), 1, ["<DEL>", "<DEL:ME>"], 50),
        (300, 0, ["<DEL>", "<INS>"], None),
        (-300, 1, ["T", "<DEL>"], 300),
        (-300, 0, ["T", "<DEL>"], None),
        (1.5, 0, ["<DEL>"], None),
        (float("inf"), 0, ["<DEL>"], None),
        (float("nan"), 0, ["<DEL>"], None),
        ((-300,), 1, ["<DEL>", "<DEL>"], None),
        (None, 0, ["<DEL>"], None),
    ],
)
def test_allele_length_accepts_only_whole_finite_lengths(
    value: object, index: int, alts: list[str], expected: int | None
) -> None:
    # Arrange: the parameters hold the INFO value as cyvcf2 returns it.

    # Act
    length = allele_length(value, index, alts)

    # Assert
    assert length == expected


def deletion_records(rows: list[tuple]) -> pl.DataFrame:
    """Panel records of chromosome 22 from (pos, alt, svtype, end, svlen) rows."""
    return pl.DataFrame(
        {
            "chrom": ["22"] * len(rows),
            "pos": [r[0] for r in rows],
            "ref": ["A"] * len(rows),
            "alt": [r[1] for r in rows],
            "svtype": [r[2] for r in rows],
            "end": [r[3] for r in rows],
            "af": [0.2] * len(rows),
            "svlen": [r[4] for r in rows],
        },
        schema=RECORD_SCHEMA,
    )


def sites_at(positions: list[int]) -> pl.DataFrame:
    return pl.DataFrame({"chrom": ["22"] * len(positions), "pos": positions})


def test_spanning_conflicts_by_default_end_a_del_without_end_at_svlen() -> None:
    # Arrange: a <DEL> with SVLEN only, a <CN0> with SVLEN only, an <INS> with SVLEN.
    records = deletion_records(
        [
            (100, "<DEL>", "DEL", None, 50),
            (300, "<CN0>", "DEL", None, 50),
            (500, "<INS>", "INS", None, 50),
        ]
    )

    # Act
    conflicts = spanning_conflicts(
        records=records, sites=sites_at([120, 150, 151, 320, 520]), min_af=0.01
    )

    # Assert
    assert conflicts["pos"].to_list() == [120, 150]


def test_spanning_conflicts_by_default_let_end_win_over_svlen() -> None:
    # Arrange
    records = deletion_records([(100, "<DEL>", "DEL", 120, 500)])

    # Act
    conflicts = spanning_conflicts(sites_at([110, 120, 121, 300]), records, 0.01)

    # Assert
    assert conflicts["pos"].to_list() == [110, 120]
