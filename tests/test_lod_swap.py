"""Tests for scripts/lod_swap.py: swap the map or CEU frequencies between annotations."""

import gzip
from pathlib import Path

import lod_swap as ls
import polars as pl
import pytest

ANNOT_COLUMNS = [
    "#chrom", "pos", "id", "rsid", "ref", "alt", "allele_a", "allele_b",
    "cm", "cm_male", "cm_female", "CEU",
]  # fmt: skip
HEADER = ["##tool=test\n", "##build=GRCh37\n"]
HAPMAP_COLUMNS = [
    "Chrom", "physical_position_build37", "rs_name", "Strand", "TOPBOT",
    "deCODE_genetic_map_position", "A", "B", "allele_frequencies_CEU",
]  # fmt: skip
N = 12


def hapmap_row(
    pos: int, cm: str, a: str, b: str, ceu: str, chrom: str = "chr1"
) -> list[str]:
    return [chrom, str(pos), f"rs{pos}", "+", "TOP", cm, a, b, ceu]


def annot_row(
    pos: int, ref: str, alt: str, b: str, ceu: str, chrom: str = "1"
) -> list[str]:
    a = alt if b == ref else ref
    return [
        chrom,
        str(pos),
        f"m{chrom}_{pos}",
        f"rs{pos}",
        ref,
        alt,
        a,
        b,
        "99",
        "98",
        "97",
        ceu,
    ]


def write_tsv(
    path: Path, header: list[str], columns: list[str], rows: list[list[str]]
) -> Path:
    lines = [*header, "\t".join(columns) + "\n", *("\t".join(r) + "\n" for r in rows)]
    text = "".join(lines)
    if path.suffix == ".gz":
        with gzip.open(path, "wt") as handle:
            handle.write(text)
    else:
        path.write_text(text)
    return path


def base_hapmap() -> list[list[str]]:
    """Twelve HapMap points on chromosome 1 at 1000 bp steps, cM 0.5 per step, A/G."""
    return [
        hapmap_row(1000 * i, f"{0.5 * i}", "A", "G", f"{i / (N + 1):.4f}")
        for i in range(1, N + 1)
    ]


def base_annot() -> list[list[str]]:
    """Annotation rows at the same positions; allele B is G, CEU is the frequency of G."""
    return [
        annot_row(1000 * i, "A", "G", "G", f"{1 - i / (N + 1):.4f}")
        for i in range(1, N + 1)
    ]


def run_annot(tmp_path: Path, hapmap: list[list[str]], annot: list[list[str]]) -> dict:
    hm = write_tsv(tmp_path / "hm.txt", [], HAPMAP_COLUMNS, hapmap)
    an = write_tsv(tmp_path / "annot.tsv.gz", HEADER, ANNOT_COLUMNS, annot)
    out = tmp_path / "out"
    code = ls.main(
        ["annot", "--annot", str(an), "--hapmap", str(hm), "--out-dir", str(out)]
    )
    assert code == 0
    return {
        name: pl.read_csv(
            out / f"{name}.tsv.gz",
            separator="\t",
            comment_prefix="##",
            infer_schema=False,
        )
        for name in ("control", "map", "freq", "mapfreq")
    }


def test_rows_outside_hapmap_and_non_autosomes_dropped_in_file_order(
    tmp_path: Path,
) -> None:
    # Arrange
    hapmap = base_hapmap() + [hapmap_row(5000, "1", "A", "G", "0.5", chrom="chrX")]
    annot = base_annot()[::-1] + [
        annot_row(500, "A", "G", "G", "0.5"),
        annot_row(5000, "A", "G", "G", "0.5", chrom="X"),
    ]

    # Act
    out = run_annot(tmp_path, hapmap, annot)

    # Assert
    expected = [str(1000 * i) for i in range(N, 0, -1)]
    for frame in out.values():
        assert frame["pos"].to_list() == expected
        assert frame.columns == ANNOT_COLUMNS


def test_cm_interpolated_and_exact_and_missing_point_unused(tmp_path: Path) -> None:
    # Arrange
    hapmap = base_hapmap()
    hapmap[2][5] = "NA"  # position 3000 has no cM
    hapmap[3][5] = "4.0"  # position 4000 is not on the 0.5 line

    # Act
    out = run_annot(tmp_path, hapmap, base_annot())["map"]

    # Assert
    cm = dict(zip(out["pos"].to_list(), out["cm"].to_list(), strict=True))
    assert float(cm["4000"]) == pytest.approx(4.0)
    assert float(cm["3000"]) == pytest.approx((1.0 + 4.0) / 2)
    for column in ("cm", "cm_male", "cm_female"):
        assert out[column].to_list() == out["cm"].to_list()


def test_map_columns_only_those_the_annotation_has(tmp_path: Path) -> None:
    # Arrange
    series = pl.Series("cm", ["1.5"])
    rows = pl.DataFrame({"cm": ["9"], "CEU": ["0.1"]})
    ceu = pl.Series("CEU", ["0.2"])

    # Act
    variants = ls.build_variants(rows, series, ceu)

    # Assert
    assert variants["map"].columns == ["cm", "CEU"]
    assert variants["map"]["cm"].to_list() == ["1.5"]
    assert variants["freq"]["CEU"].to_list() == ["0.2"]
    assert variants["control"].equals(rows)


def test_frequency_turned_for_allele_b(tmp_path: Path) -> None:
    # Arrange: HapMap frequency 0.25 is of A. Row 1000 has B = G (HapMap B), row 2000 has B = A.
    hapmap = base_hapmap()
    hapmap[0][8] = "0.25"
    hapmap[1][8] = "0.25"
    annot = base_annot()
    annot[1] = annot_row(2000, "A", "G", "A", "0.4")

    # Act
    out = run_annot(tmp_path, hapmap, annot)["freq"]

    # Assert
    freq = dict(zip(out["pos"].to_list(), out["CEU"].to_list(), strict=True))
    assert float(freq["1000"]) == pytest.approx(0.75)
    assert float(freq["2000"]) == pytest.approx(0.25)


def test_alleles_matched_in_either_order(tmp_path: Path) -> None:
    # Arrange: the annotation has REF G and ALT A, HapMap has A and B = G.
    hapmap = base_hapmap()
    hapmap[0][8] = "0.25"
    annot = base_annot()
    annot[0] = annot_row(1000, "G", "A", "G", "0.4")

    # Act
    out = run_annot(tmp_path, hapmap, annot)["freq"]

    # Assert
    assert float(out["CEU"][0]) == pytest.approx(0.75)


def test_frequency_rounded_to_six_decimals(tmp_path: Path) -> None:
    # Arrange
    hapmap = base_hapmap()
    hapmap[0][8] = "0.1234567"

    # Act
    out = run_annot(tmp_path, hapmap, base_annot())["freq"]

    # Assert
    assert out["CEU"][0] == "0.876543"


def test_missing_hapmap_frequency_gives_na_at_matched_row(tmp_path: Path) -> None:
    # Arrange
    hapmap = base_hapmap()
    hapmap[4][8] = "NA"

    # Act
    out = run_annot(tmp_path, hapmap, base_annot())["freq"]

    # Assert
    assert out["CEU"][4] == "NA"
    assert "NA" not in out["CEU"].to_list()[:4]


def test_row_with_other_alleles_keeps_its_own_frequency(tmp_path: Path) -> None:
    # Arrange
    annot = base_annot()
    annot[5] = annot_row(6000, "C", "T", "T", "0.321")

    # Act
    out = run_annot(tmp_path, base_hapmap(), annot)

    # Assert
    assert out["freq"]["CEU"][5] == "0.321"
    assert out["mapfreq"]["CEU"][5] == "0.321"
    assert out["control"]["CEU"][5] == "0.321"


def test_control_unchanged_and_mapfreq_has_both(tmp_path: Path) -> None:
    # Arrange
    annot = base_annot()

    # Act
    out = run_annot(tmp_path, base_hapmap(), annot)

    # Assert
    assert (
        out["control"].rows()
        == pl.DataFrame(annot, schema=ANNOT_COLUMNS, orient="row").rows()
    )
    assert out["mapfreq"]["cm"].to_list() == out["map"]["cm"].to_list()
    assert out["mapfreq"]["CEU"].to_list() == out["freq"]["CEU"].to_list()
    assert out["freq"]["cm"].to_list() == out["control"]["cm"].to_list()
    assert out["map"]["CEU"].to_list() == out["control"]["CEU"].to_list()


def test_header_lines_copied_in_all_four_files(tmp_path: Path) -> None:
    # Arrange
    run_annot(tmp_path, base_hapmap(), base_annot())

    # Act
    headers = {
        name: ls.header_lines(tmp_path / "out" / f"{name}.tsv.gz")
        for name in ("control", "map", "freq", "mapfreq")
    }

    # Assert
    assert all(lines == HEADER for lines in headers.values())


def test_header_lines_reads_plain_and_gzip(tmp_path: Path) -> None:
    # Arrange
    plain = write_tsv(tmp_path / "a.tsv", HEADER, ANNOT_COLUMNS, base_annot())
    packed = write_tsv(tmp_path / "a.tsv.gz", HEADER, ANNOT_COLUMNS, base_annot())

    # Act
    got = (ls.header_lines(plain), ls.header_lines(packed))

    # Assert
    assert got == (HEADER, HEADER)


def test_low_correlation_stops(tmp_path: Path) -> None:
    # Arrange: the annotation frequency is the HapMap frequency of A, not turned.
    annot = [
        annot_row(1000 * i, "A", "G", "G", f"{i / (N + 1):.4f}")
        for i in range(1, N + 1)
    ]

    # Act / Assert
    with pytest.raises(SystemExit, match="does not look like allele A"):
        run_annot(tmp_path, base_hapmap(), annot)


def test_distances_rewrites_position_and_keeps_markers(tmp_path: Path) -> None:
    # Arrange
    run = tmp_path / "run"
    merlin = run / "famA" / "port" / "merlin"
    merlin.mkdir(parents=True)
    map_file = merlin / "merlin_1.map"
    map_file.write_text(
        "CHROMOSOME\tMARKER\tPOSITION\n1\tm1_1000\t10\n1\tm1_2000\t20\n"
    )
    annot = write_tsv(tmp_path / "a.tsv.gz", HEADER, ANNOT_COLUMNS, base_annot())
    hm = write_tsv(tmp_path / "hm.txt", [], HAPMAP_COLUMNS, base_hapmap())
    ls.main(
        [
            "annot",
            "--annot",
            str(annot),
            "--hapmap",
            str(hm),
            "--out-dir",
            str(tmp_path / "o"),
        ]
    )
    out = tmp_path / "copy"

    # Act
    code = ls.main(
        [
            "distances",
            "--run",
            str(run),
            "--annot",
            str(tmp_path / "o/map.tsv.gz"),
            "--out",
            str(out),
        ]
    )

    # Assert
    assert code == 0
    lines = (out / "famA/port/merlin/merlin_1.map").read_text().splitlines()
    assert lines == [
        "CHROMOSOME\tMARKER\tPOSITION",
        "1\tm1_1000\t0.5000",
        "1\tm1_2000\t1.0000",
    ]
    assert map_file.read_text().splitlines()[1] == "1\tm1_1000\t10"


def test_distances_stops_on_marker_without_cm(tmp_path: Path) -> None:
    # Arrange
    run = tmp_path / "run"
    merlin = run / "famA" / "port" / "merlin"
    merlin.mkdir(parents=True)
    (merlin / "merlin_1.map").write_text(
        "CHROMOSOME\tMARKER\tPOSITION\n1\tunknown\t10\n"
    )
    annot = write_tsv(tmp_path / "a.tsv.gz", HEADER, ANNOT_COLUMNS, base_annot())

    # Act / Assert
    with pytest.raises(SystemExit, match="no cM value"):
        ls.main(
            [
                "distances",
                "--run",
                str(run),
                "--annot",
                str(annot),
                "--out",
                str(tmp_path / "c"),
            ]
        )


def test_distances_stops_when_cm_not_in_order(tmp_path: Path) -> None:
    # Arrange
    run = tmp_path / "run"
    merlin = run / "famA" / "port" / "merlin"
    merlin.mkdir(parents=True)
    (merlin / "merlin_1.map").write_text(
        "CHROMOSOME\tMARKER\tPOSITION\n1\tm1_1000\t1\n1\tm1_2000\t2\n"
    )
    rows = base_annot()
    rows[0][8], rows[1][8] = "5", "1"
    annot = write_tsv(tmp_path / "a.tsv.gz", HEADER, ANNOT_COLUMNS, rows)

    # Act / Assert
    with pytest.raises(SystemExit, match="not in order"):
        ls.main(
            [
                "distances",
                "--run",
                str(run),
                "--annot",
                str(annot),
                "--out",
                str(tmp_path / "c"),
            ]
        )


def run_distances_on(tmp_path: Path, run: Path) -> Path:
    annot = write_tsv(tmp_path / "a.tsv.gz", HEADER, ANNOT_COLUMNS, base_annot())
    hm = write_tsv(tmp_path / "hm.txt", [], HAPMAP_COLUMNS, base_hapmap())
    out_dir = tmp_path / "o"
    ls.main(
        ["annot", "--annot", str(annot), "--hapmap", str(hm), "--out-dir", str(out_dir)]
    )
    out = tmp_path / "copy"
    ls.main(
        [
            "distances",
            "--run",
            str(run),
            "--annot",
            str(out_dir / "map.tsv.gz"),
            "--out",
            str(out),
        ]
    )
    return out


def test_distances_stops_without_map_files_and_leaves_no_copy(tmp_path: Path) -> None:
    # Arrange
    run = tmp_path / "run"
    (run / "famA").mkdir(parents=True)
    out = tmp_path / "copy"

    # Act
    with pytest.raises(SystemExit) as stop:
        ls.run_distances(run, tmp_path / "missing.tsv.gz", out)

    # Assert
    assert "nothing to remap" in str(stop.value)
    assert not out.exists()


def test_distances_removes_results_from_the_old_distances(tmp_path: Path) -> None:
    # Arrange
    run = tmp_path / "run"
    fam = run / "famA"
    (fam / "port" / "merlin").mkdir(parents=True)
    (fam / "port" / "merlin" / "merlin_1.map").write_text(
        "CHROMOSOME\tMARKER\tPOSITION\n1\tm1_1000\t10\n"
    )
    (fam / "lods_grch38.tsv").write_text("old\n")
    (fam / "lods_hg19.tsv").write_text("keep\n")
    (fam / "lods_grch38_work").mkdir()
    (run / "report.md").write_text("old\n")
    (run / "regions").mkdir()

    # Act
    out = run_distances_on(tmp_path, run)

    # Assert
    assert not (out / "famA/lods_grch38.tsv").exists()
    assert not (out / "famA/lods_grch38_work").exists()
    assert not (out / "report.md").exists()
    assert not (out / "regions").exists()
    assert (out / "famA/lods_hg19.tsv").exists()
