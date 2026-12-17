"""scripts/unlikely_genotypes.py: listing, sampling, evidence parsing and the rules.

All inputs are tiny synthetic files made in the test; bcftools is not needed.
"""

import json
from pathlib import Path

import polars as pl
import unlikely_genotypes as ug


def write_case(root: Path) -> None:
    """One case `kg_x` with a sub-pedigree `fam`, chromosome 1: five selected markers."""
    folder = root / "kg_x" / "merlin_fam"
    folder.mkdir(parents=True)
    markers = [f"1:{p}:A:C" for p in (1000, 2000, 3000, 4000, 5000)]
    (folder / "merlin_1_fam.map").write_text(
        "CHROMOSOME MARKER POSITION\n"
        + "".join(f"1 {m} {i * 0.5}\n" for i, m in enumerate(markers))
    )
    (folder / "merlin_1_fam.dat").write_text(
        "A disease\n" + "".join(f"M {m}\n" for m in markers)
    )
    (folder / "merlin_1_fam.ped").write_text(
        "F kid dad mom 1 1 " + " ".join("1 2" for _ in markers) + "\n"
        "F dad 0 0 1 1 " + " ".join("1 1" for _ in markers) + "\n"
    )
    (folder / "merlin_1_fam.check.err").write_text(
        "FAMILY PERSON MARKER RATIO\n"
        "F kid 1:2000:A:C 0.001\n"
        "F dad 1:2000:A:C 0.002\n"
        "F kid 1:3000:A:C 0.01\n"
        "F kid 1:5000:A:C 0.02\n"
    )


def test_list_reads_rows_and_clusters_neighbours(tmp_path: Path) -> None:
    # Arrange
    write_case(tmp_path)

    # Act
    orders = ug.selected_orders(tmp_path, ["kg_x"])
    table = ug.add_clusters(ug.read_all_unlikely(tmp_path, ["kg_x"]), orders)

    # Assert
    assert table.height == 4
    assert table["marker"].n_unique() == 3
    clusters = dict(table.select("marker", "cluster").unique().iter_rows())
    assert clusters["1:2000:A:C"] == clusters["1:3000:A:C"]
    assert clusters["1:5000:A:C"] != clusters["1:3000:A:C"]


def test_counts_per_10k_uses_selected_markers(tmp_path: Path) -> None:
    # Arrange
    write_case(tmp_path)
    orders = ug.selected_orders(tmp_path, ["kg_x"])
    table = ug.add_clusters(ug.read_all_unlikely(tmp_path, ["kg_x"]), orders)

    # Act
    counts = ug.count_tables(table, orders)

    # Assert
    row = counts["by_case"].row(0, named=True)
    assert (row["genotypes"], row["markers"], row["selected"]) == (4, 3, 5)
    assert row["per_10k_selected"] == 8000.0


def test_sample_is_distinct_seeded_and_spread() -> None:
    # Arrange
    rows = [
        (c, "s", "s", f"P{i % 3}", "1", 1000 + i, f"1:{1000 + i}:A:C", 0.01, f"{c}.{i}")
        for c in ("kg_a", "pp_b")
        for i in range(40)
    ]
    schema = {**ug.UNLIKELY_SCHEMA, "cluster": pl.String}
    table = pl.DataFrame(rows, schema=schema, orient="row")

    # Act
    first = ug.draw_sample(table, 50, seed=1)
    second = ug.draw_sample(table, 50, seed=1)

    # Assert
    assert first.height == 50
    assert first.select("case", "marker").unique().height == 50
    assert first.equals(second)
    assert first["case"].value_counts()["count"].to_list() == [25, 25]


def test_ped_genotypes_and_neighbours(tmp_path: Path) -> None:
    # Arrange
    write_case(tmp_path)
    stem = tmp_path / "kg_x" / "merlin_fam" / "merlin_1_fam"
    cms = dict(ug.read_map(stem.with_suffix(".map")).iter_rows())

    # Act
    genotypes = ug.read_ped_genotypes(
        stem.with_suffix(".ped"), stem.with_suffix(".dat")
    )
    near = ug.neighbour_table(list(cms), cms, "1:3000:A:C")

    # Assert
    assert genotypes["1:2000:A:C"] == {"kid": "1/2", "dad": "1/1"}
    assert near["neighbours"] == [
        "1:1000:A:C",
        "1:2000:A:C",
        "1:4000:A:C",
        "1:5000:A:C",
    ]
    assert (near["bp_left"], near["bp_right"], near["cm_left"]) == (1000, 1000, 0.5)


def test_parse_record_line_keeps_member_cells() -> None:
    # Arrange
    line = "chr1\t100\tA\tC\tPASS\tAC=2\tkid|0/1|30|99|12,11\tdad|0/0|8|20|8,0"

    # Act
    rec = ug.parse_record_line(line, ["GT", "DP", "GQ", "AD"])

    # Assert
    assert rec["pos"] == 100
    samples: dict = json.loads(json.dumps(rec["samples"]))
    assert samples["kid"] == {"GT": "0/1", "DP": "30", "GQ": "99", "AD": "12,11"}


def record(
    pos: int, ref: str, alt: str, cells: dict[str, dict[str, str]], info: str = "."
) -> dict:
    return {
        "pos": pos,
        "ref": ref,
        "alt": alt,
        "filter": "PASS",
        "info": info,
        "samples": cells,
    }


def item(
    records: list[dict], marker: str = "1:100:A:C", cluster_size: int = 1
) -> tuple:
    row = {
        "marker": marker,
        "pos": int(marker.split(":")[1]),
        "persons": "kid",
        "cluster": "c",
        "family_records": json.dumps(records),
        "raw_records": "[]",
        "neighbour_genotypes": json.dumps({marker: {"kid": "1/2", "dad": "1/1"}}),
        "segdup": False,
    }
    return row, {"c": cluster_size}


def test_allele_coding_fault_when_alleles_differ() -> None:
    # Arrange
    row, sizes = item([record(100, "A", "G", {"kid": {"GT": "0/1"}})])

    # Act
    cause, flags = ug.classify_item(row, sizes)

    # Assert
    assert cause == "pipeline_allele_coding"
    assert flags[0] == cause


def test_spanning_deletion_is_a_pipeline_fault() -> None:
    # Arrange
    snv = record(100, "A", "C", {"kid": {"GT": "0/1"}})
    deletion = record(95, "ACGTACGTAC", "A", {"kid": {"GT": "0/1"}})
    row, sizes = item([snv, deletion])

    # Act
    cause, _ = ug.classify_item(row, sizes)

    # Assert
    assert cause == "pipeline_deletion"


def test_symbolic_deletion_uses_end() -> None:
    # Arrange
    snv = record(100, "A", "C", {"kid": {"GT": "0/1"}})
    sv = record(50, "T", "<DEL>", {"kid": {"GT": "1/1"}}, info="END=500;SVLEN=-450")

    # Act
    spanned = ug.spanning_deletion([snv, sv], 100, ["kid"])
    other = ug.spanning_deletion([snv, sv], 100, ["dad"])

    # Assert
    assert spanned
    assert not other


def test_same_position_record_is_selection_fault() -> None:
    # Arrange
    snv = record(100, "A", "C", {"kid": {"GT": "0/1"}})
    second = record(100, "A", "G", {"kid": {"GT": "1/0"}, "dad": {"GT": "0/0"}})
    row, sizes = item([snv, second])

    # Act
    cause, _ = ug.classify_item(row, sizes)

    # Assert
    assert cause == "pipeline_selection"


def test_depth_and_balance_rules() -> None:
    # Arrange
    low = record(
        100, "A", "C", {"kid": {"GT": "0/1", "DP": "4", "GQ": "50", "AD": "2,2"}}
    )
    skewed = record(
        100, "A", "C", {"kid": {"GT": "0/1", "DP": "40", "GQ": "50", "AD": "38,2"}}
    )
    good = record(
        100, "A", "C", {"kid": {"GT": "0/1", "DP": "40", "GQ": "50", "AD": "20,20"}}
    )

    # Act
    results = [ug.depth_flags([r], 100, ["kid"]) for r in (low, skewed, good)]

    # Assert
    assert results == [(True, False), (False, True), (False, False)]


def test_indel_segdup_cluster_and_unexplained() -> None:
    # Arrange
    snv = record(
        100, "A", "C", {"kid": {"GT": "0/1", "DP": "40", "GQ": "50", "AD": "20,20"}}
    )
    indel = record(130, "A", "AT", {"kid": {"GT": "0/0"}})

    # Act
    near, _ = ug.classify_item(item([snv, indel])[0], {"c": 1})
    row, _ = item([snv])
    dup, _ = ug.classify_item({**row, "segdup": True}, {"c": 1})
    cluster, _ = ug.classify_item(row, {"c": 3})
    none, flags = ug.classify_item(row, {"c": 1})

    # Assert
    assert near == "nearby_indel"
    assert dup == "segmental_duplication"
    assert cluster == "person_cluster"
    assert (none, flags) == ("unexplained", [])


def test_segdup_reads_ucsc_table_and_matches_positions(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "sd.txt"
    path.write_text("585\tchr1\t999\t2000\tname\n585\tchr2\t10\t20\tname\n")

    # Act
    intervals = ug.read_segdup(path)

    # Assert
    assert ug.overlaps_any("1", 1000, intervals)
    assert ug.overlaps_any("chr1", 2000, intervals)
    assert not ug.overlaps_any("1", 2001, intervals)
    assert not ug.overlaps_any("3", 15, intervals)


def test_cause_table_compares_groups_in_markdown() -> None:
    # Arrange
    classified = pl.DataFrame(
        {
            "case": ["kg_a", "kg_a", "pp_b"],
            "cause": ["low_depth", "unexplained", "low_depth"],
        }
    )

    # Act
    text = ug.md_table(ug.cause_table(classified))

    # Assert
    assert "1000 Genomes" in text
    assert "Platinum Pedigree" in text
    assert "1 (50.0%)" in text
