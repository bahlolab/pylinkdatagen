"""scripts/unlikely_genotypes.py: listing, sampling, evidence parsing and the rules.

All inputs are tiny synthetic files made in the test; bcftools is not needed.
"""

import json
from pathlib import Path

import polars as pl
import unlikely_genotypes as ug


def write_case(
    root: Path, case: str = "kg_x", subped: str = "fam", stem: str = "fam"
) -> Path:
    """One case with MERLIN files for chromosome 1 (five selected markers); returns the stem."""
    folder = root / case / f"merlin_{subped}"
    folder.mkdir(parents=True)
    files = folder / f"merlin_1_{stem}"
    markers = [f"1:{p}:A:C" for p in (1000, 2000, 3000, 4000, 5000)]
    files.with_suffix(".map").write_text(
        "CHROMOSOME\tMARKER\tPOSITION\n"
        + "".join(f"1\t{m}\t{i * 0.5}\n" for i, m in enumerate(markers))
    )
    files.with_suffix(".dat").write_text("".join(f"M {m}\n" for m in markers))
    files.with_suffix(".ped").write_text(
        "F kid dad mom 1 2 " + " ".join("1/2" for _ in markers) + "\n"
        "F dad 0 0 1 1 " + " ".join("1/1" for _ in markers) + "\n"
    )
    files.with_suffix(".check.err").write_text(
        "FAMILY PERSON MARKER RATIO\n"
        "F kid 1:2000:A:C 0.001\n"
        "F dad 1:2000:A:C 0.002\n"
        "F kid 1:3000:A:C 0.01\n"
        "F kid 1:5000:A:C 0.02\n"
    )
    return files


def test_platinum_layout_takes_subped_from_folder_and_stem_from_file(
    tmp_path: Path,
) -> None:
    # Arrange
    write_case(tmp_path, case="pp_dv", subped="pp_core", stem="pp_dv")

    # Act
    table = ug.read_all_unlikely(tmp_path, ["pp_dv"])
    orders = ug.selected_orders(tmp_path, ["pp_dv"])
    item = ug.distinct_items(ug.add_clusters(table, orders)).row(0, named=True)

    # Assert
    assert set(table["subped"]) == {"pp_core"}
    assert set(table["stem"]) == {"pp_dv"}
    assert set(table["chrom"]) == {"1"}
    assert ("pp_dv", "pp_core", "1") in orders
    assert ug.merlin_stem(tmp_path, item).with_suffix(".ped").exists()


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


def test_marked_items_are_all_platinum_and_spread_kg() -> None:
    # Arrange
    cases = ("kg_a", "kg_b", "kg_c", "pp_b")
    rows = [
        (
            c,
            "s",
            "s",
            "s",
            f"P{i % 3}",
            "1",
            1000 + i,
            f"1:{1000 + i}:A:C",
            0.01,
            f"{c}.{i}",
        )
        for c in cases
        for i in range(40)
    ]
    schema = {**ug.UNLIKELY_SCHEMA, "cluster": pl.String}
    table = pl.DataFrame(rows, schema=schema, orient="row")

    # Act
    items = ug.distinct_items(table)
    first = ug.mark_items(items, 50, seed=1)
    second = ug.mark_items(items, 50, seed=1)

    # Assert
    marked = first.filter(pl.col("marked"))
    assert first.height == 160
    assert first.equals(second)
    assert marked.filter(pl.col("case") == "pp_b").height == 40
    kg = marked.filter(pl.col("case").str.starts_with("kg_"))
    assert kg.height >= 50
    assert set(kg["case"].value_counts()["count"]) == {17}


def test_ped_genotypes_and_neighbours(tmp_path: Path) -> None:
    # Arrange
    stem = write_case(tmp_path)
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
    line = "chr1\t100\tA\tC\tPASS\tAC=2\tkid~0|1~30~99~12,11\tdad~0/0~8~20~8,0"

    # Act
    rec = ug.parse_record_line(line, ["GT", "DP", "GQ", "AD"])

    # Assert
    assert rec["pos"] == 100
    samples: dict = json.loads(json.dumps(rec["samples"]))
    assert samples["kid"] == {"GT": "0|1", "DP": "30", "GQ": "99", "AD": "12,11"}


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


def test_panel_differs_from_raw_compares_unphased_alleles() -> None:
    # Arrange
    row, sizes = item([record(100, "A", "C", {"kid": {"GT": "0/1"}})])
    same = {
        **row,
        "raw_status": "ok",
        "family_gt": '{"kid": "A/C"}',
        "raw_gt": '{"kid": "A/C"}',
    }
    differs = {**same, "raw_gt": '{"kid": "A/A"}'}
    missing = {**same, "raw_gt": '{"kid": "."}'}
    skipped = {**differs, "raw_status": "skipped"}

    # Act
    results = [ug.classify_item(r, sizes)[0] for r in (same, differs, missing, skipped)]

    # Assert
    assert results == [
        "unexplained",
        "panel_differs_from_raw",
        "raw_call_missing",
        "unexplained",
    ]


def test_marker_genotypes_use_bases_not_indices() -> None:
    # Arrange
    rec = record(100, "A", "G,C", {"kid": {"GT": "2|1"}, "dad": {"GT": "./."}})

    # Act
    genotypes = ug.marker_genotypes([rec], 100, "A", "C", ["kid", "dad", "mom"])

    # Assert
    assert genotypes == {"kid": "C/G", "dad": ".", "mom": "."}


def test_failed_reads_are_not_called_unexplained() -> None:
    # Arrange
    row, sizes = item([])

    # Act
    family_failed = ug.classify_item({**row, "family_error": "no such file"}, sizes)
    raw_failed = ug.classify_item({**row, "raw_status": "failed"}, sizes)

    # Assert
    assert family_failed[0] == "evidence_failed"
    assert raw_failed == ("evidence_failed", [])


def test_run_bcftools_reports_the_first_error_line(tmp_path: Path) -> None:
    # Arrange
    missing = str(tmp_path / "absent.vcf.gz")

    # Act
    lines, error = ug.run_bcftools(["view", "-h", missing])

    # Assert
    assert lines == []
    assert error


def test_phased_and_missing_genotypes_give_the_same_alleles() -> None:
    # Arrange
    cells = {
        "a": {"GT": "0|1"},
        "b": {"GT": "1|0"},
        "c": {"GT": "0/1"},
        "d": {"GT": "./."},
        "e": {"GT": ".|."},
    }
    rec = record(100, "A", "C", cells)

    # Act
    genotypes = ug.marker_genotypes([rec], 100, "A", "C", list(cells))

    # Assert
    assert genotypes == {"a": "A/C", "b": "A/C", "c": "A/C", "d": ".", "e": "."}
    assert ug.carried("0|1") == ug.carried("1|0") == ug.carried("0/1") == {1}
    assert ug.carried("./.") == ug.carried(".|.") == set()


def test_phased_panel_genotype_does_not_differ_from_unphased_raw() -> None:
    # Arrange
    line = "chr1\t100\tA\tC\tPASS\t.\tkid~1|0~30~99~15,15"
    panel = ug.parse_record_line(line, ["GT", "DP", "GQ", "AD"])
    family = ug.marker_genotypes([panel], 100, "A", "C", ["kid"])
    row, sizes = item([record(100, "A", "C", {"kid": {"GT": "0/1"}})])
    row = {**row, "raw_status": "ok", "family_gt": json.dumps(family)}

    # Act
    result = ug.classify_item({**row, "raw_gt": '{"kid": "A/C"}'}, sizes)[0]

    # Assert
    assert family == {"kid": "A/C"}
    assert result == "unexplained"


def test_all_typed_heterozygous_needs_enough_typed_members() -> None:
    # Arrange
    row, sizes = item([record(100, "A", "C", {"kid": {"GT": "0/1"}})])
    counts = ug.het_counts({"a": "1/2", "b": "2/1", "c": "1/2", "d": "0/0", "e": "1/1"})

    # Act
    three = ug.classify_item({**row, "n_typed": 3, "n_het": 3}, sizes)[0]
    two = ug.classify_item({**row, "n_typed": 2, "n_het": 2}, sizes)[0]
    mixed = ug.classify_item({**row, "n_typed": 4, "n_het": 3}, sizes)[0]

    # Assert
    assert counts == (4, 3)
    assert (three, two, mixed) == (
        "all_typed_heterozygous",
        "unexplained",
        "unexplained",
    )


def test_person_detail_shows_panel_raw_and_depth() -> None:
    # Arrange
    row, _ = item([])
    raw = [
        record(
            100, "A", "C", {"kid": {"GT": "0/1", "DP": "7", "GQ": "12", "AD": "3,4"}}
        )
    ]
    row = {
        **row,
        "family_gt": '{"kid": "A/C"}',
        "raw_gt": '{"kid": "A/C"}',
        "raw_records": json.dumps(raw),
    }

    # Act
    text = ug.person_detail(row)

    # Assert
    assert text == "kid: panel A/C, raw A/C, DP 7, GQ 12, AD 3,4"
