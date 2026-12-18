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
            1,
        )
        for c in cases
        for i in range(40)
    ]
    schema = {**ug.UNLIKELY_SCHEMA, "cluster": pl.String, "person_run_size": pl.Int64}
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


MATCHING_RAW = json.dumps([record(100, "A", "C", {"kid": {"GT": "0/1"}})])


def item(records: list[dict], marker: str = "1:100:A:C", cluster_size: int = 1) -> dict:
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
    return {**row, "person_run_max": cluster_size}


def test_allele_coding_fault_when_alleles_differ() -> None:
    # Arrange
    row = item([record(100, "A", "G", {"kid": {"GT": "0/1"}})])

    # Act
    cause, flags = ug.classify_item(row)

    # Assert
    assert cause == "pipeline_allele_coding"
    assert flags[0] == cause


def test_spanning_deletion_is_a_pipeline_fault() -> None:
    # Arrange
    snv = record(100, "A", "C", {"kid": {"GT": "0/1"}})
    deletion = record(95, "ACGTACGTAC", "A", {"kid": {"GT": "0/1"}})
    row = item([snv, deletion])

    # Act
    cause, _ = ug.classify_item(row)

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
    row = item([snv, second])

    # Act
    cause, _ = ug.classify_item(row)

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
    results = [ug.depth_flags([r], 100, "A", "C", ["kid"]) for r in (low, skewed, good)]

    # Assert
    assert results == [(True, False), (False, True), (False, False)]


def test_indel_segdup_cluster_and_unexplained() -> None:
    # Arrange
    snv = record(
        100, "A", "C", {"kid": {"GT": "0/1", "DP": "40", "GQ": "50", "AD": "20,20"}}
    )
    indel = record(130, "A", "AT", {"kid": {"GT": "0/1"}})

    # Act
    near, _ = ug.classify_item(item([snv, indel]))
    row = item([snv])
    dup, _ = ug.classify_item({**row, "segdup": True})
    cluster, _ = ug.classify_item({**row, "person_run_max": 3})
    none, flags = ug.classify_item(row)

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
    row = item([record(100, "A", "C", {"kid": {"GT": "0/1"}})])
    same = {
        **row,
        "raw_status": "ok",
        "raw_records": MATCHING_RAW,
        "family_gt": '{"kid": "A/C"}',
        "raw_gt": '{"kid": "A/C"}',
    }
    differs = {**same, "raw_gt": '{"kid": "A/A"}'}
    missing = {**same, "raw_gt": '{"kid": "."}'}
    skipped = {**differs, "raw_status": "skipped"}

    # Act
    results = [ug.classify_item(r)[0] for r in (same, differs, missing, skipped)]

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
    row = item([])

    # Act
    family_failed = ug.classify_item({**row, "family_error": "no such file"})
    raw_failed = ug.classify_item({**row, "raw_status": "failed"})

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
    row = item([record(100, "A", "C", {"kid": {"GT": "0/1"}})])
    row = {
        **row,
        "raw_status": "ok",
        "raw_records": MATCHING_RAW,
        "family_gt": json.dumps(family),
    }

    # Act
    result = ug.classify_item({**row, "raw_gt": '{"kid": "A/C"}'})[0]

    # Assert
    assert family == {"kid": "A/C"}
    assert result == "unexplained"


def test_all_typed_heterozygous_needs_enough_typed_members() -> None:
    # Arrange
    row = item([record(100, "A", "C", {"kid": {"GT": "0/1"}})])
    genotypes = {"a": "1/2", "b": "2/1", "c": "1/2", "d": "0/0", "e": "1/1"}

    # Act
    counts = ug.het_counts(genotypes)
    three = ug.classify_item({**row, "n_typed": 3, "n_het": 3})[0]
    two = ug.classify_item({**row, "n_typed": 2, "n_het": 2})[0]
    mixed = ug.classify_item({**row, "n_typed": 4, "n_het": 3})[0]

    # Assert
    assert counts == (4, 3)
    assert (three, two, mixed) == (
        "all_typed_heterozygous",
        "unexplained",
        "unexplained",
    )


def test_person_detail_shows_panel_raw_and_depth() -> None:
    # Arrange
    row = item([])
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


def test_read_table_keeps_text_columns_as_text(tmp_path: Path) -> None:
    # Arrange
    path = tmp_path / "t.tsv"
    path.write_text(
        "case\tchrom\tperson\tpersons\tpos\nkg_a\t22\t123\t123\t5\nkg_a\tX\tNA12877\t1,2\t6\n"
    )

    # Act
    table = ug.read_table(path)

    # Assert
    assert table["chrom"].to_list() == ["22", "X"]
    assert table["person"].to_list() == ["123", "NA12877"]
    assert table["pos"].dtype == pl.Int64


def test_own_multiallelic_record_is_not_another_allele() -> None:
    # Arrange
    own = record(100, "A", "G,AG", {"kid": {"GT": "1/1"}, "dad": {"GT": "0/1"}})
    carries_second = record(100, "A", "G,AG", {"kid": {"GT": "0/2"}})
    other = record(100, "A", "T", {"kid": {"GT": "0/1"}})

    # Act
    plain = ug.other_allele_at_position([own], 100, "A", "G", ["kid", "dad"])
    second = ug.other_allele_at_position([carries_second], 100, "A", "G", ["kid"])
    separate = ug.other_allele_at_position([own, other], 100, "A", "G", ["kid"])

    # Assert
    assert plain == []
    assert second == [carries_second]
    assert separate == [other]


def test_items_are_keyed_by_case_subped_and_marker() -> None:
    # Arrange
    rows = [
        ("pp_dv", "pp_core", "pp_dv", "F", "a", "1", 100, "1:100:A:C", 0.1, "c1", 3),
        ("pp_dv", "pp_g4a", "pp_dv", "F", "b", "1", 100, "1:100:A:C", 0.1, "c2", 1),
        ("pp_dv", "pp_g4a", "pp_dv", "F", "c", "1", 100, "1:100:A:C", 0.1, "c2", 2),
    ]
    schema = {**ug.UNLIKELY_SCHEMA, "cluster": pl.String, "person_run_size": pl.Int64}
    table = pl.DataFrame(rows, schema=schema, orient="row")

    # Act
    items = ug.distinct_items(table).sort("subped")

    # Assert
    assert items.height == 2
    assert items["persons"].to_list() == ["a", "b,c"]
    assert items["person_run_max"].to_list() == [3, 2]


def test_person_cluster_is_per_person_in_adjacent_selected_markers() -> None:
    # Arrange
    order = {"1:1:A:C": 0, "1:2:A:C": 1, "1:3:A:C": 2}
    rows = [
        ("c", "s", "s", "F", person, "1", int(m.split(":")[1]), m, 0.1)
        for person, m in [
            ("p1", "1:1:A:C"),
            ("p1", "1:2:A:C"),
            ("p1", "1:3:A:C"),
            ("p2", "1:1:A:C"),
            ("p2", "1:3:A:C"),
        ]
    ]
    group = pl.DataFrame(rows, schema=ug.UNLIKELY_SCHEMA, orient="row")

    # Act
    sizes = ug.person_run_sizes(group, order)

    # Assert
    assert [sizes[("p1", m)] for m in order] == [3, 3, 3]
    assert [sizes[("p2", m)] for m in ("1:1:A:C", "1:3:A:C")] == [1, 1]


def test_nearby_indel_needs_a_carrier_and_ignores_own_snv() -> None:
    # Arrange
    own = record(100, "C", "G", {"kid": {"GT": "0/1"}})
    multi = record(100, "C", "G,T", {"kid": {"GT": "1/2"}})
    carried_indel = record(120, "A", "AT", {"kid": {"GT": "0/1"}, "dad": {"GT": "0/0"}})
    uncarried = record(130, "A", "<DEL>", {"kid": {"GT": "0/0"}})

    # Act
    snv_only = ug.nearby_indel([own, multi], 100, ["kid"])
    both = ug.nearby_indel([own, carried_indel, uncarried], 100, ["kid"])
    only_uncarried = ug.nearby_indel([uncarried], 100, ["kid"])

    # Assert
    assert snv_only == (False, False)
    assert both == (True, True)
    assert only_uncarried == (False, True)


def test_uncarried_indel_is_a_flag_not_a_cause() -> None:
    # Arrange
    snv = record(
        100, "A", "C", {"kid": {"GT": "0/1", "DP": "40", "GQ": "50", "AD": "20,20"}}
    )
    row = item([snv, record(130, "A", "AT", {"kid": {"GT": "0/0"}})])

    # Act
    cause, flags = ug.classify_item(row)

    # Assert
    assert cause == "unexplained"
    assert flags == ["nearby_indel_uncarried"]


def test_raw_record_written_differently_still_matches() -> None:
    # Arrange
    raw = record(100, "AT", "A,CT", {"kid": {"GT": "0/2"}})

    # Act
    genotypes = ug.marker_genotypes([raw], 100, "A", "C", ["kid"])

    # Assert
    assert genotypes == {"kid": "A/C"}
    assert ug.matching_allele(raw, 100, "A", "C") == 2
    assert ug.matching_allele(raw, 100, "A", "G") is None


def test_three_raw_states() -> None:
    # Arrange
    base = item([record(100, "A", "C", {"kid": {"GT": "0/1"}})])
    base = {**base, "raw_status": "ok", "family_gt": '{"kid": "A/C"}'}
    matching = json.dumps([record(100, "AT", "A,CT", {"kid": {"GT": "0/2"}})])
    missing = json.dumps([record(100, "A", "C", {"kid": {"GT": "./."}})])
    other = json.dumps([record(100, "A", "G", {"kid": {"GT": "0/1"}})])

    def run(records: str, gt: str) -> tuple[str, list[str]]:
        return ug.classify_item({**base, "raw_records": records, "raw_gt": gt})

    # Act
    present = run(matching, '{"kid": "A/C"}')
    gone = run(missing, '{"kid": "."}')
    no_record = run(other, '{"kid": "."}')

    # Assert
    assert present == ("unexplained", [])
    assert gone[0] == "raw_call_missing"
    assert no_record == ("unexplained", ["raw_no_matching_record"])


def test_haploid_genotype_equals_homozygote_and_ad_is_safe() -> None:
    # Arrange
    male = record(
        100, "A", "C", {"kid": {"GT": "1", "DP": "30", "GQ": "99", "AD": "1,29"}}
    )
    short = record(
        100, "A", "C", {"kid": {"GT": "0/1", "DP": "30", "GQ": "99", "AD": "30"}}
    )
    skewed = record(
        100, "A", "C", {"kid": {"GT": "1", "DP": "30", "GQ": "99", "AD": "10,20"}}
    )

    # Act
    genotypes = ug.marker_genotypes([male], 100, "A", "C", ["kid"])
    same = ug.allele_set(genotypes["kid"]) == ug.allele_set("C/C")
    safe = ug.depth_flags([short], 100, "A", "C", ["kid"])
    flagged = ug.depth_flags([skewed], 100, "A", "C", ["kid"])

    # Assert
    assert genotypes == {"kid": "C"}
    assert same
    assert safe == (False, False)
    assert flagged == (False, True)


def test_haploid_panel_call_does_not_differ_from_diploid_raw() -> None:
    # Arrange
    row = item([record(100, "A", "C", {"kid": {"GT": "1"}})])
    row = {
        **row,
        "raw_status": "ok",
        "raw_records": json.dumps([record(100, "A", "C", {"kid": {"GT": "1/1"}})]),
        "family_gt": '{"kid": "C"}',
        "raw_gt": '{"kid": "C"}',
    }

    # Act
    result = ug.classify_item(row)

    # Assert
    assert result == ("unexplained", [])


def test_members_without_a_sample_are_left_out() -> None:
    # Arrange
    header = (
        "##fileformat=VCFv4.2",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb",
    )

    # Act
    kept, left_out = ug.split_members(header, ["a", "b", "c", "d"])

    # Assert
    assert kept == ["a", "b"]
    assert left_out == 2


def test_by_case_counts_sub_pedigrees_without_unlikely_genotypes(
    tmp_path: Path,
) -> None:
    # Arrange
    write_case(tmp_path)
    quiet = tmp_path / "kg_x" / "merlin_quiet"
    quiet.mkdir()
    (quiet / "merlin_1_quiet.map").write_text(
        "CHROMOSOME\tMARKER\tPOSITION\n1\t1:1:A:C\t0\n"
    )
    orders = ug.selected_orders(tmp_path, ["kg_x"])
    table = ug.add_clusters(ug.read_all_unlikely(tmp_path, ["kg_x"]), orders)

    # Act
    by_case = ug.count_tables(table, orders)["by_case"].sort("subped")

    # Assert
    assert by_case["subped"].to_list() == ["fam", "quiet"]
    assert by_case["genotypes"].to_list() == [4, 0]
    assert by_case["per_10k_selected"].to_list() == [8000.0, 0.0]


def test_deletion_end_uses_svlen_without_end() -> None:
    # Arrange
    with_len = record(100, "T", "<DEL>", {}, info="SVLEN=-50")
    with_end = record(100, "T", "<DEL>", {}, info="END=300;SVLEN=-50")
    bare = record(100, "T", "<DEL>", {})

    # Act
    ends = [ug.deletion_end(r, "<DEL>") for r in (with_len, with_end, bare)]

    # Assert
    assert ends == [150, 300, 100]


def test_pipeline_detail_prints_record_and_genotypes() -> None:
    # Arrange
    snv = record(100, "A", "C", {"kid": {"GT": "0/1"}})
    second = record(100, "A", "T", {"kid": {"GT": "0/1"}, "dad": {"GT": "0/0"}})
    row = item([snv, second])

    # Act
    text = ug.pipeline_detail(row)

    # Assert
    assert text.startswith("pipeline_selection: 100 A>T PASS")
    assert "kid=0/1, dad=0/0" in text


def test_default_urls_use_https() -> None:
    # Arrange
    sbatch = Path(__file__).parents[1] / "scripts/annotation/unlikely_genotypes.sbatch"

    # Act
    text = sbatch.read_text()

    # Assert
    assert ug.RAW_URL.startswith("https://")
    assert "http://" not in text
    assert "ANNOT" not in text


def test_list_sample_classify_and_report_run_end_to_end(tmp_path: Path) -> None:
    # Arrange
    families, out = tmp_path / "families", tmp_path / "out"
    write_case(families)
    cases = ["--cases", "kg_x"]
    ug.main(["list", "--families", str(families), "--out", str(out), *cases])
    ug.main(["sample", "--out", str(out), "--n", "2"])
    items = ug.read_table(out / "sample.tsv")
    evidence = items.with_columns(
        pl.lit("[]").alias("family_records"),
        pl.lit("[]").alias("raw_records"),
        pl.lit('{"kid": {}}').alias("neighbour_genotypes"),
        pl.lit("{}").alias("family_gt"),
        pl.lit("{}").alias("raw_gt"),
        pl.lit("skipped").alias("raw_status"),
        pl.lit("").alias("family_error"),
        pl.lit("").alias("raw_error"),
        pl.lit(False).alias("segdup"),
    )
    evidence.write_csv(out / "evidence.tsv", separator="\t")

    # Act
    ug.main(["classify", "--out", str(out)])
    ug.main(["report", "--out", str(out)])

    # Assert
    report = (out / "report.md").read_text()
    assert items.height == 3
    assert "3 distinct (case, sub-pedigree, marker) items" in report
    assert "No read failed." in report
    assert "No item fired a pipeline rule." in report
