"""scripts/gene_drop*.py: the gene-drop, error model, plan, run checks and report.

The tests build a small phased panel, annotation and map in a temporary folder. MERLIN
is run only when it is on PATH.
"""

import argparse
import json
import shutil
from dataclasses import replace
from pathlib import Path

import gene_drop as gd
import gene_drop_report as rep
import gene_drop_sim as sim
import numpy as np
import polars as pl
import pytest

from pylinkdatagen.resources.build import BuildInfo, build_annotation, write_annotation

N_SITES = 1100
SPACING = 100_000
N_SAMPLES = 20
FIRST = {"1": 1_000_000, "X": 3_000_000}
"""First site on each chromosome; X starts beyond the pseudoautosomal region."""


def panel_vcf(path: Path, chrom: str, rng: np.random.Generator) -> None:
    samples = [f"S{i}" for i in range(N_SAMPLES)]
    lines = [
        "##fileformat=VCFv4.2",
        f"##contig=<ID=chr{chrom},length=200000000>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "\t".join(
            ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
            + samples
        ),
    ]
    for i in range(N_SITES):
        gts = [f"{rng.integers(2)}|{rng.integers(2)}" for _ in range(N_SAMPLES)]
        lines.append(
            "\t".join(
                [
                    f"chr{chrom}",
                    str(FIRST[chrom] + SPACING * i),
                    ".",
                    "A",
                    "G",
                    "50",
                    "PASS",
                    ".",
                    "GT",
                ]
                + gts
            )
        )
    path.write_text("\n".join(lines) + "\n")


def sample_table(path: Path) -> None:
    rows = ["FamilyID\tSampleID\tFatherID\tMotherID\tSex\tPopulation\tSuperpopulation"]
    for i in range(N_SAMPLES):
        related = i >= N_SAMPLES - 2
        rows.append(
            f"F{i}\tS{i}\t{'S0' if related else 0}\t{'S1' if related else 0}\t"
            f"{1 + i % 2}\tCEU\tEUR"
        )
    rows.append("Fx\tSz\t0\t0\t2\tCHS\tEAS")
    path.write_text("\n".join(rows) + "\n")


def genetic_map(rate: float) -> pl.DataFrame:
    return pl.DataFrame(
        {
            "chrom": ["1", "1", "X", "X"],
            "pos": [0, 200_000_000] * 2,
            "cm": [0.0, 200.0 * rate] * 2,
        }
    )


@pytest.fixture(scope="module")
def prepared(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """A prepared data folder for chromosomes 1 and X on synthetic inputs."""
    root = tmp_path_factory.mktemp("gene_drop")
    rng = np.random.default_rng(5)
    sites = pl.concat(
        pl.DataFrame(
            {
                "chrom": f"chr{c}",
                "pos": first + SPACING * np.arange(N_SITES),
                "id": ".",
                "ref": "A",
                "alt": "G",
                "EUR": rng.uniform(0.2, 0.8, N_SITES),
            }
        )
        for c, first in FIRST.items()
    )
    annotation = build_annotation(
        sites,
        genetic_map(1.0),
        {
            "cm_male": genetic_map(0.8).filter(pl.col("chrom") != "X"),
            "cm_female": genetic_map(1.2),
        },
    )
    write_annotation(
        root / "annot.tsv.gz",
        annotation,
        BuildInfo("GRCh38", "simulated", "simulated", "simulated", "test"),
    )
    sample_table(root / "samples.txt")
    for chrom in FIRST:
        panel_vcf(root / f"panel.chr{chrom}.vcf", chrom, rng)
        gd.prepare(
            argparse.Namespace(
                chrom=chrom,
                panel_template=str(root / "panel.chr{chrom}.vcf"),
                samples=root / "samples.txt",
                population="CEU",
                max_samples=100,
                annotation=root / "annot.tsv.gz",
                map_mat=None,
                map_pat=None,
                panel_x=root / "panel.chrX.vcf",
                out=root / "data",
            )
        )
    return root / "data"


def scenario(name: str = "dom3g_p09_f01", **changes: float) -> gd.Scenario:
    base = gd.BY_NAME[name]
    return replace(base, **changes)


# --- prepare ------------------------------------------------------------------------


def test_sample_table_keeps_unrelated_samples_of_one_population(tmp_path: Path) -> None:
    # Arrange
    sample_table(tmp_path / "s.txt")

    # Act
    autosomal = gd.read_sample_table(tmp_path / "s.txt", "CEU")
    female = gd.read_sample_table(tmp_path / "s.txt", "CEU", females_only=True)

    # Assert
    assert len(autosomal) == N_SAMPLES - 2
    assert "S18" not in autosomal and "Sz" not in autosomal
    assert female == [s for s in autosomal if int(s[1:]) % 2 == 1]


def test_prepare_writes_haplotypes_and_maps(prepared: Path) -> None:
    # Arrange, Act
    data = gd.load_chrom(prepared, "1")
    x = gd.load_chrom(prepared, "X")

    # Assert
    assert data.pos.size == N_SITES
    assert data.panel.shape == (2 * (N_SAMPLES - 2), N_SITES)
    assert x.panel.shape[0] == 2 * (N_SAMPLES - 2) // 2  # females only
    assert np.all(data.maps.male < data.maps.average)
    assert np.all(data.maps.average < data.maps.female)
    assert (prepared / "annot" / "chr1.tsv.gz").exists()


def test_prepare_drops_pseudoautosomal_sites(tmp_path: Path) -> None:
    # Arrange
    frame = pl.DataFrame({"pos": ["20000", "3000000"]})

    # Act
    kept = gd.drop_pseudoautosomal(frame)

    # Assert
    assert kept["pos"].to_list() == ["3000000"]


# --- gene-drop ----------------------------------------------------------------------


def dense_maps(n: int = 5000, length_cm: float = 100.0) -> sim.Maps:
    cm = np.linspace(0, length_cm, n)
    return sim.Maps(cm, cm, cm)


def test_meiosis_recombination_count_matches_expectation() -> None:
    # Arrange
    rng = np.random.default_rng(1)
    maps = dense_maps()
    parent = [np.zeros(5000, dtype=np.int16), np.ones(5000, dtype=np.int16)]

    # Act
    results = [sim.meiosis(rng, parent, maps.average, 2500, 0) for _ in range(400)]
    counted = np.array([n for _, n in results])
    observed = np.array([np.abs(np.diff(h)).sum() for h, _ in results])

    # Assert: 100 cM is one expected crossover (Haldane), and the labels show them.
    assert counted.mean() == pytest.approx(1.0, abs=0.15)
    assert np.array_equal(counted, observed)


def test_meiosis_passes_the_chosen_haplotype_at_the_locus() -> None:
    # Arrange
    rng = np.random.default_rng(2)
    cm = dense_maps().average
    parent = [np.zeros(5000, dtype=np.int16), np.ones(5000, dtype=np.int16)]

    # Act
    picked = [sim.meiosis(rng, parent, cm, 1234, bit)[0][1234] for bit in (0, 1) * 50]

    # Assert
    assert picked == [0, 1] * 50


def test_gene_drop_is_mendelian_on_autosomes_and_x(prepared: Path) -> None:
    # Arrange
    family = sim.DOMINANT_3GEN
    rng = np.random.default_rng(3)
    for chrom, x_son in (("1", False), ("X", True)):
        data = gd.load_chrom(prepared, chrom)
        bits = sim.draw_bits(rng, family, chrom)

        # Act
        haps, _ = sim.drop_chromosome(rng, family, chrom, data.maps, 300, bits)

        # Assert
        for m in family.members:
            if m.father is None or m.mother is None:
                continue
            father, mother = haps[m.father], haps[m.mother]
            if sim.n_haplotypes(m, chrom) == 1:
                assert x_son and m.sex == 1
                assert np.isin(haps[m.iid][0], np.concatenate(mother)).all()
                from_either = (haps[m.iid][0] == mother[0]) | (
                    haps[m.iid][0] == mother[1]
                )
                assert from_either.all()
                continue
            paternal, maternal = haps[m.iid]
            assert ((paternal == father[0]) | (paternal == father[-1])).all()
            assert ((maternal == mother[0]) | (maternal == mother[1])).all()
            if chrom == "X":
                assert np.array_equal(
                    paternal, father[0]
                )  # no recombination in a male X


def test_genotypes_have_no_mendel_errors_without_noise(prepared: Path) -> None:
    # Arrange
    family = sim.DOMINANT_3GEN
    quiet = scenario("null_dom3g", error_rate=0.0, missing_rate=0.0)
    data = gd.load_chrom(prepared, "1")

    # Act
    codes = gd.simulate_replicate(quiet, 0, data).codes

    # Assert
    def alleles(code: np.ndarray) -> list[set[int]]:
        table = {0: {0}, 1: {0, 1}, 2: {1}}
        return [table[int(c)] for c in code]

    for m in family.members:
        if m.iid in ("8", "9", "10", "11", "12", "13"):
            f, mo = alleles(codes[m.father or ""]), alleles(codes[m.mother or ""])
            ok = [
                int(c) in {a + b for a in fa for b in ma}
                for c, fa, ma in zip(codes[m.iid], f, mo)
            ]
            assert all(ok), m.iid


def test_same_key_reproduces_and_other_keys_differ(prepared: Path) -> None:
    # Arrange
    data = gd.load_chrom(prepared, "1")
    s = gd.BY_NAME["dom3g_p09_f01"]

    # Act
    a, b = gd.simulate_replicate(s, 4, data), gd.simulate_replicate(s, 4, data)
    other = gd.simulate_replicate(s, 5, data)

    # Assert
    assert all(np.array_equal(a.codes[i], b.codes[i]) for i in a.codes)
    assert a.status == b.status and a.locus == b.locus
    assert a.locus != other.locus or any(
        not np.array_equal(a.codes[i], other.codes[i]) for i in a.codes
    )


@pytest.mark.parametrize("name", ["dom3g", "nuc", "cousin", "dom4g"])
def test_planted_trait_is_ascertained_and_follows_carriers(name: str) -> None:
    # Arrange
    family = sim.FAMILIES[name]
    trait = sim.Trait(penetrance=1.0, phenocopy=0.0)
    rng = np.random.default_rng(9)

    # Act
    bits, status = sim.draw_planted_locus(rng, family, trait)

    # Assert: with full penetrance and no phenocopies, affection is the genotype.
    labels = sim.locus_labels(family, "1", bits)
    need = 1 if family.mode == "dominant" else 2
    for m in family.members:
        copies = labels[m.iid].count(sim.disease_label(family))
        assert (status[m.iid] == 2) == (copies >= need)
    typed = set(family.typed_ids())
    assert (
        sum(s == 2 for i, s in status.items() if i in typed)
        >= family.min_affected_typed
    )


def test_four_generation_family_is_20_members_with_22_bits() -> None:
    # Arrange
    family = sim.DOMINANT_4GEN
    depth = {}
    for m in family.members:
        depth[m.iid] = (
            0 if m.father is None else 1 + max(depth[m.father], depth[m.mother or ""])
        )
    founders = [m for m in family.members if m.father is None]

    # Act
    bits = sim.merlin_bits(family)

    # Assert: four generations, 6 founders, and under MERLIN's limit of 24 bits.
    assert len(family.members) == 20 and len(founders) == 6
    assert max(depth.values()) == 3 and bits == 22
    assert sim.merlin_bits(sim.DOMINANT_3GEN) == 14
    assert {m.iid for m in family.members if not m.typed} == {"1", "2", "3", "6"}


def test_phenocopies_make_non_carriers_affected() -> None:
    # Arrange
    family = sim.DOMINANT_3GEN
    labels = {m.iid: [2, 3] for m in family.members}  # nobody carries the allele
    rng = np.random.default_rng(10)

    # Act
    status = sim.draw_affection(rng, family, labels, sim.Trait(0.9, 1.0))
    none = sim.draw_affection(rng, family, labels, sim.Trait(0.9, 0.0))

    # Assert
    assert set(status.values()) == {2}
    assert set(none.values()) == {1}


def test_null_replicate_keeps_the_template_and_planted_has_a_locus(
    prepared: Path,
) -> None:
    # Arrange
    data = gd.load_chrom(prepared, "1")

    # Act
    null = gd.simulate_replicate(gd.BY_NAME["null_dom3g"], 0, data)
    alt = gd.simulate_replicate(gd.BY_NAME["dom3g_p09_f01"], 0, data)

    # Assert
    template = sim.DOMINANT_3GEN.template_affected
    assert {i for i, s in null.status.items() if s == 2} == template
    assert null.locus is None
    assert alt.locus is not None and 0 < alt.locus < data.pos.size


# --- errors and missing calls -------------------------------------------------------


def test_error_model_rates_and_directions() -> None:
    # Arrange
    rng = np.random.default_rng(11)
    codes = np.repeat(np.array([0, 1, 2], dtype=np.int8), 100_000)

    # Act
    def noisy(r: np.random.Generator, error: float, missing: float) -> np.ndarray:
        return sim.add_missing_calls(
            r, sim.add_genotype_errors(r, codes, False, error), missing
        )

    out = noisy(rng, 0.1, 0.05)
    again = noisy(np.random.default_rng(11), 0.1, 0.05)
    clean = noisy(rng, 0.0, 0.0)

    # Assert
    missing = out == -1
    assert missing.mean() == pytest.approx(0.05, abs=0.005)
    changed = (out != codes) & ~missing
    assert changed.mean() == pytest.approx(0.1 * 0.95, abs=0.005)
    hom = codes[:100_000]
    assert (out[:100_000][changed[:100_000]] == 1).mean() == pytest.approx(
        0.9, abs=0.01
    )
    assert hom.size == 100_000
    assert np.array_equal(out, again)
    assert np.array_equal(clean, codes)


def test_haploid_errors_flip_the_call() -> None:
    # Arrange
    codes = np.zeros(10_000, dtype=np.int8)

    # Act
    out = sim.add_genotype_errors(np.random.default_rng(1), codes, True, 0.2)

    # Assert
    assert set(out.tolist()) == {0, 1}
    assert out.mean() == pytest.approx(0.2, abs=0.02)


# --- VCF and pedigree ---------------------------------------------------------------


def test_vcf_holds_typed_members_and_swap_exchanges_columns(
    prepared: Path, tmp_path: Path
) -> None:
    # Arrange
    family = sim.DOMINANT_3GEN
    data = gd.load_chrom(prepared, "1")
    replicate = gd.simulate_replicate(
        scenario("null_dom3g", error_rate=0.0, missing_rate=0.0), 0, data
    )
    assert family.swap is not None

    # Act
    gd.write_vcf(tmp_path / "a.vcf", family, [(data, replicate)])
    gd.write_vcf(tmp_path / "b.vcf", family, [(data, replicate)], swap=True)

    # Assert
    a, b = (
        [ln.split("\t") for ln in (tmp_path / n).read_text().splitlines()]
        for n in ("a.vcf", "b.vcf")
    )
    header_a = next(r for r in a if r[0] == "#CHROM")
    assert header_a[9:] == family.typed_ids()
    records_a = [r for r in a if not r[0].startswith("#")]
    records_b = [r for r in b if not r[0].startswith("#")]
    assert len(records_a) == N_SITES
    i, j = (header_a.index(x) - 9 for x in family.swap)
    assert [r[9 + i] for r in records_a] == [r[9 + j] for r in records_b]
    assert [r[9 + j] for r in records_a] == [r[9 + i] for r in records_b]


def test_pedigree_text_flips_the_recorded_sex_only_for_a_sex_error() -> None:
    # Arrange
    family = sim.DOMINANT_3GEN
    status = {m.iid: 1 for m in family.members}

    # Act
    plain = sim.pedigree_text(family, status).splitlines()
    flipped = sim.pedigree_text(family, status, sex_error=True).splitlines()

    # Assert
    changed = [(p, f) for p, f in zip(plain, flipped) if p != f]
    assert len(changed) == 1
    assert changed[0][0].split()[1] == family.sex_error
    assert changed[0][0].split()[4] != changed[0][1].split()[4]


# --- run ----------------------------------------------------------------------------


def test_linkdatagen_run_on_a_simulated_replicate(
    prepared: Path, tmp_path: Path
) -> None:
    # Arrange
    data = gd.load_chrom(prepared, "1")
    s = gd.BY_NAME["dom3g_p09_f01"]
    replicate = gd.simulate_replicate(s, 0, data)
    family = sim.FAMILIES[s.family]
    (tmp_path / "gd.ped").write_text(sim.pedigree_text(family, replicate.status))
    gd.write_vcf(tmp_path / "gd.vcf", family, [(data, replicate)])

    # Act
    run = gd.run_linkdatagen(
        tmp_path / "gd.ped", tmp_path / "gd.vcf", prepared / "annot" / "chr1.tsv.gz",
        "EUR", tmp_path / "run", regions="1", checks=False,
    )  # fmt: skip

    # Assert
    assert run["markers"]["called"] > 0.9 * N_SITES
    assert (tmp_path / "run" / "merlin" / "merlin_1_gd.in").exists()


@pytest.mark.skipif(shutil.which("merlin") is None, reason="MERLIN is not on PATH")
def test_linkage_row_runs_merlin_end_to_end(prepared: Path, tmp_path: Path) -> None:
    # Arrange
    args = argparse.Namespace(
        data=prepared, out=tmp_path, pop="EUR", reruns=3, keep_work=False
    )
    s = gd.BY_NAME["dom3g_p09_f01"]

    # Act
    rows = gd.run_linkage_row(s, 0, "1", args)

    # Assert
    analyses = {r["analysis"] for r in rows}
    assert {"parametric_true", "parametric_full", "npl_pairs"} <= analyses
    for model in ("true", "full"):
        (row,) = (r for r in rows if r["analysis"] == f"merlin_sim_{model}")
        assert row["n_reruns"] == args.reruns
    npl = next(r for r in rows if r["analysis"] == "npl_pairs")
    assert npl["lod_at_locus"] is not None


def test_model_table_has_the_true_and_full_penetrance_models() -> None:
    # Arrange
    dominant = scenario("dom3g_p07_f05")
    recessive = gd.BY_NAME["cousin_p09_f01"]

    # Act, Assert
    assert gd.model_table(dominant).splitlines() == [
        "Disease\t0.001\t0.05,0.7,0.7\ttrue",
        "Disease\t0.001\t0.0001,1,1\tfull",
    ]
    assert gd.model_table(recessive).splitlines() == [
        "Disease\t0.001\t0.01,0.01,0.9\ttrue",
        "Disease\t0.001\t0.0001,0.0001,1\tfull",
    ]


def test_merlin_tables_are_read_with_infinite_lods(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "p.tbl").write_text(
        "CHR\tPOS\tLABEL\tMODEL\tLOD\tALPHA\tHLOD\n"
        "1\t0.100\t10.0\ttrue\t-INF\t1\t0\n"
        "1\t0.103\t10.3\ttrue\t1.5\t1\t0\n"
        "1\t0.103\t10.3\tfull\t2.5\t1\t0\n"
    )
    (tmp_path / "n.tbl").write_text(
        "CHR\tPOS\tLABEL\tANALYSIS\tZSCORE\tDELTA\tLOD\tPVALUE\tExDELTA\tExLOD\tPVALUE\n"
        "na\tna\tna\tdisease [Pairs]\t-1\t0\t0\t0.5\t0\t0\t0.5\n"
        "1\t10.000\t10.000\tdisease [Pairs]\t1.0\t0.1\t0.4\t0.1\t0\t0\t0.1\n"
        "1\t10.300\t10.300\tdisease [Pairs]\t1.5\t0.1\t0.6\t0.1\t0\t0\t0.1\n"
        "1\t10.300\t10.300\tdisease [ALL]\t3.0\t0.1\t9.9\t0.1\t0\t0\t0.1\n"
    )

    # Act
    parametric = gd.read_parametric(tmp_path / "p.tbl")
    npl = gd.read_npl(tmp_path / "n.tbl")
    at_start = gd.curve_summary(parametric.filter(pl.col("model") == "true"), 10.0)
    far = gd.curve_summary(parametric.filter(pl.col("model") == "true"), 50.0)

    # Assert
    assert at_start["lod_at_locus"] == float("-inf")
    assert at_start["max_lod"] == 1.5 and at_start["max_cm"] == pytest.approx(10.3)
    assert far["lod_at_locus"] is None
    # The NPL table's POS is in cM already, the parametric table's in Morgans.
    assert npl["lod"].to_list() == [0.4, 0.6]
    at_locus = gd.curve_summary(npl, 10.3)
    assert at_locus["lod_at_locus"] == 0.6 and at_locus["max_cm"] == 10.3
    assert at_start["max_cm"] == pytest.approx(npl["cm"].max())


# --- plan ---------------------------------------------------------------------------


def test_plan_units_and_seeds() -> None:
    # Arrange
    reps = {s.name: 3 for s in gd.SCENARIOS}

    # Act
    plan = gd.build_plan(reps=reps)
    again = gd.build_plan(reps=reps)

    # Assert
    alt = [s for s in gd.SCENARIOS if s.kind == "alt"]
    null = [s for s in gd.SCENARIOS if s.kind == "null"]
    assert plan.height == 3 * len(alt) + 3 * 23 * len(null) + 3
    assert plan.equals(again)
    locus_chroms = plan.filter(pl.col("scenario") == alt[0].name)["chrom"].to_list()
    assert len(set(locus_chroms)) == 3 and "X" not in locus_chroms
    null_one = plan.filter((pl.col("scenario") == null[0].name) & (pl.col("rep") == 0))
    assert null_one["chrom"].to_list() == [*map(str, range(1, 23)), "X"]
    assert plan.filter(pl.col("chrom") == "all").height == 3


def test_plan_overrides_and_new_scenarios_keep_earlier_rows(tmp_path: Path) -> None:
    # Arrange
    before = [s for s in gd.SCENARIOS if s.family != "dom4g"]

    # Act
    full = gd.build_plan()
    old = gd.build_plan(before)
    exit_code = gd.main(
        ["plan", "--out", str(tmp_path / "p.tsv"), "--reps", "null_dom4g=2"]
    )
    small = pl.read_csv(
        tmp_path / "p.tsv", separator="\t", schema_overrides={"chrom": pl.String}
    )

    # Assert: dom4g rows come last, so the first rows are unchanged.
    assert full.head(old.height).equals(old)
    assert exit_code == 0
    assert small.filter(pl.col("scenario") == "null_dom4g")["rep"].n_unique() == 2
    assert not sim.DOMINANT_4GEN.simulate and sim.DOMINANT_3GEN.simulate


def test_default_cost_is_under_the_budget() -> None:
    # Arrange: minutes per unit from the Cost section of scripts/gene_drop.md. A dom4g
    # null unit is one chromosome of a 5 hour genome-wide replicate.
    minutes = {"alt": 10.0, "null": 3.5, "fault": 20.0}
    dom4g = {"alt": 13.0, "null": 5 * 60 / 23}
    scenarios = {s.name: s for s in gd.SCENARIOS}

    # Act
    plan = gd.build_plan()
    hours = (
        sum(
            (dom4g if scenarios[name].family == "dom4g" else minutes)[
                scenarios[name].kind
            ]
            for name in plan["scenario"]
        )
        / 60
    )

    # Assert: the doc's total is about 1,450 CPU hours, under the 2,000 budget.
    assert 1300 < hours < 1600
    assert hours < 2000


def test_a_result_file_appears_only_when_complete(tmp_path: Path) -> None:
    # Arrange
    target = tmp_path / "s" / "rep0000_chr1.linkage.tsv"

    # Act
    gd.write_rows(target, [linkage_rows()])

    # Assert: no partial file is left, and the result reads back.
    assert [p.name for p in target.parent.iterdir()] == [target.name]
    assert pl.read_csv(target, separator="\t").height == 1


# --- run checks ---------------------------------------------------------------------


def run_json(pairs: list[tuple[str, str]], flags: dict[str, str]) -> dict:
    ids = sim.DOMINANT_3GEN.typed_ids()
    return {
        "relatedness": {"flagged": [{"iid1": a, "iid2": b} for a, b in pairs]},
        "sex": [{"iid": i, "flag": flags.get(i)} for i in ids],
    }


def test_check_outcome_for_each_condition() -> None:
    # Arrange
    family = sim.DOMINANT_3GEN
    swap_run = run_json([("8", "9"), ("3", "4")], {})
    sex_run = run_json([], {family.sex_error or "": "recorded female, X looks male"})
    quiet = run_json([], {})

    # Act
    swap = gd.check_outcome("swap", family, swap_run)
    sex = gd.check_outcome("sex", family, sex_run)
    missed = gd.check_outcome("swap", family, run_json([("3", "4")], {}))
    alarm = gd.check_outcome("none", family, swap_run)
    ok = gd.check_outcome("none", family, quiet)

    # Assert
    assert swap["run_flag"] and sex["run_flag"] and alarm["run_flag"]
    assert not missed["run_flag"] and not ok["run_flag"]
    assert sex["sex_flags"] == 1 and swap["relatedness_pairs"] == 2
    json.dumps(swap)


# --- report -------------------------------------------------------------------------


def linkage_rows(**fields: object) -> dict:
    row = {
        "scenario": "s", "family": "dom3g", "kind": "alt", "rep": 0, "chrom": "1",
        "analysis": "parametric_true", "locus_cm": 10.0, "lod_at_locus": 1.0,
        "max_lod": 1.2, "max_cm": 10.0, "n_reruns": None, "n_gt15": None, "n_gt3": None,
    }  # fmt: skip
    return {**row, **fields}


def test_exclusion_table_counts_false_exclusions_and_power() -> None:
    # Arrange
    lods = [-3.0, -2.5, 0.0, 1.6, 3.5, float("-inf"), 2.0, 1.0, 0.5, 0.2]
    rows = pl.DataFrame(
        [linkage_rows(rep=i, lod_at_locus=v) for i, v in enumerate(lods)]
    )

    # Act
    table = rep.exclusion_table(rows).row(0, named=True)

    # Assert
    assert table["reps"] == 10 and table["excluded"] == 3
    assert table["false_exclusion"] == pytest.approx(0.3)
    assert table["power_1.5"] == pytest.approx(0.3)
    assert table["power_3"] == pytest.approx(0.1)
    assert table["pass"] is False
    assert table["false_exclusion_upper"] > 0.3


def test_null_table_pools_chromosomes_and_skips_incomplete_replicates() -> None:
    # Arrange
    chroms = [*map(str, range(1, 23)), "X"]
    rows = []
    for r in range(4):
        for c in chroms[: 23 if r < 3 else 10]:
            peak = 3.2 if (r == 0 and c == "7") else 0.5 + 0.1 * r
            rows.append(
                linkage_rows(
                    kind="null", rep=r, chrom=c, max_lod=peak, lod_at_locus=None
                )
            )
    # Act
    table = rep.null_table(pl.DataFrame(rows)).row(0, named=True)

    # Assert
    assert table["started"] == 4 and table["reps"] == 3
    assert table["above_3"] == 1 and table["above_1.5"] == 1
    assert table["share_3"] == pytest.approx(1 / 3)
    assert table["pass"] is False


def test_fault_table_compares_merlin_with_the_fault_free_run() -> None:
    # Arrange
    def row(r: int, condition: str, flag: bool, errors: int) -> dict:
        return {
            "scenario": "f", "rep": r, "condition": condition, "run_flag": flag,
            "relatedness_pairs": 0, "sex_flags": 0, "merlin_errors": errors,
            "mendel_flag": False, "mendel_target": 0, "mendel_control": 0,
        }  # fmt: skip

    faults = pl.DataFrame(
        [
            row(0, "none", False, 5), row(1, "none", False, 6),
            row(0, "swap", True, 5), row(1, "swap", False, 40),
            row(0, "sex", True, 5), row(1, "sex", False, 6),
        ]
    )  # fmt: skip

    # Act
    table = rep.fault_table(faults).sort("condition")
    by = {r["condition"]: r for r in table.iter_rows(named=True)}

    # Assert
    assert by["swap"]["relatedness_or_sex"] == 1 and by["swap"]["merlin"] == 1
    assert by["swap"]["either"] == 2 and by["swap"]["pass"] is True
    assert by["sex"]["either"] == 1 and by["sex"]["pass"] is False
    assert by["none"]["pass"] is None


def test_merlin_simulation_table_and_verdict() -> None:
    # Arrange
    rows = pl.DataFrame(
        [
            linkage_rows(analysis="merlin_sim_true", n_reruns=25, n_gt15=5, n_gt3=0),
            linkage_rows(
                analysis="merlin_sim_true", rep=1, n_reruns=25, n_gt15=0, n_gt3=0
            ),
        ]
    )

    # Act
    table = rep.merlin_simulation_table(rows).row(0, named=True)

    # Assert
    assert table["reruns"] == 50 and table["share_above_1.5"] == pytest.approx(0.1)
    assert rep.verdict(pl.DataFrame({"pass": [True, None]})) is True
    assert rep.verdict(pl.DataFrame({"pass": [True, False]})) is False
    assert rep.verdict(pl.DataFrame()) is None


def test_report_writes_markdown_and_tsv(tmp_path: Path) -> None:
    # Arrange
    results = tmp_path / "results" / "dom3g_p09_f01"
    results.mkdir(parents=True)
    rows = [
        linkage_rows(scenario="dom3g_p09_f01", rep=i, lod_at_locus=1.0 + i)
        for i in range(5)
    ]
    pl.DataFrame(rows).write_csv(results / "rep0000_chr1.linkage.tsv", separator="\t")
    plan = pl.DataFrame(
        {"scenario": ["dom3g_p09_f01"] * 5, "rep": [*range(5)], "chrom": ["1"] * 5}
    )
    plan.write_csv(tmp_path / "plan.tsv", separator="\t")

    # Act
    status = rep.report(tmp_path / "results", tmp_path / "plan.tsv", tmp_path / "out")

    # Assert
    text = (tmp_path / "out" / "report.md").read_text()
    assert status == 0 and "Overall: PASS" in text
    assert "| dom3g_p09_f01 | 5 | 5 | PASS |" in text
    summary = pl.read_csv(tmp_path / "out" / "summary.tsv", separator="\t")
    assert {"section", "scenario", "metric", "value"} <= set(summary.columns)


def test_report_is_incomplete_when_a_planned_design_has_no_results(
    tmp_path: Path,
) -> None:
    # Arrange: passing alternative results, but a fault design that never ran.
    results = tmp_path / "results" / "dom3g_p09_f01"
    results.mkdir(parents=True)
    rows = [linkage_rows(scenario="dom3g_p09_f01", rep=i) for i in range(3)]
    pl.DataFrame(rows).write_csv(results / "all.linkage.tsv", separator="\t")
    plan = pl.DataFrame(
        {
            "scenario": ["dom3g_p09_f01"] * 3 + ["fault_dom3g"] * 2,
            "rep": [0, 1, 2, 0, 1],
            "chrom": ["1"] * 3 + ["all"] * 2,
        }
    )
    plan.write_csv(tmp_path / "plan.tsv", separator="\t")

    # Act
    status = rep.report(tmp_path / "results", tmp_path / "plan.tsv", tmp_path / "out")

    # Assert
    text = (tmp_path / "out" / "report.md").read_text()
    assert status == 1 and "Overall: INCOMPLETE" in text
    assert "| fault_dom3g | 2 | 0 | FAIL |" in text
    assert (
        rep.overall(True, False) == "INCOMPLETE" and rep.overall(True, True) == "PASS"
    )


def test_wilson_upper_matches_known_values() -> None:
    # Arrange, Act, Assert: 0 of 200 has an upper bound of about 1.9 percent.
    assert rep.wilson_upper(0, 200) == pytest.approx(0.0189, abs=0.0005)
    assert rep.wilson_upper(5, 10) == pytest.approx(0.7634, abs=0.001)


def test_mendel_route_needs_a_count_that_stands_out_from_the_control() -> None:
    # Arrange
    family = sim.DOMINANT_3GEN
    control = {"8": 2, "11": 3, "9": 1}

    # Act
    swap = gd.mendel_outcome("swap", family, {"8": 400, "11": 3}, control)
    weak = gd.mendel_outcome("swap", family, {"8": 15, "11": 3}, control)
    noisy = gd.mendel_outcome("swap", family, {"8": 30, "11": 3}, {"8": 10})
    sex = gd.mendel_outcome("sex", family, {"9": 90}, control)
    none = gd.mendel_outcome("none", family, {"9": 900}, control)

    # Assert
    assert swap == {"mendel_flag": True, "mendel_target": 400, "mendel_control": 2}
    assert not weak["mendel_flag"] and not noisy["mendel_flag"]
    assert sex["mendel_flag"] and not none["mendel_flag"]


def test_mendel_counts_read_na_as_zero(tmp_path: Path) -> None:
    # Arrange
    (tmp_path / "MendelErrorsPerSample.txt").write_text(
        "FID\tIID\tME_Freq\tME_Rate\tChecks_Conducted\n"
        "F\t3\tna\tna\tnone\nF\t8\t41\t1e-2\tautosome\n"
    )

    # Act
    counts = gd.read_mendel_counts(tmp_path)

    # Assert
    assert counts == {"3": 0, "8": 41}


def test_panel_x_has_its_own_path_and_maps_come_in_pairs(tmp_path: Path) -> None:
    # Arrange
    args = argparse.Namespace(
        panel_template="/p/chr{chrom}.vcf.gz",
        panel_x=None,
        map_mat=tmp_path / "m",
        map_pat=None,
    )

    # Act, Assert
    assert gd.panel_path(args, "7") == Path("/p/chr7.vcf.gz")
    with pytest.raises(SystemExit, match="--panel-x"):
        gd.panel_path(args, "X")
    args.panel_x = Path("/p/chrX.v2.vcf.gz")
    assert gd.panel_path(args, "X") == Path("/p/chrX.v2.vcf.gz")
    with pytest.raises(SystemExit, match="both"):
        gd.explicit_maps(args, "1")


def test_a_failed_unit_leaves_no_work_folder(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    def broken(
        s: gd.Scenario, r: int, chrom: str, args: argparse.Namespace
    ) -> list[dict]:
        gd.work_folder(args, s, r, chrom).mkdir(parents=True)
        raise KeyError("boom")

    monkeypatch.setattr(gd, "run_linkage_row", broken)
    gd.build_plan(reps={s.name: 1 for s in gd.SCENARIOS}).write_csv(
        tmp_path / "plan.tsv", separator="\t"
    )
    args = argparse.Namespace(
        plan=tmp_path / "plan.tsv", first=0, count=1, out=tmp_path, keep_work=False
    )

    # Act
    failed = gd.run_rows(args)

    # Assert
    assert failed == 1 and not list((tmp_path / "work").glob("*/*"))


def test_run_rows_writes_results_and_skips_finished_units(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    calls: list[tuple[str, int, str]] = []

    def fake(
        s: gd.Scenario, r: int, chrom: str, args: argparse.Namespace
    ) -> list[dict]:
        calls.append((s.name, r, chrom))
        return [linkage_rows(scenario=s.name, rep=r, chrom=chrom)]

    monkeypatch.setattr(gd, "run_linkage_row", fake)
    plan = gd.build_plan(reps={s.name: 2 for s in gd.SCENARIOS})
    plan.write_csv(tmp_path / "plan.tsv", separator="\t")
    args = argparse.Namespace(
        plan=tmp_path / "plan.tsv", first=0, count=3, out=tmp_path, keep_work=False
    )

    # Act
    failed = gd.run_rows(args)
    gd.run_rows(args)

    # Assert
    assert failed == 0 and len(calls) == 3
    assert len(list((tmp_path / "results").glob("*/*.linkage.tsv"))) == 3


def test_run_rows_counts_a_failed_unit_and_goes_on(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # Arrange
    def broken(*_: object) -> list[dict]:
        raise pl.exceptions.NoDataError("empty table")

    monkeypatch.setattr(gd, "run_linkage_row", broken)
    gd.build_plan(reps={s.name: 1 for s in gd.SCENARIOS}).write_csv(
        tmp_path / "plan.tsv", separator="\t"
    )
    args = argparse.Namespace(
        plan=tmp_path / "plan.tsv", first=0, count=2, out=tmp_path, keep_work=False
    )

    # Act
    failed = gd.run_rows(args)

    # Assert
    assert failed == 2


@pytest.mark.skipif(shutil.which("merlin") is None, reason="MERLIN is not on PATH")
def test_fault_row_flags_a_sex_error_and_not_the_control(
    prepared: Path, tmp_path: Path
) -> None:
    # Arrange
    args = argparse.Namespace(
        data=prepared,
        out=tmp_path,
        pop="EUR",
        thin=1,
        keep_work=False,
        chroms=("1", "X"),
    )

    # Act
    rows = gd.run_fault_row(gd.BY_NAME["fault_dom3g"], 0, args)

    # Assert
    by = {r["condition"]: r for r in rows}
    assert set(by) == {"none", "swap", "sex"}
    assert by["sex"]["run_flag"] and not by["none"]["run_flag"]
    assert all(isinstance(r["merlin_errors"], int) for r in rows)


def eagle_map(path: Path, chroms: list[str], rate: float) -> None:
    lines = ["chr position COMBINED_rate(cM/Mb) Genetic_Map(cM)"]
    for c in chroms:
        lines += [f"chr{c} 1 {rate} 0.0", f"chr{c} 200000000 {rate} {200 * rate}"]
    path.write_text("\n".join(lines) + "\n")


def test_prepare_with_maps_reads_only_the_maternal_map_on_x(
    prepared: Path, tmp_path: Path
) -> None:
    # Arrange: the paternal deCODE map has no X.
    root = prepared.parent
    eagle_map(tmp_path / "mat.txt", ["1", "X"], 1.2)
    eagle_map(tmp_path / "pat.txt", ["1"], 0.8)
    args = argparse.Namespace(
        chrom="X",
        panel_template=str(root / "panel.chr{chrom}.vcf"),
        samples=root / "samples.txt",
        population="CEU",
        max_samples=100,
        annotation=root / "annot.tsv.gz",
        map_mat=tmp_path / "mat.txt",
        panel_x=root / "panel.chrX.vcf",
        map_pat=tmp_path / "pat.txt",
        out=tmp_path / "data",
    )

    # Act
    gd.prepare(args)
    args.chrom = "1"
    gd.prepare(args)

    # Assert
    x, one = (
        gd.load_chrom(tmp_path / "data", "X"),
        gd.load_chrom(tmp_path / "data", "1"),
    )
    assert x.maps.female[-1] > x.maps.average[-1] * 0.9
    assert one.maps.male[-1] < one.maps.female[-1]


def test_prepare_x_without_maps_ignores_an_na_male_column(
    prepared: Path, tmp_path: Path
) -> None:
    # Arrange: the fixture annotation has NA in cm_male on every X row, as the real one.
    root = prepared.parent
    args = argparse.Namespace(
        chrom="X",
        panel_template=str(root / "panel.chr{chrom}.vcf"),
        panel_x=root / "panel.chrX.vcf",
        samples=root / "samples.txt",
        population="CEU",
        max_samples=100,
        annotation=root / "annot.tsv.gz",
        map_mat=None,
        map_pat=None,
        out=tmp_path / "data",
    )

    # Act
    gd.prepare(args)

    # Assert: the female map (rate 1.2) is used, and the male map equals it.
    x = gd.load_chrom(tmp_path / "data", "X")
    assert x.maps.female[-1] > x.maps.average[-1]
    assert np.array_equal(x.maps.male, x.maps.female)


def test_sex_error_is_not_credited_when_the_control_already_flagged_it() -> None:
    # Arrange
    family = sim.DOMINANT_3GEN
    flag = {family.sex_error or "": "sex flag"}
    run = run_json([], flag)

    # Act
    new = gd.check_outcome("sex", family, run, run_json([], {}))
    old = gd.check_outcome("sex", family, run, run)

    # Assert
    assert new["run_flag"] and not old["run_flag"]


def test_swap_ignores_pairs_the_fault_free_run_already_flagged() -> None:
    # Arrange
    family = sim.DOMINANT_3GEN
    swap = family.swap or ("", "")
    control = run_json([(swap[0], "9")], {})
    run = run_json([(swap[0], "9")], {})
    both = run_json([(swap[0], "9"), (swap[1], "3")], {})

    # Act
    old = gd.check_outcome("swap", family, run, control)
    new = gd.check_outcome("swap", family, both, control)

    # Assert
    assert not old["run_flag"] and new["run_flag"]


def test_founder_rows_never_repeat_a_haplotype_even_with_a_tight_panel() -> None:
    # Arrange: dom3g on X uses 6 labels (two male founders have one).
    family = sim.DOMINANT_3GEN

    # Act
    drawn = [
        sim.founder_rows(np.random.default_rng(s), family, "X", 6) for s in range(20)
    ]

    # Assert
    used = [0, 2, 3, 4, 5, 6]  # founder 1 male, 2 female, 4 female, 6 male
    assert all(len(set(r[used])) == 6 for r in drawn)


def test_unreadable_replicates_are_counted_and_fail_a_scenario_without_data() -> None:
    # Arrange
    rows = pl.DataFrame(
        [linkage_rows(rep=i, lod_at_locus=None) for i in range(3)]
        + [linkage_rows(scenario="t", rep=i, lod_at_locus=2.0) for i in range(3)]
        + [linkage_rows(scenario="t", rep=3, lod_at_locus=None)]
    )

    # Act
    table = rep.exclusion_table(rows).sort("scenario")

    # Assert
    empty, partial = table.row(0, named=True), table.row(1, named=True)
    assert empty["unread"] == 3 and empty["pass"] is False
    assert partial["unread"] == 1 and partial["pass"] is True
    assert partial["power_1.5"] == 0.75  # unread counts as not reaching it
    assert partial["false_exclusion"] == 0.0  # over the three readable
