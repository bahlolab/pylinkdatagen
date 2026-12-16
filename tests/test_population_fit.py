"""Population fit report: which annotation population best matches the family."""

import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from builders import markers_from, vcf_header
from test_run import AUTOSOMAL, make_inputs, run_args
from typer.testing import CliRunner

from pylinkdatagen.cli import app
from pylinkdatagen.io import pedigree as ped_io
from pylinkdatagen.io.pedigree import build_pedigree
from pylinkdatagen.model import MISSING, Genotypes, SampleMap
from pylinkdatagen.population_fit import (
    FIT_GAP_WARNING,
    MIN_COVERAGE,
    MIN_FIT_MARKERS,
    NO_MARKERS,
    OK,
    POPULATION_FIT_TABLE,
    fit_individuals,
    fit_rows,
    fit_status,
    fit_warning,
    jackknife_se,
    population_fit,
)
from pylinkdatagen.resources.build import BuildInfo, build_annotation, write_annotation

SITES = 2_000
SEED = 75
FAMILY = "F P1 0 0 1 1\nF P2 0 0 2 1\nF C1 P1 P2 1 2\nF C2 P1 P2 2 2\n"
FAMILY_IDS = ("P1", "P2", "C1", "C2")
CONTINENTS = 0.1
"""Balding-Nichols F of populations from different continents."""
NEIGHBOURS = 0.003
"""Balding-Nichols F of neighbouring populations of one continent."""
COMMON = (0.05, 0.95)
"""Range of ancestral allele-B frequencies, all common."""
RARE = (0.01, 0.2)
"""Range of ancestral allele-B frequencies for a panel dominated by rarer alleles."""


def population_frequencies(
    rng: np.random.Generator,
    divergence: float = CONTINENTS,
    sites: int = SITES,
    ancestral_range: tuple[float, float] = COMMON,
) -> dict[str, np.ndarray]:
    """Allele-B frequencies of two populations diverged from a common ancestor."""
    ancestral = rng.uniform(*ancestral_range, sites)
    shape = (1 - divergence) / divergence
    return {
        pop: rng.beta(ancestral * shape, (1 - ancestral) * shape)
        for pop in ("POPA", "POPB")
    }


def family_calls(rng: np.random.Generator, freq: np.ndarray) -> np.ndarray:
    """Calls of two founders drawn from `freq` and their two children, by site."""
    sites = freq.size
    founders = (rng.random((sites, 4)) < freq[:, None]).astype(np.int64)
    children = [
        founders[np.arange(sites), rng.integers(0, 2, sites)]
        + founders[np.arange(sites), 2 + rng.integers(0, 2, sites)]
        for _ in range(2)
    ]
    parents = [founders[:, :2].sum(axis=1), founders[:, 2:].sum(axis=1)]
    return np.column_stack([*parents, *children]).astype(np.int64)


def family_pedigree(text: str = FAMILY) -> pl.DataFrame:
    rows = [line.split() for line in text.splitlines()]
    return pl.DataFrame(
        rows, schema=dict.fromkeys(ped_io.COLUMNS, pl.String), orient="row"
    )


def fit_inputs(
    chosen: str,
    divergence: float = CONTINENTS,
    sites: int = SITES,
    ancestral_range: tuple[float, float] = COMMON,
    chrom: str = "1",
) -> dict:
    """Markers, genotypes and pedigree for a family drawn from POPA."""
    rng = np.random.default_rng(SEED)
    freqs = population_frequencies(rng, divergence, sites, ancestral_range)
    calls = family_calls(rng, freqs["POPA"])
    markers = markers_from(
        {
            "id": [f"rs{i}" for i in range(sites)],
            "chrom": [chrom] * sites,
            "pos": list(range(1, sites + 1)),
            **{p: f.tolist() for p, f in freqs.items()},
        }
    )
    genotypes = Genotypes(
        marker_ids=pl.Series([str(i) for i in range(sites)]),
        sample_ids=tuple(("F", iid) for iid in FAMILY_IDS),
        calls=calls,
    )
    return {
        "markers": markers,
        "genotypes": genotypes,
        "pedigree": build_pedigree(family_pedigree()),
        "samples": SampleMap(columns=(1, 2, 3, 4)),
        "populations": ("POPA", "POPB"),
        "chosen": chosen,
        "usable_sites": sites,
    }


def variant_only(inputs: dict) -> dict:
    """`inputs` as a variant-only VCF gives them: sites without ALT carriers gone."""
    calls = inputs["genotypes"].calls
    keep = (calls > 0).any(axis=1)
    markers = inputs["markers"]
    genotypes = inputs["genotypes"].take(np.flatnonzero(keep))
    frame = markers.frame.filter(pl.Series(keep))
    return inputs | {"markers": markers.with_frame(frame), "genotypes": genotypes}


def test_founders_from_one_population_rank_it_first() -> None:
    # Arrange
    inputs = fit_inputs(chosen="POPA")

    # Act
    fit = population_fit(**inputs)

    # Assert
    assert fit.status == OK
    assert fit.best == "POPA"
    assert [s.population for s in fit.scores] == ["POPA", "POPB"]
    first, second = (s.correlation for s in fit.scores)
    assert first is not None and second is not None
    assert first > second
    assert fit.individuals == ("F P1", "F P2")
    assert fit.stand_ins == ()
    assert fit.coverage == {"F P1": 1.0, "F P2": 1.0}
    assert fit.markers == SITES
    assert fit.genotypes == 2 * SITES
    assert fit_warning(fit) is None


def test_the_other_population_is_a_poor_fit() -> None:
    # Arrange
    fit = population_fit(**fit_inputs(chosen="POPB"))

    # Act
    message = fit_warning(fit)

    # Assert
    assert message is not None
    assert "--pop POPB fits the founders worse than POPA" in message
    assert fit.gap is not None and fit.gap > FIT_GAP_WARNING
    assert fit.gap_se is not None and fit.gap > 2 * fit.gap_se


def test_a_neighbouring_population_is_not_a_poor_fit() -> None:
    # Arrange
    inputs = fit_inputs(chosen="POPB", divergence=NEIGHBOURS)

    # Act
    fit = population_fit(**inputs)

    # Assert
    assert fit.gap is not None and 0 < fit.gap < FIT_GAP_WARNING
    assert fit_warning(fit) is None


def test_variant_only_calls_are_not_reliable() -> None:
    # Arrange
    inputs = variant_only(fit_inputs(chosen="POPB", ancestral_range=RARE))

    # Act
    fit = population_fit(**inputs)

    # Assert
    assert fit.status.startswith("not reliable: low call coverage (0.")
    assert max(fit.coverage.values()) < MIN_COVERAGE
    assert fit_warning(fit) is None


def test_too_few_markers_do_not_warn() -> None:
    # Arrange
    inputs = fit_inputs(chosen="POPB", sites=MIN_FIT_MARKERS // 2)

    # Act
    fit = population_fit(**inputs)

    # Assert
    assert fit.status == f"too few markers ({MIN_FIT_MARKERS // 2} < {MIN_FIT_MARKERS})"
    assert fit.gap is not None and fit.gap > FIT_GAP_WARNING
    assert fit_warning(fit) is None


def test_a_gap_within_its_noise_does_not_warn() -> None:
    # Arrange
    fit = population_fit(**fit_inputs(chosen="POPB"))
    noisy = replace(fit, gap=2 * FIT_GAP_WARNING, gap_se=FIT_GAP_WARNING)

    # Act
    message = fit_warning(noisy)

    # Assert
    assert message is None


def test_jackknife_with_one_row_per_block_is_the_standard_error() -> None:
    # Arrange
    rng = np.random.default_rng(SEED)
    diffs = rng.normal(0.1, 1.0, 50)
    counts = np.ones(50)

    # Act
    se = jackknife_se(diffs, counts, blocks=50)

    # Assert
    assert se == pytest.approx(diffs.std(ddof=1) / np.sqrt(50))


def test_only_x_markers_record_a_skip_reason() -> None:
    # Arrange
    inputs = fit_inputs(chosen="POPA", chrom="X")

    # Act
    fit = population_fit(**inputs)

    # Assert
    assert fit.status == NO_MARKERS
    assert fit.best is None
    assert fit.markers == 0
    assert all(s.mean_log_likelihood is None for s in fit.scores)


def test_a_sparse_population_is_left_out_of_the_comparison() -> None:
    # Arrange
    inputs = fit_inputs(chosen="POPA")
    frame = inputs["markers"].frame
    sparse = pl.when(pl.int_range(pl.len()) < 10).then(pl.col("POPB"))
    inputs["markers"] = inputs["markers"].with_frame(
        frame.with_columns(sparse.alias("POPC"))
    )
    inputs["populations"] = ("POPA", "POPB", "POPC")

    # Act
    fit = population_fit(**inputs)

    # Assert
    assert fit.markers == SITES
    assert [s.population for s in fit.scores] == ["POPA", "POPB", "POPC"]
    excluded = fit.scores[2]
    assert excluded.mean_log_likelihood is None
    assert excluded.note == f"left out: frequencies at 10 of {SITES} markers"


def test_annotation_frequencies_must_be_of_allele_b() -> None:
    # Arrange
    inputs = fit_inputs(chosen="POPA")
    inputs["markers"] = replace(inputs["markers"], freq_allele="A")

    # Act, Assert
    with pytest.raises(ValueError, match="allele B"):
        population_fit(**inputs)


def test_untyped_founders_are_replaced_by_the_first_typed_individual() -> None:
    # Arrange
    samples = SampleMap(columns=(0, 0, 1, 2))
    frame = family_pedigree()

    # Act
    columns, stand_ins = fit_individuals(build_pedigree(frame), samples)

    # Assert
    assert columns == (0,)
    assert stand_ins == (2,)


def test_families_with_typed_founders_use_only_them() -> None:
    # Arrange
    text = FAMILY + "G Q1 0 0 1 1\nG Q2 0 0 2 1\nG Q3 Q1 Q2 1 2\n"
    samples = SampleMap(columns=(1, 0, 2, 3, 0, 0, 4))

    # Act
    columns, stand_ins = fit_individuals(build_pedigree(family_pedigree(text)), samples)

    # Assert
    assert columns == (0, 3)
    assert stand_ins == (6,)


def test_fit_rows_are_autosomal_and_evenly_spaced() -> None:
    # Arrange
    markers = markers_from(
        {
            "id": [f"rs{i}" for i in range(10)],
            "chrom": ["1"] * 8 + ["X", "1"],
            "pos": list(range(10)),
        }
    )

    # Act
    rows = fit_rows(markers, limit=3)

    # Assert
    assert rows.tolist() == [0, 4, 9]


def test_fit_rows_do_not_depend_on_the_order_of_the_annotation() -> None:
    # Arrange: the same ten markers, listed in two orders
    ids = [f"rs{i}" for i in range(10)]
    columns = {"id": ids, "chrom": ["1"] * 10, "pos": [5, 5, 5, 6, 7, 8, 9, 10, 11, 12]}
    forward = markers_from(columns)
    order = [2, 0, 1, 9, 8, 7, 6, 5, 4, 3]
    shuffled = markers_from({k: [v[i] for i in order] for k, v in columns.items()})

    # Act
    chosen = fit_rows(forward, limit=4).tolist()
    chosen_shuffled = fit_rows(shuffled, limit=4).tolist()

    # Assert
    assert [ids[i] for i in chosen] == [
        shuffled.frame["id"][i] for i in chosen_shuffled
    ]


def test_missing_calls_are_not_counted() -> None:
    # Arrange
    inputs = fit_inputs(chosen="POPA")
    calls = inputs["genotypes"].calls.copy()
    calls[: SITES // 10, 0] = MISSING
    inputs["genotypes"] = Genotypes(
        inputs["genotypes"].marker_ids, inputs["genotypes"].sample_ids, calls
    )

    # Act
    fit = population_fit(**inputs)

    # Assert
    assert fit.genotypes == 2 * SITES - SITES // 10
    assert fit.coverage["F P1"] == pytest.approx(0.9)
    assert fit.best == "POPA"


def test_coverage_ignores_x_calls() -> None:
    # Arrange
    inputs = fit_inputs(chosen="POPA")
    x_rows = SITES // 4
    markers = inputs["markers"]
    chrom = ["X"] * x_rows + ["1"] * (SITES - x_rows)
    inputs["markers"] = markers.with_frame(
        markers.frame.with_columns(pl.Series("chrom", chrom))
    )
    calls = inputs["genotypes"].calls.copy()
    calls[:x_rows, 0] = MISSING
    inputs["genotypes"] = Genotypes(
        inputs["genotypes"].marker_ids, inputs["genotypes"].sample_ids, calls
    )
    inputs["usable_sites"] = SITES - x_rows

    # Act
    fit = population_fit(**inputs)

    # Assert
    assert fit.coverage["F P1"] == pytest.approx(1.0)
    assert fit.status == OK


def write_family_vcf(path: Path, sites: pl.DataFrame, calls: np.ndarray) -> None:
    header = vcf_header(FAMILY_IDS, contigs=(("chr1", 248_956_422),))
    records = [
        f"chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t"
        + "\t".join(f"{['0/0', '0/1', '1/1'][g]}:30:99" for g in row)
        for pos, row in zip(sites["pos"].to_list(), calls, strict=True)
    ]
    path.write_text(header + "\n".join(records) + "\n")


def cli_inputs(tmp_path: Path) -> dict[str, Path]:
    rng = np.random.default_rng(SEED)
    freqs = population_frequencies(rng)
    calls = family_calls(rng, freqs["POPA"])
    pos = [1_000 * (i + 1) for i in range(SITES)]
    sites = pl.DataFrame(
        {
            "chrom": ["chr1"] * SITES,
            "pos": pos,
            "id": ["."] * SITES,
            "ref": ["A"] * SITES,
            "alt": ["G"] * SITES,
            **{pop: np.round(f, 4) for pop, f in freqs.items()},
        }
    )
    # 1 cM per site: the calls are drawn independently at each site.
    genetic_map = pl.DataFrame(
        {"chrom": ["1", "1"], "pos": [0, 3_000_000], "cm": [0.0, 3_000.0]}
    )
    annot = tmp_path / "annot.tsv.gz"
    write_annotation(
        annot,
        build_annotation(sites, genetic_map),
        BuildInfo("GRCh38", "test", "test", "test", "test"),
    )
    vcf = tmp_path / "family.vcf"
    write_family_vcf(vcf, sites, calls)
    ped = tmp_path / "fam.ped"
    ped.write_text(FAMILY)
    return {"annot": annot, "vcf": vcf, "ped": ped, "out": tmp_path / "out"}


def test_run_reports_population_fit(tmp_path: Path) -> None:
    # Arrange
    paths = cli_inputs(tmp_path)
    args = [
        "run",
        "--ped", str(paths["ped"]),
        "--vcf", str(paths["vcf"]),
        "--annot", str(paths["annot"]),
        "--pop", "POPB",
        "--out", str(paths["out"]),
    ]  # fmt: skip

    # Act
    result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 0, result.output
    assert "Warning: --pop POPB fits the founders worse than POPA" in result.stderr
    summary = json.loads((paths["out"] / "run.json").read_text())
    fit = summary["population_fit"]
    assert (fit["chosen"], fit["best"], fit["status"]) == ("POPB", "POPA", OK)
    assert fit["gap"] > FIT_GAP_WARNING
    assert fit["gap_se"] > 0
    assert [s["population"] for s in fit["scores"]] == ["POPA", "POPB"]
    table = pl.read_csv(paths["out"] / POPULATION_FIT_TABLE, separator="\t")
    assert table.columns == [
        "rank",
        "population",
        "mean_log_likelihood",
        "gap",
        "gap_se",
        "correlation",
        "chosen",
        "status",
    ]
    assert table["population"].to_list() == ["POPA", "POPB"]
    assert table["chosen"].to_list() == ["no", "yes"]
    assert table["gap"][0] == 0
    assert table["status"].to_list() == [OK, OK]


def test_run_fits_only_markers_kept_by_the_mendel_check(tmp_path: Path) -> None:
    # Arrange
    inputs = make_inputs(tmp_path)

    # Act
    result = CliRunner().invoke(app, run_args(inputs))

    # Assert
    assert result.exit_code == 0, result.output
    summary = json.loads((inputs["out"] / "run.json").read_text())
    assert summary["population_fit"]["markers"] == AUTOSOMAL - 1
    assert summary["population_fit"]["status"].startswith("too few markers")


def test_fit_status_names_the_first_individual_on_a_tie_in_coverage() -> None:
    # Arrange: two founders at the same low coverage, the later one first alphabetically.
    coverage = {"F Z": 0.5, "F A": 0.5, "F M": 0.9}

    # Act
    status = fit_status(5000, coverage)

    # Assert: the pedigree's order decides, not the names.
    assert status == "not reliable: low call coverage (0.50 in F Z)"
