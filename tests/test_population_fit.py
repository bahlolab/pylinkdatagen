"""Population fit report: which annotation population best matches the family."""

import json
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from builders import markers_from, vcf_header
from typer.testing import CliRunner

from pylinkdatagen.cli import app
from pylinkdatagen.io import pedigree as ped_io
from pylinkdatagen.io.pedigree import build_pedigree
from pylinkdatagen.model import MISSING, Genotypes, SampleMap
from pylinkdatagen.population_fit import (
    FIT_GAP_WARNING,
    POPULATION_FIT_TABLE,
    PopulationFitWarning,
    fit_individuals,
    fit_rows,
    population_fit,
    warn_poor_fit,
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


def population_frequencies(
    rng: np.random.Generator, divergence: float = CONTINENTS
) -> dict[str, np.ndarray]:
    """Allele-B frequencies of two populations diverged from a common ancestor."""
    ancestral = rng.uniform(0.05, 0.95, SITES)
    shape = (1 - divergence) / divergence
    return {
        pop: rng.beta(ancestral * shape, (1 - ancestral) * shape)
        for pop in ("POPA", "POPB")
    }


def family_calls(rng: np.random.Generator, freq: np.ndarray) -> np.ndarray:
    """Calls of two founders drawn from `freq` and their two children, by site."""
    founders = (rng.random((SITES, 4)) < freq[:, None]).astype(np.int64)
    children = [
        founders[np.arange(SITES), rng.integers(0, 2, SITES)]
        + founders[np.arange(SITES), 2 + rng.integers(0, 2, SITES)]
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
    chosen: str, pedigree: str = FAMILY, divergence: float = CONTINENTS
) -> dict:
    """Markers, genotypes and pedigree for a family drawn from POPA."""
    rng = np.random.default_rng(SEED)
    freqs = population_frequencies(rng, divergence)
    calls = family_calls(rng, freqs["POPA"])
    markers = markers_from(
        {
            "chrom": ["1"] * SITES,
            "pos": list(range(1, SITES + 1)),
            **{p: f.tolist() for p, f in freqs.items()},
        }
    )
    frame = family_pedigree(pedigree)
    genotypes = Genotypes(
        marker_ids=pl.Series([str(i) for i in range(SITES)]),
        sample_ids=tuple(("F", iid) for iid in FAMILY_IDS),
        calls=calls,
    )
    return {
        "markers": markers,
        "genotypes": genotypes,
        "pedigree": build_pedigree(frame),
        "samples": SampleMap(columns=(1, 2, 3, 4)),
        "populations": ("POPA", "POPB"),
        "chosen": chosen,
    }


def test_founders_from_one_population_rank_it_first() -> None:
    # Arrange
    inputs = fit_inputs(chosen="POPA")

    # Act
    fit = population_fit(**inputs)

    # Assert
    assert fit.best == "POPA"
    assert [s.population for s in fit.scores] == ["POPA", "POPB"]
    first, second = (s.correlation for s in fit.scores)
    assert first is not None and second is not None
    assert first > second
    assert fit.individuals == ("F P1", "F P2")
    assert fit.stand_ins == ()
    assert fit.markers == SITES
    assert fit.genotypes == 2 * SITES
    assert not fit.poor_fit


def test_the_other_population_is_a_poor_fit() -> None:
    # Arrange
    fit = population_fit(**fit_inputs(chosen="POPB"))

    # Act
    with pytest.warns(PopulationFitWarning, match="POPB fits .* worse than POPA"):
        warn_poor_fit(fit)

    # Assert
    assert fit.best == "POPA"
    assert fit.gap is not None and fit.gap > FIT_GAP_WARNING
    assert fit.poor_fit


def test_a_neighbouring_population_is_not_a_poor_fit() -> None:
    # Arrange
    inputs = fit_inputs(chosen="POPB", divergence=NEIGHBOURS)

    # Act
    fit = population_fit(**inputs)

    # Assert
    assert fit.gap is not None and 0 < fit.gap < FIT_GAP_WARNING
    assert not fit.poor_fit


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


def test_fit_rows_are_autosomal_with_every_frequency_and_evenly_spaced() -> None:
    # Arrange
    markers = markers_from(
        {
            "chrom": ["1"] * 8 + ["X", "1"],
            "pos": list(range(10)),
            "POPA": [0.1] * 9 + [None],
            "POPB": [0.2] * 10,
        }
    )

    # Act
    rows = fit_rows(markers, ("POPA", "POPB"), limit=3)

    # Assert
    assert rows.tolist() == [0, 4, 7]


def test_missing_calls_are_not_counted() -> None:
    # Arrange
    inputs = fit_inputs(chosen="POPA")
    calls = inputs["genotypes"].calls.copy()
    calls[: SITES // 2, 0] = MISSING
    inputs["genotypes"] = Genotypes(
        inputs["genotypes"].marker_ids, inputs["genotypes"].sample_ids, calls
    )

    # Act
    fit = population_fit(**inputs)

    # Assert
    assert fit.genotypes == 2 * SITES - SITES // 2
    assert fit.best == "POPA"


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
    genetic_map = pl.DataFrame(
        {"chrom": ["1", "1"], "pos": [0, 3_000_000], "cm": [0.0, 30.0]}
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
    with pytest.warns(PopulationFitWarning, match="POPB"):
        result = CliRunner().invoke(app, args)

    # Assert
    assert result.exit_code == 0, result.output
    summary = json.loads((paths["out"] / "run.json").read_text())
    fit = summary["population_fit"]
    assert (fit["chosen"], fit["best"]) == ("POPB", "POPA")
    assert fit["gap"] > FIT_GAP_WARNING
    assert [s["population"] for s in fit["scores"]] == ["POPA", "POPB"]
    table = pl.read_csv(paths["out"] / POPULATION_FIT_TABLE, separator="\t")
    assert table.columns == [
        "rank",
        "population",
        "mean_log_likelihood",
        "gap",
        "correlation",
        "chosen",
    ]
    assert table["population"].to_list() == ["POPA", "POPB"]
    assert table["chosen"].to_list() == ["no", "yes"]
    assert table["gap"][0] == 0
