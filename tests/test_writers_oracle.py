"""MERLIN and PLINK writer outputs compared with the r997-tiebreak oracle.

Marker selection and the Mendel checks are not ported here, so each scenario takes
its selected markers from the oracle's own `selectedSNPs.txt` and the chromosomes
holding markers before selection from `orderedSNPs.txt`. The one genotype change
r997 makes outside the Mendel actions, wiping heterozygous X calls of males, is
applied here; scenarios with `-MendelErrors removeSNPs` drop those markers anyway.
"""

import dataclasses
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from test_readers_oracle import (
    DATA,
    RUNS,
    SCENARIOS,
    Scenario,
    read_samples,
)

from pylinkdatagen.chromosomes import X_CHROMOSOME
from pylinkdatagen.io import annotation, pedigree
from pylinkdatagen.io.genotypes import brlmm, illumina
from pylinkdatagen.match import intersect, recode_illumina
from pylinkdatagen.model import Genotypes, Markers
from pylinkdatagen.writers.common import (
    LinkageData,
    linkage_chromosome,
    linkage_data,
    output_chromosomes,
)
from pylinkdatagen.writers.merlin import write_merlin
from pylinkdatagen.writers.plink import write_plink

pytestmark = pytest.mark.oracle

SMITH = DATA / "smith" / "smith_kr_et_al_2011_test_data"
AFFY_KEEP = dataclasses.replace(SCENARIOS["affy_all"], log={})
WRITER_SCENARIOS = {
    "affy_keep_bin0": (AFFY_KEEP, ("merlin", "plink")),
    "affy_all": (SCENARIOS["affy_all"], ("merlin", "plink")),
    "affy_regions_maf": (SCENARIOS["affy_regions_maf"], ("merlin", "plink")),
    "affy_random_seed7_bin05": (AFFY_KEEP, ("merlin",)),
    "mps_famA": (SCENARIOS["mps_famA"], ("merlin", "plink")),
    "mps_famM": (SCENARIOS["mps_famM"], ("merlin", "plink")),
    "mps_famM_hapmap3": (SCENARIOS["mps_famM_hapmap3"], ("merlin", "plink")),
    "illumina_famA_610": (SCENARIOS["illumina_famA_610"], ("merlin", "plink")),
    "illumina_famT_610": (SCENARIOS["illumina_famT_610"], ("merlin", "plink")),
}


def read_matched(
    scenario: Scenario, run: Path
) -> tuple[Markers, Genotypes, pl.DataFrame, list[int]]:
    """Matched markers and genotypes, the pedigree, and the genotyped rows."""
    frame = pedigree.read_pedigree(run / scenario.ped, header="legacy")
    samples = read_samples(run / scenario.samples)
    ids = pedigree.sample_ids(frame, samples)
    markers, _ = annotation.read_annotation(scenario.annot)
    markers = annotation.dedupe_last(
        annotation.filter_annotation(
            markers,
            scenario.pop,
            regions=annotation.parse_regions(scenario.regions)
            if scenario.regions
            else None,
            min_maf=scenario.min_maf,
            pop_het_test=scenario.pop_het_test,
        )
    )
    if scenario.data == "i":
        paths = illumina.final_report_paths(f"{SMITH}/", samples)
        reports = [illumina.read_final_report(p) for p in paths]
        allele_calls, _ = illumina.combine_final_reports(reports, ids)
        markers, allele_calls, _ = intersect(markers, allele_calls)
        markers, genotypes, _ = recode_illumina(markers, allele_calls)
    else:
        columns = [samples.columns[i] for i in samples.genotyped()]
        geno, _ = brlmm.read_brlmm(
            scenario.calls or run / "calls.brlmm",
            columns,
            ids,
            affy_only=scenario.data == "a",
        )
        markers, genotypes, _ = intersect(markers, geno)
    assert isinstance(genotypes, Genotypes)
    return markers, genotypes, frame, samples.genotyped()


def wipe_male_x_hets(
    markers: Markers, genotypes: Genotypes, frame: pl.DataFrame, genotyped: list[int]
) -> Genotypes:
    """Set heterozygous X calls of males missing, as r997's Mendel check does."""
    on_x = markers.frame.select(linkage_chromosome(pl.col("chrom")) == X_CHROMOSOME)
    on_x = on_x.to_series().to_numpy()
    male = frame["sex"].to_numpy()[genotyped] == "1"
    calls = genotypes.calls.copy()
    mask = on_x[:, None] & male[None, :] & (calls == 1)
    calls[mask] = -1
    return dataclasses.replace(genotypes, calls=calls)


def oracle_selection(markers: Markers, tables: Path) -> np.ndarray:
    """Rows of the oracle's selected markers, by slot, position and ID."""
    selected = set((tables / "selectedSNPs.txt").read_text().split())
    order = (
        markers.frame.with_row_index("row")
        .with_columns(linkage_chromosome(pl.col("chrom")).alias("slot"))
        .filter(pl.col("id").is_in(list(selected)))
        .sort("slot", "pos", "id")
    )
    return order["row"].to_numpy()


def oracle_present_slots(tables: Path) -> set[int]:
    """Slots with markers before selection, from `orderedSNPs.txt`."""
    lines = (tables / "orderedSNPs.txt").read_text().splitlines()[1:]
    return {int(f[0]) for f in (line.split("\t") for line in lines) if len(f) > 2}


def oracle_linkage_data(scenario: Scenario, run: Path) -> LinkageData:
    markers, genotypes, frame, genotyped = read_matched(scenario, run)
    genotypes = wipe_male_x_hets(markers, genotypes, frame, genotyped)
    tables = run / "out_tables"
    regions = annotation.parse_regions(scenario.regions) if scenario.regions else None
    return linkage_data(
        markers,
        genotypes,
        oracle_selection(markers, tables),
        frame,
        read_samples(run / scenario.samples),
        scenario.pop,
        output_chromosomes(oracle_present_slots(tables), regions),
        pedigree.output_stem(Path(scenario.ped), compat=True),
    )


def relative_files(directory: Path) -> list[Path]:
    return sorted(p.relative_to(directory) for p in directory.rglob("*") if p.is_file())


@pytest.fixture(scope="module", params=list(WRITER_SCENARIOS))
def writer_run(request, tmp_path_factory):
    name = request.param
    run = RUNS / name
    if not (run / "manifest.json").exists() or not DATA.exists():
        pytest.skip(f"no oracle run at {run}; see docs/testing.md")
    scenario, programs = WRITER_SCENARIOS[name]
    out = tmp_path_factory.mktemp(name)
    data = oracle_linkage_data(scenario, run)
    if "merlin" in programs:
        write_merlin(out / "out_merlin", data, compat=True)
    if "plink" in programs:
        write_plink(out / "out_plink", data)
    return run, out, programs


@pytest.mark.parametrize("program", ["merlin", "plink"])
def test_writer_matches_oracle(writer_run, program):
    # Arrange
    run, out, programs = writer_run
    if program not in programs:
        pytest.skip(f"scenario does not write {program}")
    expected_dir, actual_dir = run / f"out_{program}", out / f"out_{program}"

    # Act
    expected_files = relative_files(expected_dir)
    actual_files = relative_files(actual_dir)
    differing = [
        str(f)
        for f in expected_files
        if f in actual_files
        and (expected_dir / f).read_bytes() != (actual_dir / f).read_bytes()
    ]

    # Assert
    assert expected_files
    assert actual_files == expected_files
    assert differing == []
