"""Writers for `linkdatagen run`: r997's tables, linkage program inputs, run.json."""

import json
from collections.abc import Collection
from dataclasses import asdict
from enum import StrEnum
from pathlib import Path

import numpy as np

from pylinkdatagen import tool_version
from pylinkdatagen.io import pedigree as ped_io
from pylinkdatagen.io.genotypes.brlmm import tally
from pylinkdatagen.io.output import write_text
from pylinkdatagen.qc import MendelAction
from pylinkdatagen.qc_tables import (
    write_mendel_errors,
    write_mendel_errors_per_chromosome,
    write_mendel_errors_per_sample,
    write_mendel_errors_per_snp,
    write_wiped_genotypes,
    write_x_het_rates,
    write_y_call_rates,
)
from pylinkdatagen.run.pipeline import RunConfig, RunResult
from pylinkdatagen.selection import (
    OTHER,
    write_missing_markers,
    write_ordered_snps,
    write_selected_counts,
    write_selected_snps,
    write_total_counts,
)
from pylinkdatagen.tables import Table, write_call_rates, write_pedigree_table
from pylinkdatagen.writers.common import (
    LinkageData,
    linkage_data,
    output_chromosomes,
    output_directory,
)
from pylinkdatagen.writers.merlin import write_merlin
from pylinkdatagen.writers.plink import write_plink


class Program(StrEnum):
    """Linkage programs `run` writes inputs for."""

    MERLIN = "merlin"
    PLINK = "plink"


def write_qc_tables(out: Path, result: RunResult, config: RunConfig) -> None:
    """Pedigree, call-rate, sex-check and Mendel tables under r997's names."""
    frame = result.inputs.frame
    regions = config.region_chromosomes
    write_pedigree_table(out / Table.PEDIGREE, frame, result.inputs.samples)
    sample_ids = ped_io.sample_ids(frame, result.inputs.samples)
    write_call_rates(
        out / Table.CALL_RATES,
        sample_ids,
        tally(result.called_genotypes.calls),
    )
    write_x_het_rates(out / Table.X_HET_RATES, frame, result.sex)
    write_y_call_rates(out / Table.Y_CALL_RATES, frame, result.sex)
    write_mendel_errors(
        out / Table.MENDEL_ERRORS, result.called, result.mendel, regions
    )
    write_mendel_errors_per_sample(
        out / Table.MENDEL_PER_SAMPLE, frame, result.mendel, regions
    )
    write_mendel_errors_per_snp(out / Table.MENDEL_PER_SNP, result.mendel, frame.height)
    write_mendel_errors_per_chromosome(
        out / Table.MENDEL_PER_CHROMOSOME, result.called, result.mendel, regions
    )
    if config.mendel is MendelAction.REMOVE_GPF:
        write_wiped_genotypes(
            out / Table.WIPED_GENOTYPES,
            result.called,
            result.mendel,
            result.inputs.pedigree,
            result.inputs.samples,
        )


def write_selection_tables(out: Path, result: RunResult, pop: str) -> None:
    """Sorting and selection tables under r997's names."""
    ordered, selection = result.ordered, result.selection
    write_total_counts(out / Table.TOTAL_COUNTS, ordered)
    write_ordered_snps(out / Table.ORDERED_SNPS, ordered, pop)
    write_selected_snps(out / Table.SELECTED_SNPS, ordered, selection)
    write_selected_counts(out / Table.SELECTED_COUNTS, ordered, selection)
    write_missing_markers(out / Table.MISSING_MARKERS, ordered, selection)


def assemble(result: RunResult, config: RunConfig) -> LinkageData:
    """The writers' input: selected markers and calls in output order."""
    present = set(np.unique(result.ordered.chromosome).tolist()) - {OTHER}
    return linkage_data(
        result.markers,
        result.genotypes,
        result.selected_rows,
        result.inputs.frame,
        result.inputs.samples,
        config.pop,
        output_chromosomes(present, config.region_chromosomes),
        ped_io.output_stem(config.ped),
    )


def write_programs(out: Path, data: LinkageData, programs: Collection[Program]) -> None:
    """Linkage program inputs, each in its own directory."""
    if Program.MERLIN in programs:
        write_merlin(out / output_directory(None, Program.MERLIN), data)
    if Program.PLINK in programs:
        write_plink(out / output_directory(None, Program.PLINK), data)


def summary(result: RunResult, config: RunConfig) -> dict:
    """Counts and settings for run.json."""
    return {
        "tool": tool_version(),
        "annotation": {"path": str(config.annotation), **result.header.meta},
        "population": config.pop,
        "vcfs": [str(p) for p in config.vcfs],
        "samples": list(result.inputs.vcf_names),
        "filters": asdict(config.filters),
        "absent_as_ref": config.absent_as_ref,
        "vcf": asdict(result.vcf_report),
        "markers": {
            "pseudoautosomal_dropped": result.dropped_par,
            "called": result.called.frame.height,
            "after_mendel": result.markers.frame.height,
            "selected": int(result.selection.rows.size),
        },
        "mendel_action": str(config.mendel),
        "mendel_errors": int(result.mendel.errors.sum()),
        "binsize": config.binsize,
        "min_dist": result.selection.min_dist,
    }


def write_run(
    out: Path, result: RunResult, config: RunConfig, programs: Collection[Program]
) -> dict:
    """Write every output of a run into `out` and return the summary."""
    out.mkdir(parents=True, exist_ok=True)
    write_qc_tables(out, result, config)
    write_selection_tables(out, result, config.pop)
    write_programs(out, assemble(result, config), programs)
    info = summary(result, config)
    write_text(out / "run.json", json.dumps(info, indent=2) + "\n")
    return info
