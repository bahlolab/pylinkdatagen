"""Writers for `linkdatagen run`: r997's tables, linkage program inputs, run.json."""

import json
from collections.abc import Callable, Collection
from dataclasses import asdict
from pathlib import Path

from pylinkdatagen.founder_freqs import (
    founder_counts,
    on_x_chromosome,
    write_allele_freqs,
)
from pylinkdatagen.io.output import write_lines, write_text
from pylinkdatagen.io.pedigree import check_output_stem
from pylinkdatagen.options import MendelAction, Program
from pylinkdatagen.pop_test_tables import (
    BEST_POP_TABLE,
    POP_HET_DETAILS,
    POP_HET_TABLE,
    write_best_pop_table,
    write_pop_het_tables,
)
from pylinkdatagen.population_fit import POPULATION_FIT_TABLE, PopulationFit
from pylinkdatagen.qc_tables import (
    X_HET_RATIOS,
    write_mendel_errors,
    write_mendel_errors_per_chromosome,
    write_mendel_errors_per_sample,
    write_mendel_errors_per_snp,
    write_wiped_genotypes,
    write_x_het_rates,
    write_x_het_ratios,
    write_y_call_rates,
)
from pylinkdatagen.relatedness import (
    RELATEDNESS_TABLE,
    RelatednessCheck,
    write_relatedness,
)
from pylinkdatagen.run.pipeline import RunConfig, RunResult, RunSummary
from pylinkdatagen.selection_tables import (
    write_missing_markers,
    write_ordered_snps,
    write_selected_counts,
    write_selected_snps,
    write_total_counts,
)
from pylinkdatagen.tables import Table, write_call_rates, write_pedigree_table
from pylinkdatagen.writers.common import (
    LinkageData,
    output_directory,
)
from pylinkdatagen.writers.merlin import write_merlin
from pylinkdatagen.writers.morgan import (
    MorganParameters,
    check_unique_names,
    write_morgan,
)
from pylinkdatagen.writers.plink import write_plink, write_plink_frequencies


def write_plink_files(directory: Path, data: LinkageData) -> None:
    write_plink(directory, data)
    write_plink_frequencies(directory, data)


WRITERS: dict[Program, Callable[[Path, LinkageData], None]] = {
    Program.MERLIN: write_merlin,
    Program.PLINK: write_plink_files,
    Program.MORGAN: write_morgan,
}  # in the order r997 writes them (MORGAN before PLINK in r997; the order is not visible)


def write_qc_tables(out: Path, result: RunResult, config: RunConfig) -> None:
    """Pedigree, call-rate, sex-check and Mendel tables under r997's names."""
    frame = result.inputs.frame
    regions = config.region_chromosomes
    write_pedigree_table(out / Table.PEDIGREE, frame, result.inputs.samples)
    write_call_rates(
        out / Table.CALL_RATES, result.inputs.sample_ids, result.call_tallies
    )
    write_x_het_rates(out / Table.X_HET_RATES, frame, result.sex)
    write_x_het_ratios(out / X_HET_RATIOS, frame, result.sex)
    write_y_call_rates(out / Table.Y_CALL_RATES, frame, result.sex)
    write_mendel_errors(
        out / Table.MENDEL_ERRORS, result.called, result.mendel, regions
    )
    write_mendel_errors_per_sample(
        out / Table.MENDEL_PER_SAMPLE, frame, result.mendel, regions
    )
    write_mendel_errors_per_snp(out / Table.MENDEL_PER_SNP, result.mendel, frame.height)
    write_mendel_errors_per_chromosome(
        out / Table.MENDEL_PER_CHROMOSOME, result.mendel, regions
    )
    if config.mendel is MendelAction.REMOVE_GPF:
        write_wiped_genotypes(out / Table.WIPED_GENOTYPES, result.called, result.mendel)


def write_selection_tables(out: Path, result: RunResult, pop: str) -> None:
    """Sorting and selection tables under r997's names."""
    ordered, selection = result.ordered, result.selection
    write_total_counts(out / Table.TOTAL_COUNTS, ordered)
    write_ordered_snps(out / Table.ORDERED_SNPS, ordered, pop)
    write_selected_snps(out / Table.SELECTED_SNPS, ordered, selection)
    write_selected_counts(out / Table.SELECTED_COUNTS, ordered, selection)
    write_missing_markers(out / Table.MISSING_MARKERS, ordered, selection)


def write_founder_frequencies(out: Path, result: RunResult, pop: str) -> None:
    """`alleleFreqs.txt`: founder allele counts at every marker left before selection."""
    counts = founder_counts(
        result.genotypes,
        result.inputs.pedigree,
        result.inputs.samples,
        on_x_chromosome(result.markers),
    )
    ordered = result.ordered
    write_allele_freqs(
        out / Table.ALLELE_FREQS, ordered, counts.take(ordered.source_rows), pop
    )


def fit_value(value: float | None) -> str:
    return "NA" if value is None else f"{value:.6f}"


def write_population_fit(path: Path, fit: PopulationFit) -> None:
    """Each population's fit to the family, best first, marking the chosen one."""
    rows = (
        "\t".join(
            (
                str(rank),
                score.population,
                fit_value(score.mean_log_likelihood),
                fit_value(score.gap),
                fit_value(score.gap_se),
                fit_value(score.correlation),
                "yes" if score.population == fit.chosen else "no",
                score.note or fit.status,
            )
        )
        for rank, score in enumerate(fit.scores, start=1)
    )
    header = (
        "rank\tpopulation\tmean_log_likelihood\tgap\tgap_se\tcorrelation\tchosen\t"
        "status"
    )
    write_lines(path, rows, header=header)


def write_population_tests(out: Path, result: RunResult, config: RunConfig) -> None:
    """`popHetTest.txt` and `bestPopTest.txt`, for the tests the run asked for."""
    for name in (POP_HET_TABLE, POP_HET_DETAILS, BEST_POP_TABLE):
        (out / name).unlink(missing_ok=True)
    if result.pop_het is not None and config.pop_het_test is not None:
        write_pop_het_tables(
            out, result.pop_het, config.pop_het_test, config.region_chromosomes
        )
    if result.best_pop is not None:
        write_best_pop_table(out, result.best_pop)


def write_programs(
    out: Path,
    data: LinkageData,
    programs: Collection[Program],
    morgan: MorganParameters | None = None,
) -> None:
    """Linkage program inputs, each in its own directory, in `WRITERS` order."""
    for program, write in WRITERS.items():
        if program not in programs:
            continue
        directory = out / output_directory(None, program)
        if program is Program.MORGAN:
            write_morgan(directory, data, morgan)
        else:
            write(directory, data)


def write_relatedness_table(out: Path, check: RelatednessCheck) -> None:
    out.mkdir(parents=True, exist_ok=True)
    write_relatedness(out / RELATEDNESS_TABLE, check)


def write_run(
    out: Path,
    result: RunResult,
    config: RunConfig,
    summary: RunSummary,
    programs: Collection[Program],
) -> None:
    if Program.MERLIN in programs or Program.MORGAN in programs:
        check_output_stem(config.ped)
    if Program.MORGAN in programs:
        check_unique_names(result.linkage.pedigree)
    out.mkdir(parents=True, exist_ok=True)
    write_qc_tables(out, result, config)
    if result.relatedness is not None:
        write_relatedness_table(out, result.relatedness)
    write_selection_tables(out, result, config.pop)
    if config.founder_frequencies:
        write_founder_frequencies(out, result, config.pop)
    write_population_fit(out / POPULATION_FIT_TABLE, result.population_fit)
    write_population_tests(out, result, config)
    write_programs(out, result.linkage, programs, config.morgan)
    record = asdict(summary)
    if record["absent_window"] is None:
        del record["absent_window"]
    write_text(out / "run.json", json.dumps(record, indent=2) + "\n")
