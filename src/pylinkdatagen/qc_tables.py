"""The sex-check and Mendel tables r997 writes to `<outputDir>_tables/`.

Layouts follow r997 `mendelian_errors` (linkdatagen.pl L2963-3762). The numbers come
from `pylinkdatagen.qc`; the pedigree frame gives the row order.
"""

from collections.abc import Collection, Iterable
from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.chromosomes import included_chromosomes
from pylinkdatagen.formats import fixed4
from pylinkdatagen.io.output import write_lines
from pylinkdatagen.model import TEXT_SUFFIX, Markers
from pylinkdatagen.qc import (
    INFERRED_LABELS,
    MALE,
    SEX_LABELS,
    X_SLOT,
    MendelCheck,
    SexCheck,
    sex_ratio_flags,
    ungenotyped_unknown_sex,
)

RULE = "=" * 27
X_HET_RATIOS = "chrX_HetRatioPerSample.txt"
"""File name of the absolute sex-check table, which r997 does not write."""
X_HET_RATIOS_HEADER = (
    "FID\tIID\tSex\tXCalls\tAutoCalls\tProHetX\tProHetAuto\tHetRatioX"
    "\tInferredSex\tFlag"
)


def fixed4_or_na(value: float) -> str:
    """`%1.4f`, or `na` for NaN."""
    return "na" if np.isnan(value) else fixed4(value)


def included_slots(regions: Collection[str] | None) -> list[int]:
    """Chromosome slots (0-21 for 1-22, 22 for X) that r997's tables list."""
    return [c - 1 for c in included_chromosomes(regions)]


def id_rows(frame: pl.DataFrame) -> Iterable[tuple[str, str]]:
    """(FID, IID) of each pedigree row."""
    return frame.select("fid", "iid").iter_rows()


def sex_row(fid: str, iid: str, sex: int, *values: float) -> str:
    """FID, IID, sex label, then each value as `%1.4f` or `na`."""
    cells = "\t".join(fixed4_or_na(v) for v in values)
    return f"{fid}\t{iid}\t{SEX_LABELS[int(sex)]}\t{cells}"


def write_x_het_rates(path: Path, frame: pl.DataFrame, check: SexCheck) -> None:
    """`chrX_HetRatePerSample.txt`: X heterozygosity and sex-specific z-score."""
    rows = (
        sex_row(fid, iid, sex, rate, z)
        for (fid, iid), sex, rate, z in zip(
            id_rows(frame), check.sex, check.x_het_rate, check.z, strict=True
        )
    )
    write_lines(path, rows, header="FID\tIID\tSex\tProHetX\tSex_Specific_z-Stat")


def write_x_het_ratios(path: Path, frame: pl.DataFrame, check: SexCheck) -> None:
    """`chrX_HetRatioPerSample.txt`: the absolute sex check, which r997 lacks.

    Called X and autosomal genotypes, X and autosomal heterozygosity, their ratio,
    the sex inferred from it and the flag cell (see `ratio_flag_cell`).
    """
    flags = sex_ratio_flags(check)
    unknown = set(ungenotyped_unknown_sex(check).tolist())
    rows = (
        ratio_row(fid, iid, check, row, ratio_flag_cell(check, row, flags, unknown))
        for row, (fid, iid) in enumerate(id_rows(frame))
    )
    write_lines(path, rows, header=X_HET_RATIOS_HEADER)


def ratio_row(fid: str, iid: str, check: SexCheck, row: int, flag: str) -> str:
    """One row of `chrX_HetRatioPerSample.txt`; `na` cells where not genotyped."""
    sex = int(check.sex[row])
    if not check.genotyped[row]:
        return f"{fid}\t{iid}\t{SEX_LABELS[sex]}" + "\tna" * 6 + f"\t{flag}"
    values = (
        check.x_het_rate[row],
        check.autosome_het_rate[row],
        check.x_het_ratio[row],
    )
    cells = [
        fid,
        iid,
        SEX_LABELS[sex],
        str(check.x_calls[row]),
        str(check.autosome_calls[row]),
        *(fixed4_or_na(v) for v in values),
        INFERRED_LABELS[int(check.inferred_sex[row])],
        flag,
    ]
    return "\t".join(cells)


def ratio_flag_cell(
    check: SexCheck, row: int, flags: dict[int, str], unknown: set[int]
) -> str:
    """The flag reason, a note that the row was not checked, `ok`, or `na`."""
    if row in flags:
        return flags[row]
    if row in unknown:
        return "recorded sex is unknown (not genotyped)"
    if not check.genotyped[row]:
        return "na"
    reason = check.unchecked(row)
    return f"not checked: {reason}" if reason else "ok"


def write_y_call_rates(path: Path, frame: pl.DataFrame, check: SexCheck) -> None:
    """`chrY_CallRatePerSample.txt`: Y call rate; empty when there are no Y SNPs."""
    if check.y_snps == 0:
        write_lines(path, [])
        return
    rows = (
        sex_row(fid, iid, sex, rate)
        for (fid, iid), sex, rate in zip(
            id_rows(frame), check.sex, check.y_call_rate, strict=True
        )
    )
    write_lines(path, rows, header="FID\tIID\tSex\tChrY_Call_Rate")


def mendel_error_snps(
    markers: Markers, check: MendelCheck, regions: Collection[str] | None = None
) -> pl.DataFrame:
    """SNPs with errors by chromosome, then position, then ID.

    Chromosomes ending in X are listed together after 22; Y and others are not
    listed. Missing positions and cM sort and print as 0, as Perl treats them.
    """
    return (
        markers.frame.select(
            "chrom",
            pl.col("cm").fill_null(0.0),
            pl.col("pos").fill_null(0),
            pl.col(markers.name_column).alias("name"),
            "id",
        )
        .with_columns(
            group=pl.Series(check.classes.group, dtype=pl.Int64),
            errors=pl.Series(check.snp_errors),
        )
        .filter((pl.col("errors") > 0) & pl.col("group").is_in(included_slots(regions)))
        .sort("group", "pos", "id")
    )


def write_mendel_errors(
    path: Path,
    markers: Markers,
    check: MendelCheck,
    regions: Collection[str] | None = None,
) -> None:
    """`MendelErrors.txt`: the SNPs with errors between two rules."""
    snps = mendel_error_snps(markers, check, regions)
    rows = [
        f"{chrom}\t{cm:.2f}\t{pos}\t{name}"
        for chrom, cm, pos, name in snps.select(
            "chrom", "cm", "pos", "name"
        ).iter_rows()
    ]
    write_lines(path, [RULE, *rows, RULE], header="Chr\tcM\tbp\tSNP_rsID")


def mendel_sample_fields(check: MendelCheck, row: int, x_listed: bool) -> str:
    """The `ME_Freq`, `ME_Rate` and `Checks_Conducted` fields for one pedigree row."""
    if not check.genotyped[row]:
        return "na\tna\tno Mendelian error check; individual not genotyped"
    errors = int(check.sample_errors[row])
    male = check.sex[row] == MALE
    if male and not check.checked[row]:
        if not x_listed or check.called_x[row] == 0:
            return (
                f"{errors}\tna\tno SNPs for chromosome X available; "
                "no Mendelian error check possible"
            )
        return f"{errors}\t{errors / check.called_x[row]:.1e}\tchromosome X only"
    if check.checked[row]:
        called = check.called[row]
        rate = f"{errors / called:.1e}" if called > 0 else "na"
        return f"{errors}\t{rate}\tautosome" + (" and chromosome X" if male else "")
    return (
        "na\tna\tno Mendelian error check; "
        "individual likely a female without parents genotyped"
    )


def write_mendel_errors_per_sample(
    path: Path,
    frame: pl.DataFrame,
    check: MendelCheck,
    regions: Collection[str] | None = None,
) -> None:
    """`MendelErrorsPerSample.txt`: error count and rate for each pedigree row."""
    x_listed = not regions or "X" in regions
    rows = (
        f"{fid}\t{iid}\t{mendel_sample_fields(check, row, x_listed)}"
        for row, (fid, iid) in enumerate(id_rows(frame))
    )
    write_lines(path, rows, header="FID\tIID\tME_Freq\tME_Rate\tChecks_Conducted")


def write_mendel_errors_per_snp(
    path: Path, check: MendelCheck, pedigree_size: int
) -> None:
    """`MendelErrorsPerSNP.txt`: how many SNPs have 0, 1, ... errors."""
    counts = np.bincount(check.snp_errors, minlength=pedigree_size + 1)
    rows = (f"{n}\t{counts[n]}" for n in range(pedigree_size + 1))
    write_lines(path, rows, header="ME_Freq\t#_SNPs")


def chromosome_error_counts(check: MendelCheck) -> tuple[np.ndarray, np.ndarray]:
    """SNPs and SNPs with errors per chromosome slot (0-21 for 1-22, 22 for X)."""
    slot = check.classes.slot
    listed = slot >= 0
    totals = np.bincount(slot[listed], minlength=X_SLOT + 1)
    flagged = np.bincount(slot[listed & (check.snp_errors > 0)], minlength=X_SLOT + 1)
    return totals, flagged


def write_mendel_errors_per_chromosome(
    path: Path, check: MendelCheck, regions: Collection[str] | None = None
) -> None:
    """`MendelErrorsPerChromosome.txt`: SNPs with errors per chromosome (X as 23)."""
    totals, flagged = chromosome_error_counts(check)
    rows = (
        f"{s + 1}\t{flagged[s]}\t"
        + (fixed4(flagged[s] / totals[s]) if totals[s] > 0 else "0")
        for s in included_slots(regions)
    )
    write_lines(path, rows, header="Chr\tME_Freq\tME_Rate")


def write_wiped_genotypes(path: Path, markers: Markers, check: MendelCheck) -> None:
    """`familySpecificMendelianErrorGenotypesWiped.txt`, written for `removeGPF`.

    Families in pedigree order, then SNPs in marker order; r997 writes both in Perl
    hash order, so only the set of lines is comparable.
    """
    flagged = np.flatnonzero(check.family_flags.any(axis=1))
    selected = markers.frame[flagged].select(
        "chrom", f"pos{TEXT_SUFFIX}", markers.name_column
    )
    fields = dict(zip(flagged.tolist(), selected.iter_rows(), strict=True))
    rows = (
        f"{family}\t" + "\t".join(str(v) for v in fields[snp])
        for f, family in enumerate(check.families)
        for snp in np.flatnonzero(check.family_flags[:, f]).tolist()
    )
    write_lines(path, rows, header="Family\tChr\tPhyPos\tSNP_ID")
