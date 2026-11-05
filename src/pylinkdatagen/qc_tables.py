"""The sex-check and Mendel tables r997 writes to `<outputDir>_tables/`.

Layouts follow r997 `mendelian_errors` (linkdatagen.pl L2963-3762). The numbers come
from `pylinkdatagen.qc`; the pedigree frame gives the row order.
"""

from collections.abc import Collection, Iterable
from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.formats import fixed4
from pylinkdatagen.model import (
    TEXT_SUFFIX,
    AnnotationFormat,
    Markers,
    Pedigree,
    SampleMap,
)
from pylinkdatagen.qc import MendelCheck, SexCheck, chromosome_classes, family_errors
from pylinkdatagen.tables import write_rows

SEX_LABELS = {0: "unknown", 1: "male", 2: "female"}
X_SLOT = 22
RULE = "=" * 27


def fixed4_or_na(value: float) -> str:
    """`%1.4f`, or `na` for NaN."""
    return "na" if np.isnan(value) else fixed4(value)


def included_slots(regions: Collection[str] | None) -> list[int]:
    """Chromosome slots (0-21 for 1-22, 22 for X) that r997's tables list."""
    if not regions:
        return list(range(X_SLOT + 1))
    autosomes = [i for i in range(X_SLOT) if str(i + 1) in regions]
    return autosomes + ([X_SLOT] if "X" in regions else [])


def id_rows(frame: pl.DataFrame) -> Iterable[tuple[str, str]]:
    """(FID, IID) of each pedigree row."""
    return frame.select("fid", "iid").iter_rows()


def write_x_het_rates(path: Path, frame: pl.DataFrame, check: SexCheck) -> None:
    """`chrX_HetRatePerSample.txt`: X heterozygosity and sex-specific z-score."""
    rows = (
        f"{fid}\t{iid}\t{SEX_LABELS[int(sex)]}\t{fixed4_or_na(rate)}\t{fixed4_or_na(z)}"
        for (fid, iid), sex, rate, z in zip(
            id_rows(frame), check.sex, check.x_het_rate, check.z, strict=True
        )
    )
    write_rows(path, "FID\tIID\tSex\tProHetX\tSex_Specific_z-Stat", rows)


def write_y_call_rates(path: Path, frame: pl.DataFrame, check: SexCheck) -> None:
    """`chrY_CallRatePerSample.txt`: Y call rate; empty when there are no Y SNPs."""
    if check.y_snps == 0:
        path.write_text("")
        return
    rows = (
        f"{fid}\t{iid}\t{SEX_LABELS[int(sex)]}\t{fixed4_or_na(rate)}"
        for (fid, iid), sex, rate in zip(
            id_rows(frame), check.sex, check.y_call_rate, strict=True
        )
    )
    write_rows(path, "FID\tIID\tSex\tChrY_Call_Rate", rows)


def snp_name_column(markers: Markers) -> str:
    """The column r997 prints as a SNP's name (its first annotation field)."""
    if markers.format is AnnotationFormat.ILLUMINA_LEGACY:
        return "rsid"
    return "id"


def write_mendel_errors(
    path: Path,
    markers: Markers,
    check: MendelCheck,
    regions: Collection[str] | None = None,
) -> None:
    """`MendelErrors.txt`: SNPs with errors by chromosome, then position, then ID.

    Chromosomes ending in X are listed together after 22; Y and others are not
    listed. Missing positions and cM sort and print as 0, as Perl treats them.
    """
    classes = chromosome_classes(markers)
    errors = (
        markers.frame.select(
            "chrom",
            pl.col("cm").fill_null(0.0),
            pl.col("pos").fill_null(0),
            pl.col(snp_name_column(markers)).alias("name"),
            "id",
        )
        .with_columns(
            group=pl.Series(classes.group, dtype=pl.Int64),
            errors=pl.Series(check.snp_errors),
        )
        .filter((pl.col("errors") > 0) & pl.col("group").is_in(included_slots(regions)))
        .sort("group", "pos", "id")
    )
    rows = [
        f"{chrom}\t{cm:.2f}\t{pos}\t{name}"
        for chrom, cm, pos, name in errors.select(
            "chrom", "cm", "pos", "name"
        ).iter_rows()
    ]
    write_rows(path, "Chr\tcM\tbp\tSNP_rsID", [RULE, *rows, RULE])


def mendel_sample_fields(check: MendelCheck, row: int, x_listed: bool) -> str:
    """The `ME_Freq`, `ME_Rate` and `Checks_Conducted` fields for one pedigree row."""
    if not check.genotyped[row]:
        return "na\tna\tno Mendelian error check; individual not genotyped"
    errors = int(check.sample_errors[row])
    male = check.sex[row] == 1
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
    write_rows(path, "FID\tIID\tME_Freq\tME_Rate\tChecks_Conducted", rows)


def write_mendel_errors_per_snp(
    path: Path, check: MendelCheck, pedigree_size: int
) -> None:
    """`MendelErrorsPerSNP.txt`: how many SNPs have 0, 1, ... errors."""
    counts = np.bincount(check.snp_errors, minlength=pedigree_size + 1)
    rows = (f"{n}\t{counts[n]}" for n in range(pedigree_size + 1))
    write_rows(path, "ME_Freq\t#_SNPs", rows)


def write_mendel_errors_per_chromosome(
    path: Path,
    markers: Markers,
    check: MendelCheck,
    regions: Collection[str] | None = None,
) -> None:
    """`MendelErrorsPerChromosome.txt`: SNPs with errors per chromosome (X as 23)."""
    slot = chromosome_classes(markers).slot
    listed = slot >= 0
    totals = np.bincount(slot[listed], minlength=X_SLOT + 1)
    flagged = np.bincount(slot[listed & (check.snp_errors > 0)], minlength=X_SLOT + 1)
    rows = (
        f"{s + 1}\t{flagged[s]}\t"
        + (fixed4(flagged[s] / totals[s]) if totals[s] > 0 else "0")
        for s in included_slots(regions)
    )
    write_rows(path, "Chr\tME_Freq\tME_Rate", rows)


def write_wiped_genotypes(
    path: Path,
    markers: Markers,
    check: MendelCheck,
    pedigree: Pedigree,
    samples: SampleMap,
) -> None:
    """`familySpecificMendelianErrorGenotypesWiped.txt`, written for `removeGPF`.

    Families in pedigree order, then SNPs in marker order; r997 writes both in Perl
    hash order, so only the set of lines is comparable.
    """
    families, flagged = family_errors(check, pedigree, samples)
    fields = markers.frame.select("chrom", f"pos{TEXT_SUFFIX}", "id").rows()
    rows = (
        f"{family}\t" + "\t".join(str(v) for v in fields[snp])
        for f, family in enumerate(families)
        for snp in np.flatnonzero(flagged[:, f])
    )
    write_rows(path, "Family\tChr\tPhyPos\tSNP_ID", rows)
