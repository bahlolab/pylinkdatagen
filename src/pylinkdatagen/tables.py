"""The QC tables r997 writes to `<outputDir>_tables/` while reading inputs.

Layouts follow r997: `pedigree.txt` from `read_in_ped` (linkdatagen.pl L2054-2197),
`chr{X,Y,MT}_SNPs.txt` from the annotation readers, and
`genotypeCallRateHomHetMiss.txt` from `read_in_brlmm` (L2013-2049). Annotation values
are printed as read; only the heterozygosity r997 computes is formatted from a float.
"""

from enum import StrEnum
from pathlib import Path

import polars as pl

from pylinkdatagen.errors import InputError
from pylinkdatagen.formats import fixed4, perl_g
from pylinkdatagen.io.output import write_lines
from pylinkdatagen.model import (
    TEXT_SUFFIX,
    AnnotationFormat,
    CallTallies,
    Markers,
    SampleMap,
)
from pylinkdatagen.stats import heterozygosity


class Table(StrEnum):
    """File names of the tables r997 writes."""

    PEDIGREE = "pedigree.txt"
    CALL_RATES = "genotypeCallRateHomHetMiss.txt"
    X_SNPS = "chrX_SNPs.txt"
    Y_SNPS = "chrY_SNPs.txt"
    MT_SNPS = "chrMT_SNPs.txt"
    X_HET_RATES = "chrX_HetRatePerSample.txt"
    Y_CALL_RATES = "chrY_CallRatePerSample.txt"
    MENDEL_ERRORS = "MendelErrors.txt"
    MENDEL_PER_SAMPLE = "MendelErrorsPerSample.txt"
    MENDEL_PER_SNP = "MendelErrorsPerSNP.txt"
    MENDEL_PER_CHROMOSOME = "MendelErrorsPerChromosome.txt"
    WIPED_GENOTYPES = "familySpecificMendelianErrorGenotypesWiped.txt"
    TOTAL_COUNTS = "SNP_TotalCountPerChromosome.txt"
    ORDERED_SNPS = "orderedSNPs.txt"
    SELECTED_SNPS = "selectedSNPs.txt"
    SELECTED_COUNTS = "SNP_SelectedCountPerChromosome.txt"
    MISSING_MARKERS = "missingMarkers.txt"


SEX_CHROMOSOME_TABLES = {"X": Table.X_SNPS, "Y": Table.Y_SNPS, "M": Table.MT_SNPS}


def write_pedigree_table(path: Path, frame: pl.DataFrame, samples: SampleMap) -> None:
    """`pedigree.txt`: the six pedigree columns and whether each row is genotyped."""
    rows = (
        "".join(f"{field}\t" for field in fields) + ("Yes" if column > 0 else "No")
        for fields, column in zip(frame.iter_rows(), samples.columns, strict=True)
    )
    write_lines(path, rows, header="FID\tIID\tPID\tMID\tSex\tAffStat\tGenotyped?")


def sex_chromosome_fields(markers: Markers, pop: str) -> pl.DataFrame:
    """The fields r997 prints for each annotation layout, before formatting."""
    p = pl.col(pop)
    het = heterozygosity(p).alias("het")
    freq, cm, pos = (f"{c}{TEXT_SUFFIX}" for c in (pop, "cm", "pos"))
    match markers.format:
        case AnnotationFormat.AFFY:
            # r997 prints the CHD frequency in its "allele" field.
            columns = ["id", "chrom", f"CHD{TEXT_SUFFIX}", cm, freq, het, "rsid", pos]
        case AnnotationFormat.ILLUMINA_LEGACY:
            columns = ["rsid", "chrom", "snp_type", cm, freq, het, "rsid", pos]
        case AnnotationFormat.UNIVERSAL:
            columns = [
                "id",
                "chrom",
                "allele_a",
                cm,
                freq,
                het,
                "id",
                pos,
                "allele_b",
                "topbot",
            ]
        case AnnotationFormat.LINKDATAGEN:
            # Version 2 has no r997 layout; frequencies are of allele B.
            columns = [
                "id",
                "chrom",
                "allele_a",
                cm,
                freq,
                het,
                "rsid",
                pos,
                "allele_b",
            ]
    return markers.frame.select(
        (c if isinstance(c, pl.Expr) else pl.col(c).cast(pl.String)).alias(f"f{i}")
        for i, c in enumerate(columns)
    )


def format_field(value: object) -> str:
    """A field as r997 prints it: numbers via `%.15g`, missing as NA."""
    if value is None:
        return "NA"
    if isinstance(value, float):
        return perl_g(value)
    return str(value)


def write_sex_chromosome_tables(directory: Path, markers: Markers, pop: str) -> None:
    """`chrX_SNPs.txt`, `chrY_SNPs.txt`, `chrMT_SNPs.txt` in annotation order.

    A chromosome name ending in X, Y or M goes to that table, as in r997, so `XY`
    goes to the Y table and `MT` to none.
    """
    fields = sex_chromosome_fields(markers, pop)
    for suffix, name in SEX_CHROMOSOME_TABLES.items():
        rows = fields.filter(pl.col("f1").str.ends_with(suffix)).iter_rows()
        write_lines(
            directory / name,
            ("".join(f"{format_field(v)}\t" for v in row) for row in rows),
        )


def require_calls(
    sample_ids: tuple[tuple[str, str], ...], tallies: CallTallies
) -> None:
    """Stop if any sample had no calls read, where r997 dies dividing by zero."""
    for (fid, iid), total in zip(sample_ids, tallies.total, strict=True):
        if total == 0:
            raise InputError(f"No genotype calls were read for sample {fid} {iid}.")


def write_call_rates(
    path: Path, sample_ids: tuple[tuple[str, str], ...], tallies: CallTallies
) -> None:
    """`genotypeCallRateHomHetMiss.txt`: call rate and hom/het/missing proportions."""
    require_calls(sample_ids, tallies)
    rows = []
    for (fid, iid), hom, het, miss, total in zip(
        sample_ids, tallies.hom, tallies.het, tallies.miss, tallies.total, strict=True
    ):
        rates = (1 - miss / total, hom / total, het / total, miss / total)
        rows.append(f"{fid}\t{iid}\t" + "\t".join(fixed4(r) for r in rates))
    write_lines(path, rows, header="FID\tIID\tCalRate\tHom\tHet\tMiss")
