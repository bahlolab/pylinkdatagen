"""Find annotation sites that conflict with other records of the full panel.

The sites table keeps biallelic SNVs that pass a frequency filter, so a position
whose other allele is rare, or that shares its position with or lies inside an
indel or structural variant, looks biallelic there. This module reads the whole
panel (sites only, no genotypes) and lists the sites to drop:

1. another SNV record at the same position, at any frequency (`same_pos_snv`);
2. an indel, MNP or structural variant record at the same position, at any
   frequency (`same_pos_other`);
3. a record whose span covers the site from upstream with allele frequency at
   least `min_af` (`inside_deletion`). A short deletion, MNP or complex record
   covers POS+1 to POS+len(REF)-1; a symbolic allele of a record with SVTYPE=DEL
   covers POS+1 to END. Other structural variants (duplications, inversions,
   insertions, copy-number records) never cover a site.

With `phase3_deletions`, rule 3 also follows the conventions of 1000 Genomes phase 3,
where an ALT allele's copy number is per haplotype: a `<CN0>` allele (no copy on that
haplotype) is a deletion whatever the record's SVTYPE, so are `<DEL>` alleles and
their subtypes, and a deletion without END covers POS+1 to POS+|SVLEN|. Other callers
write `<CN0>` as a sample's total copy number, so these rules are off by default.

Records are keyed on chromosome, position, REF and ALT; IDs are ignored.
"""

from collections.abc import Sequence
from contextlib import closing
from pathlib import Path

import polars as pl
from cyvcf2 import VCF

from pylinkdatagen.chromosomes import bare_chroms

CAUSES = SAME_POS_SNV, SAME_POS_OTHER, INSIDE_DELETION = (
    "same_pos_snv",
    "same_pos_other",
    "inside_deletion",
)
"""Exclusion causes (rules 1 to 3), in the order they are reported."""

RECORD_SCHEMA = {
    "chrom": pl.String,
    "pos": pl.Int64,
    "ref": pl.String,
    "alt": pl.String,
    "svtype": pl.String,
    "end": pl.Int64,
    "af": pl.Float64,
    "svlen": pl.Int64,
}
EXCLUSION_SCHEMA = {"chrom": pl.String, "pos": pl.Int64, "cause": pl.String}

BASES = "ACGT"


def allele_frequency(value: object, index: int) -> float | None:
    """The AF of the `index`-th ALT from an INFO value (scalar or per-ALT tuple)."""
    if value is None:
        return None
    if isinstance(value, tuple):
        return float(value[index]) if index < len(value) else None
    return float(value)  # ty: ignore[invalid-argument-type]


def allele_length(value: object, index: int, n_alts: int) -> int | None:
    """The |SVLEN| of the `index`-th of `n_alts` ALTs from an INFO value.

    A per-ALT tuple gives each ALT its own value, and ALTs beyond it get None. A
    scalar is used only when the record has one ALT, since it cannot say which ALT
    it belongs to. A value that is not an integer is None.
    """
    if isinstance(value, tuple):
        value = value[index] if index < len(value) else None
    elif n_alts > 1:
        value = None
    try:
        return None if value is None else abs(int(value))  # ty: ignore[invalid-argument-type]
    except (TypeError, ValueError):
        return None


def read_panel_file(path: Path, read_svlen: bool = False) -> pl.DataFrame:
    """One panel VCF/BCF as one row per ALT allele (see `RECORD_SCHEMA`).

    `svlen` is read only when `read_svlen` is set (the phase 3 rules use it), and is
    null otherwise.
    """
    columns: dict[str, list] = {name: [] for name in RECORD_SCHEMA}
    with closing(VCF(str(path), lazy=True, threads=2)) as vcf:
        for variant in vcf:
            info = variant.INFO
            af, svtype, end = info.get("AF"), info.get("SVTYPE"), info.get("END")
            svlen = info.get("SVLEN") if read_svlen else None
            n_alts = len(variant.ALT)
            for index, alt in enumerate(variant.ALT):
                columns["chrom"].append(variant.CHROM)
                columns["pos"].append(variant.POS)
                columns["ref"].append(variant.REF)
                columns["alt"].append(alt)
                columns["svtype"].append(svtype)
                columns["end"].append(end)
                columns["af"].append(allele_frequency(af, index))
                columns["svlen"].append(allele_length(svlen, index, n_alts))
    return pl.DataFrame(columns, schema=RECORD_SCHEMA)


def read_panel_records(paths: Sequence[Path], read_svlen: bool = False) -> pl.DataFrame:
    """Stack panel files as chrom (bare names), pos, ref, alt, svtype, end, af, svlen."""
    records = pl.concat([read_panel_file(p, read_svlen) for p in paths], how="vertical")
    return records.with_columns(bare_chroms(pl.col("chrom")))


def is_snv() -> pl.Expr:
    """Records whose REF and ALT are single bases."""
    return (pl.col("ref").str.len_bytes() == 1) & pl.col("alt").is_in(list(BASES))


def same_position_conflicts(sites: pl.DataFrame, records: pl.DataFrame) -> pl.DataFrame:
    """Sites sharing their position with another panel record (rules 1 and 2)."""
    keys = sites.select("chrom", "pos", site_ref="ref", site_alt="alt")
    others = keys.join(records, on=["chrom", "pos"]).filter(
        (pl.col("ref") != pl.col("site_ref")) | (pl.col("alt") != pl.col("site_alt"))
    )
    cause = (
        pl.when(is_snv()).then(pl.lit(SAME_POS_SNV)).otherwise(pl.lit(SAME_POS_OTHER))
    )
    return (
        others.select("chrom", "pos", cause.alias("cause"))
        .unique()
        .cast(EXCLUSION_SCHEMA)  # ty: ignore[invalid-argument-type]
    )


def deletion_spans(
    records: pl.DataFrame, min_af: float, phase3_deletions: bool = False
) -> pl.DataFrame:
    """Covered intervals (chrom, start, stop) of records with AF >= `min_af`.

    `phase3_deletions` adds the 1000 Genomes phase 3 rules (see the module notes).
    """
    symbolic = pl.col("alt").str.starts_with("<")
    deletion = pl.col("svtype") == "DEL"
    end = pl.col("end")
    if phase3_deletions:
        deletion = (
            deletion
            | pl.col("alt").str.starts_with("<DEL")
            | (pl.col("alt") == "<CN0>")
        )
        end = pl.coalesce(end, pl.col("pos") + pl.col("svlen"))
    stop = (
        pl.when(symbolic & deletion)
        .then(end)
        .when(~symbolic)
        .then(pl.col("pos") + pl.col("ref").str.len_bytes() - 1)
    )
    return (
        records.filter(pl.col("af") >= min_af)
        .select("chrom", (pl.col("pos") + 1).alias("start"), stop.alias("stop"))
        .filter(pl.col("stop") >= pl.col("start"))
    )


def spanning_conflicts(
    sites: pl.DataFrame,
    records: pl.DataFrame,
    min_af: float,
    phase3_deletions: bool = False,
) -> pl.DataFrame:
    """Sites inside a deletion, MNP or `<DEL>` with AF >= `min_af` (rule 3).

    `phase3_deletions` adds the 1000 Genomes phase 3 deletion rules (`<CN0>` alleles,
    and SVLEN when END is missing); see the module notes. Each site joins the last span starting at or before it on its chromosome. It is
    covered when the furthest stop of the spans so far reaches it.
    """
    reach = (
        deletion_spans(records, min_af, phase3_deletions)
        .sort("chrom", "start")
        .select("chrom", "start", pl.col("stop").cum_max().over("chrom").alias("reach"))
    )
    covered = (
        sites.select("chrom", "pos")
        .unique()
        .sort("chrom", "pos")
        .join_asof(
            reach,
            left_on="pos",
            right_on="start",
            by="chrom",
            strategy="backward",
            check_sortedness=False,  # both sides are sorted just above
        )
        .filter(pl.col("reach") >= pl.col("pos"))
        .select("chrom", "pos")
    )
    return covered.with_columns(pl.lit(INSIDE_DELETION).alias("cause")).cast(
        EXCLUSION_SCHEMA  # ty: ignore[invalid-argument-type]
    )


def panel_exclusions(
    sites: pl.DataFrame,
    records: pl.DataFrame,
    min_af: float,
    phase3_deletions: bool = False,
) -> pl.DataFrame:
    """Sites to drop as chrom, pos, cause; a site may appear once per cause."""
    bare = sites.with_columns(bare_chroms(pl.col("chrom")))
    found = pl.concat(
        [
            same_position_conflicts(bare, records),
            spanning_conflicts(bare, records, min_af, phase3_deletions),
        ]
    )
    return found.unique().sort(pl.col("cause").cast(pl.Enum(CAUSES)), "chrom", "pos")


def exclusion_counts(exclusions: pl.DataFrame) -> dict[str, int]:
    """Number of distinct positions dropped for each cause, in `CAUSES` order."""
    counts = dict(exclusions.group_by("cause").len().iter_rows())
    return {cause: counts.get(cause, 0) for cause in CAUSES}
