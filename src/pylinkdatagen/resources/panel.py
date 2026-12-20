"""Find annotation sites that conflict with other records of the full panel.

Rules: (1) another SNV at the same position, (2) an indel, MNP or SV there, (3) a
short deletion, MNP or SVTYPE=DEL span with AF >= `min_af` covering the site. A
`<DEL>` allele with SVTYPE=DEL and no END ends at POS + |SVLEN|. With
`phase3_deletions`, `<CN0>` and `<DEL*>` alleles are also deletions whatever their
SVTYPE, and SVLEN stands in for a missing END for each of them; off by default because
other callers write `<CN0>` as total copy number.
"""

import math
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


def allele_length(value: object, index: int, alts: Sequence[str]) -> int | None:
    """|SVLEN| of the `index`-th ALT, or None if it is missing, fractional or not finite.

    A single value (SVLEN with Number=1) belongs to the ALT of a single-ALT record, or
    to the one symbolic ALT of a record with several. Otherwise it is not used."""
    if isinstance(value, tuple):
        value = value[index] if index < len(value) else None
    elif len(alts) > 1 and not is_only_symbolic(alts, index):
        value = None
    if value is None:
        return None
    try:
        length = float(value)  # ty: ignore[invalid-argument-type]
    except (TypeError, ValueError):
        return None
    return int(abs(length)) if math.isfinite(length) and length.is_integer() else None


def is_only_symbolic(alts: Sequence[str], index: int) -> bool:
    """Whether the `index`-th ALT is symbolic (`<...>`) and no other ALT is."""
    symbolic = [i for i, alt in enumerate(alts) if alt.startswith("<")]
    return symbolic == [index]


def read_panel_file(path: Path) -> pl.DataFrame:
    """One panel VCF/BCF as one row per ALT, `svlen` the |SVLEN| of that ALT."""
    columns: dict[str, list] = {name: [] for name in RECORD_SCHEMA}
    with closing(VCF(str(path), lazy=True, threads=2)) as vcf:
        for variant in vcf:
            info = variant.INFO
            af, svtype, end = info.get("AF"), info.get("SVTYPE"), info.get("END")
            svlen = info.get("SVLEN")
            alts = variant.ALT
            for index, alt in enumerate(alts):
                columns["chrom"].append(variant.CHROM)
                columns["pos"].append(variant.POS)
                columns["ref"].append(variant.REF)
                columns["alt"].append(alt)
                columns["svtype"].append(svtype)
                columns["end"].append(end)
                columns["af"].append(allele_frequency(af, index))
                columns["svlen"].append(allele_length(svlen, index, alts))
    return pl.DataFrame(columns, schema=RECORD_SCHEMA)


def read_panel_records(paths: Sequence[Path]) -> pl.DataFrame:
    """Stack panel files as chrom (bare names), pos, ref, alt, svtype, end, af, svlen."""
    records = pl.concat([read_panel_file(p) for p in paths], how="vertical")
    return records.with_columns(bare_chroms(pl.col("chrom")))


def is_snv() -> pl.Expr:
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
    """Covered intervals (chrom, start, stop) of records with AF >= `min_af`."""
    symbolic = pl.col("alt").str.starts_with("<")
    deletion = pl.col("svtype") == "DEL"
    end = pl.col("end")
    from_svlen = pl.col("pos") + pl.col("svlen")
    # A <DEL> without END (VCF 4.4 may omit it) ends at POS + |SVLEN|.
    end = pl.coalesce(
        end, pl.when(pl.col("alt").str.starts_with("<DEL")).then(from_svlen)
    )
    if phase3_deletions:
        deletion = (
            deletion
            | pl.col("alt").str.starts_with("<DEL")
            | (pl.col("alt") == "<CN0>")
        )
        end = pl.coalesce(pl.col("end"), from_svlen)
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

    A site is covered when the furthest stop of spans starting at or before it reaches it.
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
