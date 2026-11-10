"""Join genotypes to the annotation and recode Illumina allele calls.

Follows r997 `check_geno_markers` (linkdatagen.pl L2667-2715) and
`recode_illumina_data` (L2859-2943).
"""

import dataclasses
from dataclasses import dataclass

import numpy as np
import polars as pl

from pylinkdatagen.errors import InputError
from pylinkdatagen.model import (
    HAPMAP_POPULATIONS,
    MISSING,
    AlleleCalls,
    AnnotationFormat,
    Genotypes,
    Markers,
)

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


@dataclass(frozen=True)
class MatchReport:
    """Marker counts before and after joining genotypes to the annotation."""

    annotation: int
    genotyped: int
    absent_from_annotation: int
    absent_from_genotypes: int
    matched: int


def intersect[G: (Genotypes, AlleleCalls)](
    markers: Markers, genotypes: G
) -> tuple[Markers, G, MatchReport]:
    """Keep markers present in both inputs, in annotation order.

    Marker IDs must be unique in both; apply `dedupe_last` to the annotation first.
    """
    if (duplicate := markers.duplicate_id()) is not None:
        raise ValueError(
            f"intersect needs unique annotation IDs ({duplicate} repeats); "
            "apply dedupe_last."
        )
    index = pl.DataFrame(
        {
            "id": genotypes.marker_ids.tolist(),
            "_row": np.arange(len(genotypes.marker_ids)),
        },
        schema={"id": pl.String, "_row": pl.Int64},
    )
    joined = markers.frame.join(index, on="id", how="inner", maintain_order="left")
    rows = joined["_row"].to_numpy()
    report = MatchReport(
        annotation=markers.frame.height,
        genotyped=len(genotypes.marker_ids),
        absent_from_annotation=len(genotypes.marker_ids) - joined.height,
        absent_from_genotypes=markers.frame.height - joined.height,
        matched=joined.height,
    )
    matched_markers = dataclasses.replace(markers, frame=joined.drop("_row"))
    matched_genotypes = dataclasses.replace(
        genotypes, marker_ids=genotypes.marker_ids[rows], calls=genotypes.calls[rows]
    )
    return matched_markers, matched_genotypes, report


def complement(alleles: pl.Expr) -> pl.Expr:
    """The complementary base on the other strand."""
    return alleles.replace_strict(COMPLEMENT, default=None)


def top_strand_alleles(markers: Markers) -> pl.DataFrame:
    """Each marker's two alleles on the strand FinalReport Top calls use.

    Legacy files give `snp_type` (such as `T/G`), complemented when out of
    alphabetical order; universal files give A and B, complemented on the B strand.
    """
    frame = markers.frame
    if markers.format is AnnotationFormat.ILLUMINA_LEGACY:
        first = frame["snp_type"].str.extract(r"([ACGT])/[ACGT]")
        second = frame["snp_type"].str.extract(r"[ACGT]/([ACGT])")
        flip = first > second
    else:
        first, second = frame["allele_a"], frame["allele_b"]
        flip = frame["topbot"] == "B"
    alleles = pl.DataFrame({"first": first, "second": second, "flip": flip})
    return alleles.select(
        pl.when("flip")
        .then(complement(pl.col("first")))
        .otherwise("first")
        .alias("first"),
        pl.when("flip")
        .then(complement(pl.col("second")))
        .otherwise("second")
        .alias("second"),
    )


def check_unambiguous(markers: Markers, alleles: pl.DataFrame) -> None:
    """Raise unless each legacy Illumina SNP's first Top-strand allele is A.

    r997 recodes legacy files assuming this, which holds for every unambiguous SNP
    and fails for C/G SNPs kept with `keep_ambiguous`. SNPs whose `snp_type` could
    not be parsed are skipped; their calls become missing.
    """
    if markers.format is not AnnotationFormat.ILLUMINA_LEGACY:
        return
    broken = markers.frame.select("id", "snp_type").filter(alleles["first"] != "A")
    if broken.height:
        snp, snp_type = broken.row(0)
        raise InputError(
            f"Legacy Illumina SNP {snp} ({snp_type}) is strand-ambiguous and cannot "
            "be recoded from a legacy annotation. Run without keeping ambiguous SNPs."
        )


def flip_bottom_strand_frequencies(markers: Markers) -> Markers:
    """Frequencies become 1 - p on universal B-strand markers, as r997 recodes them."""
    if markers.format is not AnnotationFormat.UNIVERSAL:
        return markers
    bottom = pl.col("topbot") == "B"
    frame = markers.frame.with_columns(
        pl.when(bottom).then(1 - pl.col(pop)).otherwise(pl.col(pop)).alias(pop)
        for pop in HAPMAP_POPULATIONS
    )
    return dataclasses.replace(markers, frame=frame)


def recode_illumina(
    markers: Markers, calls: AlleleCalls
) -> tuple[Markers, Genotypes, int]:
    """Recode matched Top-strand allele pairs to -1/0/1/2.

    With alleles ordered alphabetically as x < y, `xx` is 0, `xy` is 1, `yy` is 2 and
    `--` is missing. Any other pair also becomes missing and is counted, as r997
    reports it. Returns the markers with frequencies flipped where r997 flips them.
    """
    alleles = top_strand_alleles(markers)
    check_unambiguous(markers, alleles)
    same = alleles.filter(pl.col("first") == pl.col("second"))
    if same.height:
        raise InputError(f"Annotation has the same allele twice: {same.row(0)}")
    known = pl.col("first").is_not_null() & pl.col("second").is_not_null()
    ordered = alleles.select(
        pl.when(known)
        .then(pl.min_horizontal("first", "second"))
        .otherwise(pl.lit("?"))
        .alias("lo"),
        pl.when(known)
        .then(pl.max_horizontal("first", "second"))
        .otherwise(pl.lit("?"))
        .alias("hi"),
    )
    lo = ordered["lo"].to_numpy().astype(str)[:, None]
    hi = ordered["hi"].to_numpy().astype(str)[:, None]
    pairs = calls.calls
    codes = np.full(pairs.shape, MISSING, dtype=np.int8)
    codes[pairs == np.char.add(lo, lo)] = 0
    codes[pairs == np.char.add(lo, hi)] = 1
    codes[pairs == np.char.add(hi, hi)] = 2
    unrecoded = int(((codes == MISSING) & (pairs != "--")).sum())
    genotypes = Genotypes(
        marker_ids=calls.marker_ids, sample_ids=calls.sample_ids, calls=codes
    )
    return flip_bottom_strand_frequencies(markers), genotypes, unrecoded
