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
    TEXT_SUFFIX,
    AlleleCalls,
    AnnotationFormat,
    Genotypes,
    MarkerCalls,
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


def intersect[G: MarkerCalls](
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
            "id": genotypes.marker_ids,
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
    return (
        markers.with_frame(joined.drop("_row")),
        genotypes.take(rows),
        report,
    )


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
        pl.when("flip").then(complement(pl.col(c))).otherwise(c).alias(c)
        for c in ("first", "second")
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
    return markers.with_frame(frame)


def allele_b_frequencies(markers: Markers, populations: tuple[str, ...]) -> Markers:
    """The markers with each of `populations` giving the frequency of allele B.

    Legacy annotations give allele A; the population fit counts allele B, as the
    recoded genotypes do. Markers that already hold allele B are returned as they are.
    """
    if markers.freq_allele == "B":
        return markers
    frame = markers.frame.with_columns(
        (1 - pl.col(pop)).alias(pop) for pop in populations
    ).drop(
        f"{pop}{TEXT_SUFFIX}"
        for pop in populations
        if f"{pop}{TEXT_SUFFIX}" in markers.frame.columns
    )
    return dataclasses.replace(markers.with_frame(frame), freq_allele="B")


NO_ALLELE = np.uint32(0xFFFF_FFFF)
"""Code of an allele that is not one character; it is no Unicode code point."""


def allele_codes(alleles: pl.Series) -> np.ndarray:
    """Each one-character allele's code point, else `NO_ALLELE`, as a column."""
    text = alleles.to_numpy().astype(str)
    # Each row is `itemsize // 4` code points; an empty column still has one.
    points = text.view(np.uint32).reshape(len(text), text.dtype.itemsize // 4)
    single = (points[:, 0] != 0) & (points[:, 1:] == 0).all(axis=1)
    return np.where(single, points[:, 0], NO_ALLELE).astype(np.uint32)[:, None]


def require_unique_names(markers: Markers) -> None:
    """Stop if two markers would be printed under the same name.

    r997 matches and orders legacy Illumina markers by `rs_name` but prints each by its
    `Probe_set_ID` (`Markers.name_column`). Two markers with one probe ID could not be
    told apart in the output files.
    """
    names = markers.frame[markers.name_column]
    duplicated = names.filter(names.is_duplicated()).unique().sort()
    if len(duplicated):
        shown = ", ".join(duplicated.head(5).to_list())
        raise InputError(
            f"{len(duplicated)} marker names appear more than once in the "
            f"annotation's {markers.name_column} column, such as {shown}."
        )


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
        pl.when(known).then(pick("first", "second")).otherwise(pl.lit("?")).alias(name)
        for name, pick in (("lo", pl.min_horizontal), ("hi", pl.max_horizontal))
    )
    lo, hi = allele_codes(ordered["lo"]), allele_codes(ordered["hi"])
    # Each `U2` call is two code points; a one-character call ends in 0. Both views
    # use the native byte order, as `allele_codes` does.
    pairs = np.ascontiguousarray(calls.calls, dtype="U2")
    points = pairs.view(np.uint32).reshape(*pairs.shape, 2)
    first, second = points[..., 0], points[..., 1]
    codes = np.full(pairs.shape, MISSING, dtype=np.int8)
    codes[(first == lo) & (second == lo)] = 0
    codes[(first == lo) & (second == hi)] = 1
    codes[(first == hi) & (second == hi)] = 2
    dash = ord("-")
    unrecoded = int(((codes == MISSING) & ((first != dash) | (second != dash))).sum())
    genotypes = Genotypes(
        marker_ids=calls.marker_ids, sample_ids=calls.sample_ids, calls=codes
    )
    return flip_bottom_strand_frequencies(markers), genotypes, unrecoded
