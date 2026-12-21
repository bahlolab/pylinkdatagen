"""What every linkage-program writer takes, and r997's rules for laying out outputs.

Chromosome slots: numbered chromosomes keep their number, X is 23, and everything else
(Y, MT, XY) is 24, which no writer prints.
"""

from collections.abc import Collection, Iterable
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import polars as pl

from pylinkdatagen.chromosomes import (
    OTHER,
    X_CHROMOSOME,
    chromosome_numbers,
    included_chromosomes,
)
from pylinkdatagen.map_order import require_sex_positions
from pylinkdatagen.model import AnnotationFormat, Genotypes, Markers, SampleMap

OTHER_CHROMOSOME = 24


@dataclass(frozen=True)
class LinkageData:
    """Selected markers with their genotypes and the pedigree, ready for a writer.

    `markers` is in output order and `freq` is of `freq_allele`. `genotyped[j]` is the
    pedigree row of `calls` column j. `chromosomes` may include slots with no markers. `wanted`
    holds the chromosomes the run was asked for, also those left out of `chromosomes`.
    `asked` is the set that `--regions` names (1 to 23 without it), whose stale files go.
    `sex_map` says `markers` also holds `cm_male` and `cm_female`, for the MERLIN maps.
    """

    markers: pl.DataFrame
    calls: np.ndarray
    pedigree: pl.DataFrame
    genotyped: tuple[int, ...]
    chromosomes: tuple[int, ...]
    stem: str
    freq_allele: str = "A"
    sex_map: bool = False
    wanted: tuple[int, ...] = ()
    asked: tuple[int, ...] = tuple(range(1, X_CHROMOSOME + 1))

    def slot_rows(self, slot: int) -> np.ndarray:
        """Rows of `markers` (and `calls`) on one chromosome slot, in order."""
        return np.flatnonzero(self.markers["slot"].to_numpy() == slot)

    def slot_markers(self, slot: int) -> pl.DataFrame:
        return self.markers[self.slot_rows(slot)]

    def written_rows(self) -> np.ndarray:
        """Rows on every slot in `chromosomes`, slot by slot: the whole-genome order."""
        return np.concatenate(
            [self.slot_rows(c) for c in self.chromosomes] or [np.array([], int)]
        )

    def calls_column(self) -> dict[int, int]:
        """Pedigree row to `calls` column, for genotyped rows."""
        return {row: column for column, row in enumerate(self.genotyped)}


def linkage_chromosome(chrom: pl.Expr) -> pl.Expr:
    """r997's chromosome slot: its chromosome number, with others in slot 24."""
    number = chromosome_numbers(chrom)
    return pl.when(number == OTHER).then(OTHER_CHROMOSOME).otherwise(number)


def output_chromosomes(
    present: Iterable[int],
    regions: Collection[str] | None = None,
    include_x: bool = True,
) -> tuple[int, ...]:
    """Slots r997's writers print files for, from those present before selection.

    Of the chromosomes that `regions` names, X is written even with no X markers and an
    autosome only when it has markers. `include_x=False` is r997's `-noX`.
    """
    have = set(present)
    autosomes = [
        c for c in included_chromosomes(regions) if c < X_CHROMOSOME and c in have
    ]
    x_wanted = ("X" in regions) if regions else X_CHROMOSOME in have
    return tuple(autosomes + ([X_CHROMOSOME] if include_x and x_wanted else []))


def wanted_chromosomes(
    present: Iterable[int], regions: Collection[str] | None = None
) -> tuple[int, ...]:
    """Chromosomes the run is asked for: those `regions` names, else those present."""
    have = set(present)
    return tuple(c for c in included_chromosomes(regions) if regions or c in have)


def output_directory(prefix: str | None, program: str) -> Path:
    """r997's directory for a program's files: `<prefix>_<program>` or `<program>`."""
    return Path(f"{prefix}_{program}" if prefix is not None else program)


def allele_one_frequency(freq: np.ndarray, freq_allele: str) -> np.ndarray:
    """Frequency of allele 1 (A) from the annotation's frequency of `freq_allele`."""
    match freq_allele:
        case "A":
            return freq
        case "B":
            return 1 - freq
        case _:
            raise ValueError(f"frequency allele must be A or B, not {freq_allele!r}")


def sex_columns() -> list[pl.Expr]:
    """`cm_female` and `cm_male` as the MERLIN map writes them.

    MINX reads only the female column on X and the annotations have no male X map, so
    on X the female position is `cm_female` when every selected X marker has one, else
    `cm` for all of X (never a mix of the two maps), and the male position repeats it.
    """
    on_x = linkage_chromosome(pl.col("chrom")) == X_CHROMOSOME
    female = pl.col("cm_female").fill_nan(None)
    complete = (female.is_not_null() | ~on_x).all()
    x_female = pl.when(complete).then(female).otherwise(pl.col("cm"))
    return [
        pl.when(on_x).then(x_female).otherwise(pl.col("cm_male")).alias("cm_male"),
        pl.when(on_x).then(x_female).otherwise(pl.col("cm_female")).alias("cm_female"),
    ]


def marker_fields(markers: Markers, pop: str, sex_map: bool = False) -> pl.DataFrame:
    """The fields writers print for every annotated marker.

    Legacy Illumina prints the rs name as `rsid`, where r997 prints `Probe_set_ID`
    (divergence 48). `sex_map` adds `cm_male` and `cm_female`.
    """
    legacy = markers.format is AnnotationFormat.ILLUMINA_LEGACY
    return markers.frame.select(
        linkage_chromosome(pl.col("chrom")).alias("slot"),
        "chrom",
        pl.col("id").alias("name"),
        (pl.col("id") if legacy else pl.coalesce("rsid", "id")).alias("rsid"),
        "cm",
        *(sex_columns() if sex_map else ()),
        "pos",
        pl.col(pop).alias("freq"),
    )


def linkage_data(
    markers: Markers,
    genotypes: Genotypes,
    rows: np.ndarray,
    pedigree: pl.DataFrame,
    samples: SampleMap,
    pop: str,
    chromosomes: tuple[int, ...],
    stem: str,
    wanted: tuple[int, ...] = (),
    asked: tuple[int, ...] = tuple(range(1, X_CHROMOSOME + 1)),
    sex_map: bool = False,
) -> LinkageData:
    """A writer's input from row-aligned markers and genotypes and selected `rows`."""
    genotyped = tuple(samples.genotyped())
    if genotypes.calls.shape[1] != len(genotyped):
        raise ValueError("genotypes need one column per genotyped pedigree row.")
    fields = marker_fields(markers.with_frame(markers.frame[rows]), pop, sex_map)
    if sex_map:
        require_sex_positions(fields)
    return LinkageData(
        markers=fields,
        calls=genotypes.calls[rows],
        pedigree=pedigree,
        genotyped=genotyped,
        chromosomes=chromosomes,
        stem=stem,
        freq_allele=markers.freq_allele,
        sex_map=sex_map,
        wanted=wanted,
        asked=asked,
    )


def individual_calls(
    data: LinkageData, rows: np.ndarray, table: np.ndarray
) -> list[str]:
    """Each pedigree row's calls as text via `table[code + 1]`, missing if ungenotyped."""
    columns = data.calls_column()
    return [
        "".join(table[data.calls[rows, columns[i]] + 1].tolist())
        if i in columns
        else table[0] * len(rows)
        for i in range(data.pedigree.height)
    ]
