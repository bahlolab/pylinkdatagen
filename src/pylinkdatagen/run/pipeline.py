"""Computation for `linkdatagen run`, in r997's stage order.

Pedigree, annotation, genotypes (VCF), sex check, Mendel check and action, sorting,
marker selection. Each stage is a plain function; `run_pipeline` chains them and
returns everything the writers need. Nothing here writes files.
"""

from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import polars as pl
from cyvcf2 import VCF

from pylinkdatagen.chromosomes import AUTOSOMES_AND_X, pseudoautosomal_regions
from pylinkdatagen.errors import InputError
from pylinkdatagen.io import pedigree as ped_io
from pylinkdatagen.io.annotation import Regions, in_regions
from pylinkdatagen.io.annotation_v2 import AnnotationHeader, read_annotation_v2
from pylinkdatagen.io.genotypes.vcf import VcfFilters, VcfReport, read_vcf
from pylinkdatagen.model import MISSING, Genotypes, Markers, Pedigree, SampleMap
from pylinkdatagen.qc import (
    MendelAction,
    MendelCheck,
    SexCheck,
    SexCheckPolicy,
    apply_mendel_action,
    enforce_sex_check,
    mendel_errors,
    sex_check,
)
from pylinkdatagen.selection import (
    OrderedMarkers,
    Selection,
    default_min_dist,
    select_markers,
    sort_markers,
)


@dataclass(frozen=True)
class RunConfig:
    """Options of one `linkdatagen run`."""

    ped: Path
    vcfs: tuple[Path, ...]
    annotation: Path
    pop: str
    binsize: float = 0.3
    min_dist: float | None = None
    mendel: MendelAction = MendelAction.REMOVE_SNPS
    sex_check: SexCheckPolicy = SexCheckPolicy.WARN
    filters: VcfFilters = field(default_factory=VcfFilters)
    absent_as_ref: bool = False
    sample_names: ped_io.SampleNames = field(default_factory=ped_io.SampleNames)
    regions: Regions | None = None

    @property
    def region_chromosomes(self) -> tuple[str, ...] | None:
        """Chromosomes named in `regions`, as the r997 tables and writers take them."""
        return tuple(self.regions) if self.regions else None


@dataclass(frozen=True)
class PedigreeInput:
    """The pedigree as read, built, and mapped to VCF samples."""

    frame: pl.DataFrame
    pedigree: Pedigree
    samples: SampleMap
    vcf_names: tuple[str, ...]


@dataclass(frozen=True)
class RunResult:
    """Everything the writers need, plus counts for the log."""

    inputs: PedigreeInput
    header: AnnotationHeader
    called: Markers
    called_genotypes: Genotypes
    vcf_report: VcfReport
    sex: SexCheck
    mendel: MendelCheck
    markers: Markers
    genotypes: Genotypes
    ordered: OrderedMarkers
    selection: Selection
    selected_rows: np.ndarray
    dropped_par: int


def vcf_sample_names(paths: Sequence[Path]) -> set[str]:
    """Every sample name in the VCF headers."""
    names: set[str] = set()
    for path in paths:
        vcf = VCF(str(path))
        names.update(vcf.samples)
        vcf.close()
    return names


def map_samples(
    frame: pl.DataFrame, available: set[str], renames: ped_io.SampleNames
) -> tuple[SampleMap, tuple[str, ...]]:
    """Genotyped pedigree rows and their VCF sample names, in pedigree order.

    An individual is genotyped when its IID (or its name in `renames`) is a VCF
    sample. Genotype columns are numbered in pedigree order. Two individuals
    resolving to the same VCF sample are an error.
    """
    columns: list[int] = []
    names: list[str] = []
    owner: dict[str, tuple[str, str]] = {}
    for fid, iid in frame.select("fid", "iid").iter_rows():
        name = renames.name(fid, iid)
        if name not in available:
            columns.append(0)
            continue
        if name in owner:
            first = " ".join(owner[name])
            raise InputError(
                f"pedigree individuals {first} and {fid} {iid} both match VCF sample "
                f"{name}; give 'FID IID name' lines in --sample-names to tell them apart"
            )
        owner[name] = (fid, iid)
        names.append(name)
        columns.append(len(names))
    if not names:
        raise InputError("no pedigree individual matches a VCF sample name")
    return SampleMap(columns=tuple(columns)), tuple(names)


def load_pedigree(config: RunConfig) -> PedigreeInput:
    """Read and check the pedigree and match it to the VCF samples."""
    frame = ped_io.read_pedigree(config.ped)
    built = ped_io.build_pedigree(frame)
    samples, names = map_samples(
        frame, vcf_sample_names(config.vcfs), config.sample_names
    )
    return PedigreeInput(frame, built, samples, names)


def in_pseudoautosomal(regions: Sequence[tuple[int, int]]) -> pl.Expr:
    """Rows on X inside the given pseudoautosomal regions."""
    inside = pl.lit(False)
    for start, end in regions:
        inside = inside | pl.col("pos").is_between(start, end)
    return (pl.col("chrom") == "X") & inside


def load_annotation(config: RunConfig) -> tuple[Markers, AnnotationHeader, int]:
    """Annotation markers usable for `pop`: autosomes and X, outside the X PARs.

    PAR markers are dropped until they can be treated as autosomal (divergence 17).
    """
    markers, header = read_annotation_v2(config.annotation)
    if config.pop not in header.populations:
        raise InputError(
            f"population {config.pop} is not in {config.annotation}; "
            f"choose from {', '.join(header.populations)}"
        )
    frame = markers.frame.filter(
        pl.col("chrom").is_in(AUTOSOMES_AND_X) & pl.col(config.pop).is_not_null()
    )
    if config.regions:
        frame = in_regions(frame, config.regions)
    dropped = 0
    if (frame["chrom"] == "X").any():
        build = header.meta.get("build", "")
        par = in_pseudoautosomal(pseudoautosomal_regions(build))
        dropped = frame.filter(par).height
        frame = frame.filter(~par)
    if frame.is_empty():
        raise InputError("no annotation markers left after filtering")
    return Markers(frame, markers.format, markers.freq_allele), header, dropped


def keep_called(markers: Markers, genotypes: Genotypes) -> tuple[Markers, Genotypes]:
    """Drop annotation sites with no call in any sample."""
    keep = (genotypes.calls != MISSING).any(axis=1)
    if not keep.any():
        raise InputError("no annotation site has a genotype call in the VCFs")
    return (
        Markers(
            markers.frame.filter(pl.Series(keep)), markers.format, markers.freq_allele
        ),
        Genotypes(
            genotypes.marker_ids[keep], genotypes.sample_ids, genotypes.calls[keep]
        ),
    )


def rows_by_id(
    markers: Markers, ordered: OrderedMarkers, rows: np.ndarray
) -> np.ndarray:
    """Rows of `markers` holding the given rows of the ordered markers."""
    index = {marker: i for i, marker in enumerate(markers.frame["id"].to_list())}
    ids = ordered.markers.frame["id"].to_list()
    return np.array([index[ids[r]] for r in rows], dtype=np.int64)


def run_pipeline(config: RunConfig) -> RunResult:
    """Run every stage and return the results for writing."""
    inputs = load_pedigree(config)
    markers, header, dropped_par = load_annotation(config)
    sample_ids = ped_io.sample_ids(inputs.frame, inputs.samples)
    genotypes, vcf_report = read_vcf(
        config.vcfs,
        markers,
        inputs.vcf_names,
        sample_ids,
        config.filters,
        config.absent_as_ref,
    )
    called, called_genotypes = keep_called(markers, genotypes)
    sex = sex_check(called, called_genotypes, inputs.pedigree, inputs.samples)
    enforce_sex_check(sex, inputs.pedigree, config.sex_check)
    mendel = mendel_errors(called, called_genotypes, inputs.pedigree, inputs.samples)
    kept, kept_genotypes = apply_mendel_action(
        called, mendel, inputs.pedigree, inputs.samples, config.mendel
    )
    ordered = sort_markers(kept, config.region_chromosomes)
    min_dist = (
        config.min_dist
        if config.min_dist is not None
        else default_min_dist(config.binsize)
    )
    selection = select_markers(ordered, config.pop, config.binsize, min_dist)
    return RunResult(
        inputs=inputs,
        header=header,
        called=called,
        called_genotypes=called_genotypes,
        vcf_report=vcf_report,
        sex=sex,
        mendel=mendel,
        markers=kept,
        genotypes=kept_genotypes,
        ordered=ordered,
        selection=selection,
        selected_rows=rows_by_id(kept, ordered, selection.rows),
        dropped_par=dropped_par,
    )
