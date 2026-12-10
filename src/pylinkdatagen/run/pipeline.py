"""Computation for `linkdatagen run`, in r997's stage order.

Pedigree, annotation, genotypes (VCF), sex check, Mendel check and action, optional
WFHBS removal, sorting, marker selection. `read_inputs` reads the pedigree,
annotation and VCF headers; the genotypes are read once the annotation is
filtered; every other stage is a pure function. `run_pipeline` chains them and returns everything the writers need.
Nothing here writes files.
"""

from collections.abc import Callable, Sequence
from contextlib import ExitStack
from dataclasses import dataclass, field
from pathlib import Path

import polars as pl

from pylinkdatagen import tool_version
from pylinkdatagen.chromosomes import AUTOSOMES_AND_X, pseudoautosomal_regions
from pylinkdatagen.errors import InputError
from pylinkdatagen.io import pedigree as ped_io
from pylinkdatagen.io.annotation import Regions, in_regions, region_mask
from pylinkdatagen.io.annotation_v2 import AnnotationHeader, read_annotation_v2
from pylinkdatagen.io.genotypes.brlmm import tally
from pylinkdatagen.io.genotypes.vcf import (
    AbsentFill,
    VcfFilters,
    VcfReport,
    check_ref_mismatch,
    peek_vcfs,
    read_vcf,
)
from pylinkdatagen.map_order import require_map_order
from pylinkdatagen.model import (
    MISSING,
    CallTallies,
    Genotypes,
    Markers,
    Pedigree,
    SampleMap,
    subset_rows,
)
from pylinkdatagen.options import (
    ABSENT_WINDOW,
    MendelAction,
    RelatednessCheckPolicy,
    SexCheckPolicy,
    WfhbsMode,
)
from pylinkdatagen.population_fit import (
    PopulationFit,
    autosomal_rows,
    population_fit,
)
from pylinkdatagen.qc import (
    MaskedX,
    MendelCheck,
    SexCall,
    SexCheck,
    check_masked_calls,
    enforce_absolute_sex_check,
    enforce_sex_check,
    mask_unknown_sex_x,
    masked_individuals,
    mendel_action_calls,
    mendel_errors,
    mendel_keep,
    qc_inputs,
    sex_calls,
    sex_check,
    wfhbs_mask,
)
from pylinkdatagen.relatedness import (
    RelatednessCheck,
    RelatednessSummary,
    enforce_relatedness_check,
    relatedness_check,
    summarise_relatedness,
)
from pylinkdatagen.run.complexity import family_bits
from pylinkdatagen.run.samples import (
    SampleMatching,
    check_affection,
    no_match_message,
    sample_matching,
)
from pylinkdatagen.selection import (
    OrderedMarkers,
    Selection,
    default_min_dist,
    select_markers,
    sort_markers,
)
from pylinkdatagen.tables import require_calls
from pylinkdatagen.writers.common import LinkageData, linkage_data, output_chromosomes


@dataclass(frozen=True)
class CallableBeds:
    """`--callable` BEDs: one for every sample, and per-sample ones that override it."""

    shared: Path | None = None
    per_sample: dict[str, Path] = field(default_factory=dict)

    def for_samples(self, samples: Sequence[str]) -> dict[str, Path]:
        """Each sample's BED, its own if given, else the shared one."""
        shared = {s: self.shared for s in samples} if self.shared else {}
        return shared | self.per_sample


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
    wfhbs: WfhbsMode = WfhbsMode.OFF
    sex_check: SexCheckPolicy = SexCheckPolicy.WARN
    filters: VcfFilters = field(default_factory=VcfFilters)
    absent_as_ref: bool = False
    absent_window: int = ABSENT_WINDOW
    callable_beds: CallableBeds = field(default_factory=CallableBeds)
    sample_names: ped_io.SampleNames = field(default_factory=ped_io.SampleNames)
    regions: Regions | None = None
    duplicate_vcfs: tuple[Path, ...] = ()
    """Repeats of files in `vcfs`, dropped before the run (see `unique_files`)."""
    relatedness_check: RelatednessCheckPolicy = RelatednessCheckPolicy.WARN

    @property
    def region_chromosomes(self) -> tuple[str, ...] | None:
        """Chromosomes named in `regions`, as the r997 tables and writers take them."""
        return tuple(self.regions) if self.regions else None

    @property
    def resolved_min_dist(self) -> float:
        """`min_dist`, or r997's default for `binsize` when not given (0 is valid)."""
        if self.min_dist is not None:
            return self.min_dist
        return default_min_dist(self.binsize)

    def absent_fill(self, samples: Sequence[str]) -> AbsentFill | None:
        """How the VCF reader fills absent calls for `samples`, if at all."""
        if not self.absent_as_ref:
            return None
        return AbsentFill(self.absent_window, self.callable_beds.for_samples(samples))


@dataclass(frozen=True)
class RawInputs:
    """The files a run reads before genotypes: pedigree, annotation, VCF samples."""

    pedigree: pl.DataFrame
    markers: Markers
    header: AnnotationHeader
    vcf_samples: set[str]


@dataclass(frozen=True)
class PedigreeInput:
    """The pedigree as read, built, and mapped to VCF samples."""

    frame: pl.DataFrame
    pedigree: Pedigree
    samples: SampleMap
    vcf_names: tuple[str, ...]
    matching: SampleMatching

    @property
    def sample_ids(self) -> tuple[tuple[str, str], ...]:
        """(FID, IID) of each genotyped individual, in genotype column order."""
        return ped_io.sample_ids(self.frame, self.samples)


@dataclass(frozen=True)
class RunResult:
    """Everything the writers need, plus counts for the log."""

    inputs: PedigreeInput
    header: AnnotationHeader
    called: Markers
    called_genotypes: Genotypes
    call_tallies: CallTallies
    vcf_report: VcfReport
    sex: SexCheck
    masked_x: list[MaskedX]
    """Individuals of unknown sex whose X calls were set missing."""
    mendel: MendelCheck
    after_mendel: int
    """Markers left after the Mendel action, before WFHBS removal."""
    markers: Markers
    genotypes: Genotypes
    ordered: OrderedMarkers
    selection: Selection
    linkage: LinkageData
    dropped_par: int
    population_fit: PopulationFit
    relatedness: RelatednessCheck | None = None
    """None when the relatedness check is off."""


@dataclass(frozen=True)
class MarkerCounts:
    """Markers left at each stage."""

    pseudoautosomal_dropped: int
    called: int
    after_mendel: int
    after_wfhbs: int
    selected: int


@dataclass(frozen=True)
class RunSummary:
    """Counts and settings recorded in run.json."""

    tool: str
    annotation: dict[str, str]
    population: str
    vcfs: list[str]
    duplicate_vcfs: list[str]
    samples: list[str]
    filters: VcfFilters
    absent_as_ref: bool
    absent_window: int
    callable: dict[str, str]
    vcf: VcfReport
    markers: MarkerCounts
    mendel_action: str
    mendel_errors: int
    wfhbs: str
    binsize: float
    min_dist: float
    sex: list[SexCall]
    """The absolute sex check of each genotyped individual."""
    x_masked: list[MaskedX]
    """Individuals of unknown sex whose X calls were set missing (`warn` only)."""
    sample_matching: SampleMatching
    population_fit: PopulationFit
    relatedness: RelatednessSummary | None = None
    merlin_bits: dict[str, int] = field(default_factory=dict)
    """2n - f of each family in the written pedigree (see `complexity`)."""


def read_inputs(config: RunConfig, file_samples: set[str]) -> RawInputs:
    """Read the pedigree and the annotation, with the VCFs' `file_samples`."""
    markers, header = read_annotation_v2(config.annotation)
    return RawInputs(
        pedigree=ped_io.read_pedigree(config.ped),
        markers=markers,
        header=header,
        vcf_samples=file_samples,
    )


def map_samples(
    frame: pl.DataFrame, available: set[str], renames: ped_io.SampleNames
) -> tuple[SampleMap, tuple[str, ...]]:
    """Genotyped pedigree rows and their VCF sample names, in pedigree order.

    An individual is genotyped when its IID (or its name in `renames`) is a VCF
    sample. Genotype columns are numbered in pedigree order. Two individuals
    resolving to the same VCF sample are an error.
    """
    columns: list[int] = []
    # Each matched VCF sample name and its individual, in pedigree order.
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
        columns.append(len(owner))
    if not owner:
        looked_for = [renames.name(*ids) for ids in frame.select("fid", "iid").rows()]
        raise InputError(no_match_message(looked_for, available))
    return SampleMap(columns=tuple(columns)), tuple(owner)


def match_pedigree(
    frame: pl.DataFrame, available: set[str], renames: ped_io.SampleNames
) -> PedigreeInput:
    """Check the pedigree and match its individuals to VCF samples."""
    built = ped_io.build_pedigree(frame)
    check_affection(frame)
    samples, names = map_samples(frame, available, renames)
    matching = sample_matching(frame, samples, renames, names, available)
    return PedigreeInput(frame, built, samples, names, matching)


def check_population(header: AnnotationHeader, pop: str) -> None:
    """Stop unless the annotation has frequencies for `pop`."""
    if pop not in header.populations:
        raise InputError(
            f"population {pop} is not in the annotation; "
            f"choose from {', '.join(header.populations)}"
        )


def filter_chromosomes(markers: Markers, pop: str, regions: Regions | None) -> Markers:
    """Markers on autosomes and X with a `pop` frequency, inside `regions` if given."""
    frame = markers.frame.filter(
        pl.col("chrom").is_in(AUTOSOMES_AND_X) & pl.col(pop).is_not_null()
    )
    if regions:
        frame = in_regions(frame, regions)
    return markers.with_frame(frame)


def drop_pseudoautosomal(markers: Markers, build: str) -> tuple[Markers, int]:
    """Markers outside the build's X PARs, and how many were dropped.

    PAR markers are dropped until they can be treated as autosomal (divergence 17).
    The build only matters, and must be known, when there are X markers.
    """
    frame = markers.frame
    if not (frame["chrom"] == "X").any():
        return markers, 0
    par = region_mask({"X": list(pseudoautosomal_regions(build))})
    kept = frame.filter(~par)
    require_markers(kept)
    return markers.with_frame(kept), frame.height - kept.height


def require_markers(frame: pl.DataFrame) -> None:
    """Stop when filtering left no annotation markers."""
    if frame.is_empty():
        raise InputError("no annotation markers left after filtering")


def keep_called(markers: Markers, genotypes: Genotypes) -> tuple[Markers, Genotypes]:
    """Drop annotation sites with no call in any sample."""
    keep = (genotypes.calls != MISSING).any(axis=1)
    if not keep.any():
        raise InputError("no annotation site has a genotype call in the VCFs")
    return subset_rows(markers, genotypes, keep)


def linkage_input(
    ordered: OrderedMarkers,
    selection: Selection,
    genotypes: Genotypes,
    inputs: PedigreeInput,
    config: RunConfig,
) -> LinkageData:
    """The writers' input: selected markers and calls in output order."""
    return linkage_data(
        ordered.markers,
        ordered.genotypes(genotypes),
        selection.rows,
        inputs.frame,
        inputs.samples,
        config.pop,
        output_chromosomes(ordered.present(), config.region_chromosomes),
        ped_io.output_stem(config.ped),
    )


RelatednessReport = Callable[[RelatednessCheck], None]
"""Called with the relatedness check before its policy is applied."""


def check_relatedness(
    markers: Markers,
    genotypes: Genotypes,
    inputs: PedigreeInput,
    config: RunConfig,
    report: RelatednessReport | None = None,
) -> RelatednessCheck | None:
    """Compare observed relatedness with the pedigree, unless the check is off.

    `report` sees the check before `fail` can stop the run, so its table can be
    written first.
    """
    if config.relatedness_check is RelatednessCheckPolicy.OFF:
        return None
    check = relatedness_check(
        markers, genotypes, inputs.pedigree, inputs.samples, config.pop
    )
    if report is not None:
        report(check)
    enforce_relatedness_check(check, config.relatedness_check)
    return check


def run_pipeline(
    config: RunConfig,
    on_matching: Callable[[SampleMatching], None] | None = None,
    relatedness_report: RelatednessReport | None = None,
) -> RunResult:
    """Run every stage and return the results for writing.

    `on_matching`, if given, receives the sample matching report as soon as the
    pedigree is matched, before the long stages and whether or not they succeed.
    """
    with ExitStack() as stack:
        file_samples, vcfs = peek_vcfs(config.vcfs, stack)
        raw = read_inputs(config, file_samples)
        inputs = match_pedigree(raw.pedigree, raw.vcf_samples, config.sample_names)
        if on_matching:
            on_matching(inputs.matching)
        check_population(raw.header, config.pop)
        usable = filter_chromosomes(raw.markers, config.pop, config.regions)
        require_markers(usable.frame)
        markers, dropped_par = drop_pseudoautosomal(
            usable, raw.header.meta.get("build", "")
        )
        require_map_order(markers.frame, str(config.annotation))
        genotypes, vcf_report = read_vcf(
            config.vcfs,
            markers,
            inputs.vcf_names,
            inputs.sample_ids,
            config.filters,
            config.absent_fill(inputs.vcf_names),
            build=raw.header.meta.get("build"),
            handles=vcfs,
        )
    check_ref_mismatch(vcf_report, config.filters.max_ref_mismatch)
    called, called_genotypes = keep_called(markers, genotypes)
    tallies = tally(called_genotypes.calls)
    require_calls(inputs.sample_ids, tallies)
    qc = qc_inputs(called, called_genotypes, inputs.pedigree, inputs.samples)
    sex = sex_check(qc, config.sex_check)
    enforce_sex_check(sex, inputs.pedigree, config.sex_check)
    enforce_absolute_sex_check(sex, inputs.pedigree, config.sex_check)
    masked_x: list[MaskedX] = []
    if config.sex_check is SexCheckPolicy.WARN:
        masked_x = masked_individuals(sex, inputs.pedigree)
    if masked_x:
        called_genotypes = mask_unknown_sex_x(
            called_genotypes, qc.classes, sex, inputs.samples
        )
        check_masked_calls(called_genotypes, masked_x, sex, inputs.samples)
        called, called_genotypes = keep_called(called, called_genotypes)
        tallies = tally(called_genotypes.calls)
        qc = qc_inputs(called, called_genotypes, inputs.pedigree, inputs.samples)
    relatedness = check_relatedness(
        called, called_genotypes, inputs, config, relatedness_report
    )
    mendel = mendel_errors(qc)
    action_calls = mendel_action_calls(mendel, config.mendel)
    consistent = mendel_keep(mendel, config.mendel)
    fit = population_fit(
        *subset_rows(called, action_calls, consistent),
        inputs.pedigree,
        inputs.samples,
        raw.header.populations,
        config.pop,
        usable_sites=autosomal_rows(markers).size,
    )
    keep = consistent & ~wfhbs_mask(action_calls, mendel, config.wfhbs)
    kept, kept_genotypes = subset_rows(called, action_calls, keep)
    ordered = sort_markers(kept, config.region_chromosomes)
    selection = select_markers(
        ordered, config.pop, config.binsize, config.resolved_min_dist
    )
    return RunResult(
        inputs=inputs,
        header=raw.header,
        called=called,
        called_genotypes=called_genotypes,
        call_tallies=tallies,
        vcf_report=vcf_report,
        sex=sex,
        masked_x=masked_x,
        mendel=mendel,
        after_mendel=int(consistent.sum()),
        markers=kept,
        genotypes=kept_genotypes,
        ordered=ordered,
        selection=selection,
        linkage=linkage_input(ordered, selection, kept_genotypes, inputs, config),
        dropped_par=dropped_par,
        population_fit=fit,
        relatedness=relatedness,
    )


def summarise(result: RunResult, config: RunConfig) -> RunSummary:
    """The run's counts and settings."""
    fill = config.absent_fill(result.inputs.vcf_names)
    return RunSummary(
        tool=tool_version(),
        annotation={"path": str(config.annotation), **result.header.meta},
        population=config.pop,
        vcfs=[str(p) for p in config.vcfs],
        duplicate_vcfs=[str(p) for p in config.duplicate_vcfs],
        samples=list(result.inputs.vcf_names),
        filters=config.filters,
        absent_as_ref=config.absent_as_ref,
        absent_window=config.absent_window,
        callable={s: str(p) for s, p in fill.beds.items()} if fill else {},
        vcf=result.vcf_report,
        markers=MarkerCounts(
            pseudoautosomal_dropped=result.dropped_par,
            called=result.called.frame.height,
            after_mendel=result.after_mendel,
            after_wfhbs=result.markers.frame.height,
            selected=int(result.selection.rows.size),
        ),
        mendel_action=str(config.mendel),
        mendel_errors=int(result.mendel.errors.sum()),
        wfhbs=str(config.wfhbs),
        binsize=config.binsize,
        min_dist=result.selection.min_dist,
        sex=sex_calls(result.sex, result.inputs.frame),
        x_masked=result.masked_x,
        sample_matching=result.inputs.matching,
        population_fit=result.population_fit,
        relatedness=summarise_relatedness(result.relatedness, config.relatedness_check),
        merlin_bits=family_bits(result.linkage.pedigree),
    )
