"""Computation for `linkdatagen run`, in r997's stage order.

Genotypes are read once the annotation is filtered; every later stage is a pure
function. `run_pipeline` chains them. Nothing here writes files.
"""

import dataclasses
from collections.abc import Callable, Sequence
from contextlib import ExitStack
from dataclasses import dataclass, field
from pathlib import Path

import polars as pl
from cyvcf2 import VCF

from pylinkdatagen import tool_version
from pylinkdatagen.chromosomes import (
    AUTOSOMES_AND_X,
    included_chromosomes,
    pseudoautosomal_regions,
)
from pylinkdatagen.errors import InputError
from pylinkdatagen.io import pedigree as ped_io
from pylinkdatagen.io.annotation import (
    Regions,
    check_frequency_range,
    filter_minor_allele,
    in_regions,
    region_mask,
    stop_if_maf_emptied,
)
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
from pylinkdatagen.legacy.drand48 import PerlRand
from pylinkdatagen.map_order import require_map_order, require_sex_map_columns
from pylinkdatagen.match import allele_b_frequencies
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
    PopHetMode,
    RelatednessCheckPolicy,
    SexCheckPolicy,
    WfhbsMode,
)
from pylinkdatagen.pop_tests import (
    BestPopTest,
    Individual,
    PopHetTest,
    best_pop_test,
    individual,
    pop_het_test,
    window_rows,
)
from pylinkdatagen.population_fit import (
    MIN_COVERAGE,
    PopulationFit,
    autosomal_rows,
    call_coverage,
    low_coverage,
    population_fit,
)
from pylinkdatagen.qc import (
    MaskedX,
    MendelCheck,
    SexCall,
    SexCheck,
    SexInferred,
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
    sex_from_ratio,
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
from pylinkdatagen.run.finalreport import (
    FinalReportFiles,
    FinalReportReport,
    Positions,
    check_left_out_files,
    read_array_annotation,
    read_files,
)
from pylinkdatagen.run.finalreport import read_genotypes as read_final_reports
from pylinkdatagen.run.samples import (
    FINAL_REPORT_KIND,
    VCF_KIND,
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
from pylinkdatagen.writers.common import (
    LinkageData,
    linkage_data,
    output_chromosomes,
    wanted_chromosomes,
)
from pylinkdatagen.writers.morgan import MorganParameters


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
    random_snp: bool = False
    seed: int = 12345
    mendel: MendelAction = MendelAction.REMOVE_SNPS
    wfhbs: WfhbsMode = WfhbsMode.OFF
    sex_check: SexCheckPolicy = SexCheckPolicy.WARN
    filters: VcfFilters = field(default_factory=VcfFilters)
    absent_as_ref: bool = False
    absent_window: int = ABSENT_WINDOW
    callable_beds: CallableBeds = field(default_factory=CallableBeds)
    sample_names: ped_io.SampleNames = field(default_factory=ped_io.SampleNames)
    regions: Regions | None = None
    min_maf: float | None = None
    """Lower bound on the minor allele frequency in `pop`, from 0 to 0.5.

    The VCF route compares the minor allele frequency. The FinalReport route compares
    the allele-A frequency, as r997 does (divergence 55).
    """
    max_maf: float | None = None
    """Upper bound on the minor allele frequency in `pop`, from 0 to 0.5, compared as
    for `min_maf`."""
    duplicate_vcfs: tuple[Path, ...] = ()
    relatedness_check: RelatednessCheckPolicy = RelatednessCheckPolicy.WARN
    final_reports: tuple[Path, ...] = ()
    duplicate_final_reports: tuple[Path, ...] = ()
    common_snps: bool = False
    pop_het_test: PopHetMode | None = None
    best_pop_test: bool = False
    founder_frequencies: bool = False
    sex_specific_map: bool = False
    sex_from_x: bool = False
    morgan: MorganParameters = field(default_factory=MorganParameters)

    @property
    def genotype_kind(self) -> str:
        return FINAL_REPORT_KIND if self.final_reports else VCF_KIND

    @property
    def region_chromosomes(self) -> tuple[str, ...] | None:
        return tuple(self.regions) if self.regions else None

    def __post_init__(self) -> None:
        """Stop on a `min_maf` or `max_maf` outside 0 to 0.5, or `min_maf` above
        `max_maf`, whichever caller built the config."""
        for name, value in (("min_maf", self.min_maf), ("max_maf", self.max_maf)):
            if value is not None and not 0.0 <= value <= 0.5:
                raise InputError(f"{name} must be a number from 0 to 0.5; got {value}")
        if (
            self.min_maf is not None
            and self.max_maf is not None
            and self.min_maf > self.max_maf
        ):
            raise InputError(
                f"min_maf must be at most max_maf; got {self.min_maf} and "
                f"{self.max_maf}"
            )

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
    positions: Positions | None = None
    """Position reference of the FinalReport build check, dropped once they are read."""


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
class PopulationTestNote:
    """Why the population tests cannot be trusted, and how many individuals it names."""

    text: str
    individuals: int


@dataclass(frozen=True)
class RunResult:
    """Everything the writers need, plus counts for the log."""

    inputs: PedigreeInput
    header: AnnotationHeader
    called: Markers
    called_genotypes: Genotypes
    call_tallies: CallTallies
    vcf_report: VcfReport | None
    final_report: FinalReportReport | None
    sex: SexCheck
    masked_x: list[MaskedX]
    """Individuals of unknown sex whose X calls were set missing."""
    mendel: MendelCheck
    after_mendel: int
    markers: Markers
    genotypes: Genotypes
    ordered: OrderedMarkers
    selection: Selection
    linkage: LinkageData
    dropped_par: int
    population_fit: PopulationFit
    relatedness: RelatednessCheck | None = None
    pop_het: PopHetTest | None = None
    best_pop: BestPopTest | None = None
    population_test_note: PopulationTestNote | None = None
    sex_inferred: list[SexInferred] = field(default_factory=list)
    """Individuals of unknown sex whose sex `--sex-from-x` set from X."""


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
    min_maf: float | None
    max_maf: float | None
    vcfs: list[str]
    duplicate_vcfs: list[str]
    samples: list[str]
    filters: VcfFilters | None
    absent_as_ref: bool
    absent_window: int | None
    callable: dict[str, str]
    vcf: VcfReport | None
    input_type: str
    final_reports: list[str]
    finalreport: FinalReportReport | None
    markers: MarkerCounts
    mendel_action: str
    mendel_errors: int
    wfhbs: str
    binsize: float
    min_dist: float
    random_snp: bool
    seed: int | None
    sex: list[SexCall]
    x_masked: list[MaskedX]
    sample_matching: SampleMatching
    population_fit: PopulationFit
    relatedness: RelatednessSummary | None = None
    pop_het_test: str | None = None
    best_pop_test: bool = False
    founder_frequencies: bool = False
    sex_specific_map: bool = False
    population_test_note: str | None = None
    sex_from_x: bool = False
    sex_inferred: list[SexInferred] = field(default_factory=list)
    merlin_bits: dict[str, int] = field(default_factory=dict)
    """2n - f of each family in the written pedigree (see `complexity`)."""


def read_run_annotation(
    config: RunConfig,
) -> tuple[Markers, AnnotationHeader, Positions | None]:
    """The annotation: version-2 for VCFs, an array annotation for FinalReports."""
    if config.final_reports:
        return read_array_annotation(
            config.annotation,
            config.pop,
            config.min_maf,
            config.max_maf,
            config.regions,
        )
    markers, header = read_annotation_v2(
        config.annotation, text_populations=(config.pop,)
    )
    return markers, header, None


def read_inputs(config: RunConfig, file_samples: set[str]) -> RawInputs:
    markers, header, positions = read_run_annotation(config)
    return RawInputs(
        pedigree=ped_io.read_pedigree(config.ped),
        markers=markers,
        header=header,
        vcf_samples=file_samples,
        positions=positions,
    )


def map_samples(
    frame: pl.DataFrame,
    available: set[str],
    renames: ped_io.SampleNames,
    kind: str = VCF_KIND,
) -> tuple[SampleMap, tuple[str, ...]]:
    """Genotyped pedigree rows and their sample names, in pedigree order.

    Two individuals resolving to the same sample are an error.
    """
    columns: list[int] = []
    owner: dict[str, tuple[str, str]] = {}
    for fid, iid in frame.select("fid", "iid").iter_rows():
        name = renames.name(fid, iid)
        if name not in available:
            columns.append(0)
            continue
        if name in owner:
            first = " ".join(owner[name])
            raise InputError(
                f"pedigree individuals {first} and {fid} {iid} both match {kind} "
                f"sample {name}; give 'FID IID name' lines in --sample-names to tell them apart"
            )
        owner[name] = (fid, iid)
        columns.append(len(owner))
    if not owner:
        looked_for = [renames.name(*ids) for ids in frame.select("fid", "iid").rows()]
        raise InputError(no_match_message(looked_for, available, kind))
    return SampleMap(columns=tuple(columns)), tuple(owner)


def match_pedigree(
    frame: pl.DataFrame,
    available: set[str],
    renames: ped_io.SampleNames,
    kind: str = VCF_KIND,
) -> PedigreeInput:
    """Check the pedigree and match its individuals to the `kind` samples."""
    built = ped_io.build_pedigree(frame)
    check_affection(frame)
    samples, names = map_samples(frame, available, renames, kind)
    matching = sample_matching(frame, samples, renames, names, available)
    return PedigreeInput(frame, built, samples, names, matching)


def check_population(header: AnnotationHeader, pop: str) -> None:
    if pop not in header.populations:
        raise InputError(
            f"population {pop} is not in the annotation; "
            f"choose from {', '.join(header.populations)}"
        )


def release(markers: Markers) -> Markers:
    """The markers with no rows, to drop the last reference to a large frame."""
    return markers.with_frame(markers.frame.clear())


def filter_chromosomes(markers: Markers, pop: str, regions: Regions | None) -> Markers:
    """Markers on autosomes and X with a `pop` frequency, inside `regions` if given."""
    keep = markers.frame.select(
        (pl.col("chrom").is_in(AUTOSOMES_AND_X) & pl.col(pop).is_not_null()).alias("k")
    )["k"]
    if keep.fill_null(False).all() and not regions:
        return markers
    frame = markers.frame.filter(keep)
    if regions:
        frame = in_regions(frame, regions)
    return markers.with_frame(frame)


def filter_maf_on_vcf_route(markers: Markers, pop: str, config: RunConfig) -> Markers:
    """Keep markers within the MAF options, whichever allele is listed."""
    frame = filter_minor_allele(markers.frame, pop, config.min_maf, config.max_maf)
    return markers.with_frame(frame)


def prepare_vcf_annotation(
    markers: Markers,
    header: AnnotationHeader,
    pop: str,
    regions: Regions | None,
) -> tuple[Markers, int]:
    """The markers a VCF run can use for `pop`, and how many PAR markers were dropped."""
    check_population(header, pop)
    usable = filter_chromosomes(markers, pop, regions)
    require_markers(usable.frame)
    return drop_pseudoautosomal(usable, header.meta.get("build", ""))


def apply_maf_options(markers: Markers, pop: str, config: RunConfig) -> Markers:
    """The VCF route's MAF options (the FinalReport reader applies its own).

    With either option, every usable frequency must be from 0 to 1 (divergence 55).
    """
    if config.final_reports or (config.min_maf is None and config.max_maf is None):
        return markers
    check_frequency_range(markers.frame, pop)
    kept = filter_maf_on_vcf_route(markers, pop, config)
    stop_if_maf_emptied(
        markers.frame.height, kept.frame, config.min_maf, config.max_maf
    )
    return kept


def drop_pseudoautosomal(markers: Markers, build: str) -> tuple[Markers, int]:
    """Markers outside the build's X PARs, and how many were dropped (divergence 17)."""
    frame = markers.frame
    if not (frame["chrom"] == "X").any():
        return markers, 0
    par = region_mask({"X": list(pseudoautosomal_regions(build))})
    kept = frame.filter(~par)
    require_markers(kept)
    return markers.with_frame(kept), frame.height - kept.height


def require_markers(frame: pl.DataFrame) -> None:
    if frame.is_empty():
        raise InputError("no annotation markers left after filtering")


def keep_called(
    markers: Markers, genotypes: Genotypes, kind: str = VCF_KIND
) -> tuple[Markers, Genotypes]:
    """Drop annotation sites with no call in any sample."""
    keep = (genotypes.calls != MISSING).any(axis=1)
    if not keep.any():
        raise InputError(f"no annotation site has a genotype call in the {kind}s")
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
        wanted_chromosomes(ordered.present(), config.region_chromosomes),
        included_chromosomes(config.region_chromosomes),
        config.sex_specific_map,
    )


def genotyped_individuals(inputs: PedigreeInput) -> tuple[Individual, ...]:
    """Each genotyped individual with the pedigree's sex and genotype column."""
    rows = inputs.frame.rows()
    return tuple(
        individual(rows[row][0], rows[row][1], rows[row][4], column)
        for column, row in enumerate(inputs.samples.genotyped())
    )


def population_tests(
    markers: Markers,
    genotypes: Genotypes,
    people: tuple[Individual, ...],
    header: AnnotationHeader,
    config: RunConfig,
) -> tuple[PopHetTest | None, BestPopTest | None]:
    """The population tests asked for, on calls before any QC changes them.

    They run before sex masking, relatedness and Mendel (divergences 2 and 14).
    """
    het = None
    if config.pop_het_test is not None:
        het = pop_het_test(markers, genotypes, people, config.pop)
        if het is None:
            raise InputError(
                f"no annotation marker with a {config.pop} frequency from 0.4 to 0.6 "
                "has a genotype call, so --pop-het-test has nothing to test"
            )
    best = None
    if config.best_pop_test:
        done = {config.pop: het} if config.pop_het_test is not None else None
        best = best_pop_test(markers, genotypes, people, header.populations, done)
    return het, best


def population_test_note(
    markers: Markers,
    genotypes: Genotypes,
    people: tuple[Individual, ...],
    usable_sites: int,
    config: RunConfig,
    autosomal: bool = True,
) -> PopulationTestNote | None:
    """Why the population tests cannot be trusted, if one was asked for.

    The tests count only called markers, so a variant-only VCF makes them meaningless.
    Coverage is measured on the autosomal sites, or on every site when `autosomal` is
    false (the run has no autosomal site, as with `--regions X`).
    """
    if config.pop_het_test is None and not config.best_pop_test:
        return None
    if usable_sites == 0:
        return None
    columns = [person.column for person in people]
    calls = genotypes.calls[autosomal_rows(markers)] if autosomal else genotypes.calls
    covered = call_coverage(calls[:, columns], usable_sites)
    coverage = {
        f"{person.fid} {person.iid}": float(value)
        for person, value in zip(people, covered, strict=True)
    }
    text = low_coverage(coverage, every=True)
    named = sum(value < MIN_COVERAGE for value in coverage.values())
    return None if text is None else PopulationTestNote(text, named)


# Called with the relatedness check before its policy is applied.
RelatednessReport = Callable[[RelatednessCheck], None]


def check_relatedness(
    markers: Markers,
    genotypes: Genotypes,
    inputs: PedigreeInput,
    config: RunConfig,
    report: RelatednessReport | None = None,
) -> RelatednessCheck | None:
    """Compare relatedness with the pedigree. `report` sees it before it can stop."""
    if config.relatedness_check is RelatednessCheckPolicy.OFF:
        return None
    check = relatedness_check(
        markers, genotypes, inputs.pedigree, inputs.samples, config.pop
    )
    if report is not None:
        report(check)
    enforce_relatedness_check(check, config.relatedness_check)
    return check


@dataclass(frozen=True)
class GenotypeSource:
    """The genotype files of a run, opened far enough to know their samples."""

    kind: str
    samples: set[str]
    handles: list[VCF | None] = field(default_factory=list)
    """VCF handles that must stay open (see `peek_vcfs`)."""
    found: FinalReportFiles = field(default_factory=FinalReportFiles)


@dataclass(frozen=True)
class GenotypeRead:
    """Genotypes read from the files, row-aligned with `markers`, and the counts."""

    markers: Markers
    genotypes: Genotypes
    vcf: VcfReport | None = None
    final_report: FinalReportReport | None = None


def open_source(
    config: RunConfig, stack: ExitStack
) -> tuple[GenotypeSource, RawInputs]:
    """Learn the genotype files' samples, and read pedigree and annotation.

    FinalReports are read in full here, so the pedigree and annotation come first.
    """
    if config.final_reports:
        raw = read_inputs(config, set())
        names = wanted_samples(raw.pedigree, config.sample_names)
        build = raw.header.meta.get("build") or "unknown"
        found = read_files(
            config.final_reports, names, raw.markers, build, raw.positions
        )
        source = GenotypeSource(FINAL_REPORT_KIND, set(found.files), found=found)
        raw = dataclasses.replace(raw, vcf_samples=source.samples, positions=None)
        return source, raw
    names, handles = peek_vcfs(config.vcfs, stack)
    return GenotypeSource(VCF_KIND, names, handles), read_inputs(config, names)


def wanted_samples(frame: pl.DataFrame, renames: ped_io.SampleNames) -> set[str]:
    """The sample name looked for by each pedigree individual."""
    return {renames.name(fid, iid) for fid, iid in frame.select("fid", "iid").rows()}


def read_genotypes(
    config: RunConfig,
    source: GenotypeSource,
    inputs: PedigreeInput,
    markers: Markers,
    header: AnnotationHeader,
) -> GenotypeRead:
    """Genotypes of the matched individuals at the annotation `markers`."""
    if source.kind == FINAL_REPORT_KIND:
        sites, genotypes, report = read_final_reports(
            source.found,
            inputs.vcf_names,
            inputs.sample_ids,
            markers,
            config.common_snps,
        )
        report = dataclasses.replace(
            report, duplicate_files=[str(p) for p in config.duplicate_final_reports]
        )
        return GenotypeRead(sites, genotypes, final_report=report)
    genotypes, report = read_vcf(
        config.vcfs,
        markers,
        inputs.vcf_names,
        inputs.sample_ids,
        config.filters,
        config.absent_fill(inputs.vcf_names),
        build=header.meta.get("build"),
        handles=source.handles,
    )
    return GenotypeRead(markers, genotypes, vcf=report)


def run_pipeline(
    config: RunConfig,
    on_matching: Callable[[SampleMatching], None] | None = None,
    relatedness_report: RelatednessReport | None = None,
) -> RunResult:
    """Run every stage. `on_matching` gets the matching before the long stages."""
    with ExitStack() as stack:
        source, raw = open_source(config, stack)
        inputs = match_pedigree(
            raw.pedigree, raw.vcf_samples, config.sample_names, source.kind
        )
        # Repeated samples that nobody uses get their own warning, naming the files.
        left_out = source.found.left_out()
        matching = dataclasses.replace(
            inputs.matching,
            unused_vcf_samples=tuple(
                s for s in inputs.matching.unused_vcf_samples if s not in left_out
            ),
        )
        inputs = dataclasses.replace(inputs, matching=matching)
        if on_matching:
            on_matching(inputs.matching)
        check_left_out_files(source.found, inputs.vcf_names)
        # The annotation is the largest object of a run; let each copy go as soon as
        # the next one exists.
        kept, dropped_par = prepare_vcf_annotation(
            raw.markers, raw.header, config.pop, config.regions
        )
        raw = dataclasses.replace(raw, markers=release(raw.markers))
        markers = apply_maf_options(kept, config.pop, config)
        kept = release(kept)
        require_map_order(markers.frame, str(config.annotation))
        if config.sex_specific_map:
            require_sex_map_columns(markers.frame, str(config.annotation))
        if (
            config.pop_het_test is not None
            and not window_rows(markers, config.pop).any()
        ):
            raise InputError(
                f"no annotation marker has a {config.pop} frequency from 0.4 to 0.6, "
                "so --pop-het-test has nothing to test"
            )
        read = read_genotypes(config, source, inputs, markers, raw.header)
    if read.vcf is not None:
        check_ref_mismatch(read.vcf, config.filters.max_ref_mismatch)
    called, called_genotypes = keep_called(read.markers, read.genotypes, source.kind)
    tallies = tally(called_genotypes.calls)
    require_calls(inputs.sample_ids, tallies)
    qc = qc_inputs(called, called_genotypes, inputs.pedigree, inputs.samples)
    sex = sex_check(qc, config.sex_check)
    sex_inferred: list[SexInferred] = []
    if config.sex_from_x:
        pedigree, sex_inferred = sex_from_ratio(sex, inputs.pedigree)
        if sex_inferred:
            inputs = dataclasses.replace(
                inputs, pedigree=pedigree, frame=pedigree.frame
            )
            qc = qc_inputs(called, called_genotypes, inputs.pedigree, inputs.samples)
            sex = sex_check(qc, config.sex_check)
    enforce_sex_check(sex, inputs.pedigree, config.sex_check)
    enforce_absolute_sex_check(sex, inputs.pedigree, config.sex_check)
    people = genotyped_individuals(inputs)
    pop_het, best_pop = population_tests(
        called, called_genotypes, people, raw.header, config
    )
    autosomal_sites = autosomal_rows(read.markers).size
    test_note = population_test_note(
        called,
        called_genotypes,
        people,
        autosomal_sites or len(read.markers.frame),
        config,
        autosomal=autosomal_sites > 0,
    )
    masked_x: list[MaskedX] = []
    if config.sex_check is SexCheckPolicy.WARN:
        masked_x = masked_individuals(sex, inputs.pedigree)
    if masked_x:
        called_genotypes = mask_unknown_sex_x(
            called_genotypes, qc.classes, sex, inputs.samples
        )
        check_masked_calls(called_genotypes, masked_x, sex, inputs.samples)
        called, called_genotypes = keep_called(called, called_genotypes, source.kind)
        tallies = tally(called_genotypes.calls)
        qc = qc_inputs(called, called_genotypes, inputs.pedigree, inputs.samples)
    relatedness = check_relatedness(
        called,
        called_genotypes,
        inputs,
        config,
        relatedness_report,
    )
    mendel = mendel_errors(qc)
    action_calls = mendel_action_calls(mendel, config.mendel)
    consistent = mendel_keep(mendel, config.mendel)
    fit_markers, fit_genotypes = subset_rows(called, action_calls, consistent)
    fit = population_fit(
        allele_b_frequencies(fit_markers, raw.header.populations),
        fit_genotypes,
        inputs.pedigree,
        inputs.samples,
        raw.header.populations,
        config.pop,
        usable_sites=autosomal_rows(read.markers).size,
    )
    keep = consistent & ~wfhbs_mask(action_calls, mendel, config.wfhbs)
    kept, kept_genotypes = subset_rows(called, action_calls, keep)
    ordered = sort_markers(kept, config.region_chromosomes)
    selection = select_markers(
        ordered,
        config.pop,
        config.binsize,
        config.resolved_min_dist,
        PerlRand(config.seed) if config.random_snp else None,
    )
    return RunResult(
        inputs=inputs,
        header=raw.header,
        called=called,
        called_genotypes=called_genotypes,
        call_tallies=tallies,
        vcf_report=read.vcf,
        final_report=read.final_report,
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
        pop_het=pop_het,
        best_pop=best_pop,
        population_test_note=test_note,
        sex_inferred=sex_inferred,
    )


def summarise(result: RunResult, config: RunConfig) -> RunSummary:
    """The run's counts and settings."""
    fill = config.absent_fill(result.inputs.vcf_names)
    return RunSummary(
        tool=tool_version(),
        annotation={"path": str(config.annotation), **result.header.meta},
        population=config.pop,
        min_maf=config.min_maf,
        max_maf=config.max_maf,
        vcfs=[str(p) for p in config.vcfs],
        duplicate_vcfs=[str(p) for p in config.duplicate_vcfs],
        samples=list(result.inputs.vcf_names),
        filters=None if config.final_reports else config.filters,
        absent_as_ref=config.absent_as_ref,
        absent_window=None if config.final_reports else config.absent_window,
        callable={s: str(p) for s, p in fill.beds.items()} if fill else {},
        vcf=result.vcf_report,
        input_type=config.genotype_kind,
        final_reports=[str(p) for p in config.final_reports],
        finalreport=result.final_report,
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
        random_snp=config.random_snp,
        seed=config.seed if config.random_snp else None,
        sex=sex_calls(result.sex, result.inputs.frame),
        x_masked=result.masked_x,
        sample_matching=result.inputs.matching,
        population_fit=result.population_fit,
        relatedness=summarise_relatedness(result.relatedness, config.relatedness_check),
        pop_het_test=None if config.pop_het_test is None else str(config.pop_het_test),
        best_pop_test=config.best_pop_test,
        founder_frequencies=config.founder_frequencies,
        sex_specific_map=config.sex_specific_map,
        sex_from_x=config.sex_from_x,
        sex_inferred=result.sex_inferred,
        population_test_note=(
            None
            if result.population_test_note is None
            else result.population_test_note.text
        ),
        merlin_bits=family_bits(result.linkage.pedigree),
    )
