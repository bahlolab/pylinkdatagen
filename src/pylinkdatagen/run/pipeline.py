"""Computation for `linkdatagen run`, in r997's stage order.

Pedigree, annotation, genotypes (VCF or Illumina FinalReport), sex check, Mendel
check and action, optional WFHBS removal, sorting, marker selection. `read_inputs`
reads the pedigree and annotation, and `open_source` the sample names of the
genotype files; the genotypes are read once the annotation is filtered; every other
stage is a pure function. `run_pipeline` chains them and returns everything the
writers need. Nothing here writes files.
"""

import dataclasses
from collections.abc import Callable, Sequence
from contextlib import ExitStack
from dataclasses import dataclass, field
from pathlib import Path

import polars as pl
from cyvcf2 import VCF

from pylinkdatagen import tool_version
from pylinkdatagen.chromosomes import AUTOSOMES_AND_X, pseudoautosomal_regions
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
from pylinkdatagen.map_order import require_map_order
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
from pylinkdatagen.run.finalreport import (
    FinalReportFiles,
    FinalReportReport,
    array_annotation,
    check_left_out_files,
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
    min_maf: float | None = None
    """Lower bound on the minor allele frequency in `pop`, from 0 to 0.5.

    The VCF route compares the minor allele frequency. The FinalReport route compares
    the allele-A frequency (as the original annotation gives it) as r997 does (entry 55 of the divergences).
    """
    max_maf: float | None = None
    """Upper bound on the minor allele frequency in `pop`, from 0 to 0.5.

    The VCF route compares the minor allele frequency. The FinalReport route compares
    the allele-A frequency (as the original annotation gives it) as r997 does (entry 55 of the divergences).
    """
    duplicate_vcfs: tuple[Path, ...] = ()
    """Repeats of files in `vcfs`, dropped before the run (see `unique_files`)."""
    relatedness_check: RelatednessCheckPolicy = RelatednessCheckPolicy.WARN
    final_reports: tuple[Path, ...] = ()
    """Illumina FinalReports, each with one sample or several, read instead of `vcfs`."""
    duplicate_final_reports: tuple[Path, ...] = ()
    """Repeats of files in `final_reports`, dropped before the run."""
    common_snps: bool = False
    """With `final_reports`, keep the SNPs that every sample reports instead of stopping."""
    pop_het_test: PopHetMode | None = None
    """Test the genotypes against `pop`'s frequencies, and how much to report."""
    best_pop_test: bool = False
    """Test the genotypes against every annotation population."""
    founder_frequencies: bool = False
    """Write `alleleFreqs.txt`, the allele frequencies estimated from the founders."""

    @property
    def genotype_kind(self) -> str:
        """What the genotype files are called in messages."""
        return FINAL_REPORT_KIND if self.final_reports else VCF_KIND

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
    vcf_report: VcfReport | None
    """None when the run read FinalReports."""
    final_report: FinalReportReport | None
    """None when the run read VCFs."""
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
    pop_het: PopHetTest | None = None
    """`--pop-het-test`'s result, if asked for."""
    best_pop: BestPopTest | None = None
    """`--best-pop-test`'s result, if asked for."""
    population_test_note: str | None = None
    """Why the population tests are not reliable (low call coverage), if so."""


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
    """Counts from reading VCFs; None for a FinalReport run."""
    input_type: str
    """`VCF` or `FinalReport`."""
    final_reports: list[str]
    finalreport: FinalReportReport | None
    """Counts from reading FinalReports; None for a VCF run."""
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
    pop_het_test: str | None = None
    """The `--pop-het-test` mode, or None when the test was not asked for."""
    best_pop_test: bool = False
    population_test_note: str | None = None
    """Why the population tests are not reliable (low call coverage), if so."""
    merlin_bits: dict[str, int] = field(default_factory=dict)
    """2n - f of each family in the written pedigree (see `complexity`)."""


def read_run_annotation(config: RunConfig) -> tuple[Markers, AnnotationHeader]:
    """The annotation's markers and header, by the kind of genotype input.

    This is the one place that chooses the annotation reader. VCFs take a version-2
    annotation; FinalReports take an array annotation (the original LINKDATAGEN Illumina
    file, as r997 `-data i` does, or a version-2 one), as `array_annotation` reads it.
    """
    if config.final_reports:
        return array_annotation(
            config.annotation, config.pop, config.min_maf, config.max_maf
        )
    return read_annotation_v2(config.annotation, text_populations=(config.pop,))


def read_inputs(config: RunConfig, file_samples: set[str]) -> RawInputs:
    """Read the pedigree and the annotation, with the genotype files'
    `file_samples`."""
    markers, header = read_run_annotation(config)
    return RawInputs(
        pedigree=ped_io.read_pedigree(config.ped),
        markers=markers,
        header=header,
        vcf_samples=file_samples,
    )


def map_samples(
    frame: pl.DataFrame,
    available: set[str],
    renames: ped_io.SampleNames,
    kind: str = VCF_KIND,
) -> tuple[SampleMap, tuple[str, ...]]:
    """Genotyped pedigree rows and their sample names, in pedigree order.

    An individual is genotyped when its IID (or its name in `renames`) is a sample
    of the `kind` of genotype file (VCF or FinalReport). Genotype columns are
    numbered in pedigree order. Two individuals resolving to the same sample are an
    error.
    """
    columns: list[int] = []
    # Each matched sample name and its individual, in pedigree order.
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
    """Check the pedigree and match its individuals to the samples of the `kind` of
    genotype file."""
    built = ped_io.build_pedigree(frame)
    check_affection(frame)
    samples, names = map_samples(frame, available, renames, kind)
    matching = sample_matching(frame, samples, renames, names, available)
    return PedigreeInput(frame, built, samples, names, matching)


def check_population(header: AnnotationHeader, pop: str) -> None:
    """Stop unless the annotation has frequencies for `pop`."""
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
    """Keep the markers whose minor allele frequency is within the MAF options.

    A marker at a threshold is kept whichever allele the annotation lists.
    """
    frame = filter_minor_allele(markers.frame, pop, config.min_maf, config.max_maf)
    return markers.with_frame(frame)


def apply_maf_options(markers: Markers, pop: str, config: RunConfig) -> Markers:
    """The VCF route's `--min-maf` and `--max-maf`, with the checks that go with them.

    A FinalReport run is left alone, since its annotation reader has applied the
    options to the allele-A frequency, as r997 does, before it drops duplicate rows.
    Without either option the markers pass unchanged and the frequencies are not
    checked. With either, every usable `pop` frequency must first be a number from 0
    to 1 (divergence 55), and the options must leave some marker.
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
    )


def genotyped_individuals(inputs: PedigreeInput) -> tuple[Individual, ...]:
    """Each genotyped individual with the pedigree's sex and genotype column."""
    rows = inputs.frame.rows()
    return tuple(
        individual(
            rows[row][0], rows[row][1], rows[row][4], inputs.samples.columns[row] - 1
        )
        for row in inputs.samples.genotyped()
    )


def population_tests(
    markers: Markers,
    genotypes: Genotypes,
    inputs: PedigreeInput,
    header: AnnotationHeader,
    config: RunConfig,
) -> tuple[PopHetTest | None, BestPopTest | None]:
    """The population tests the run asked for, on the genotypes as called.

    The tests run on the calls as called. They run before the sex-check masking,
    before the relatedness check, and before the Mendel action and the marker
    selection can change a call or remove a marker (divergences 2 and 14). The
    relatedness check can therefore still stop the run after they have run.
    """
    people = genotyped_individuals(inputs)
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
) -> str | None:
    """Why the population tests cannot be trusted, if one was asked for.

    The tests count only the markers that have a call, so a variant-only VCF, with
    no calls where everyone matches the reference, gives them chi-squares that mean
    little. The coverage is each tested individual's share of the `usable_sites`
    autosomal annotation sites with a call, on the calls the tests use, and the
    threshold is the one that marks the population fit unreliable.
    """
    if config.pop_het_test is None and not config.best_pop_test:
        return None
    if usable_sites == 0:
        return None
    columns = [person.column for person in people]
    covered = call_coverage(
        genotypes.calls[autosomal_rows(markers)][:, columns], usable_sites
    )
    coverage = {
        f"{person.fid} {person.iid}": float(value)
        for person, value in zip(people, covered, strict=True)
    }
    return low_coverage(coverage, every=True)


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


@dataclass(frozen=True)
class GenotypeSource:
    """The genotype files of a run, opened far enough to know their samples."""

    kind: str
    samples: set[str]
    """Sample names in the files' headers (VCF) or `Sample ID` columns (FinalReport)."""
    handles: list[VCF | None] = field(default_factory=list)
    """VCF handles that must stay open (see `peek_vcfs`)."""
    found: FinalReportFiles = field(default_factory=FinalReportFiles)
    """The FinalReports, sorted by what each holds."""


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
    """Open the genotype files far enough to know their samples, and read the pedigree
    and annotation.

    FinalReports are read in full here, once, keeping calls for the samples that the
    pedigree names, so the pedigree and annotation come first.
    """
    if config.final_reports:
        raw = read_inputs(config, set())
        names = wanted_samples(raw.pedigree, config.sample_names)
        build = raw.header.meta.get("build") or "unknown"
        found = read_files(config.final_reports, names, raw.markers, build)
        source = GenotypeSource(FINAL_REPORT_KIND, set(found.files), found=found)
        return source, dataclasses.replace(raw, vcf_samples=source.samples)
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
    """Run every stage and return the results for writing.

    `on_matching`, if given, receives the sample matching report as soon as the
    pedigree is matched, before the long stages and whether or not they succeed.
    """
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
        check_population(raw.header, config.pop)
        usable = apply_maf_options(
            filter_chromosomes(raw.markers, config.pop, config.regions),
            config.pop,
            config,
        )
        # The annotation is the largest object of a run; let each copy go as soon as
        # the next one exists.
        raw = dataclasses.replace(raw, markers=release(raw.markers))
        require_markers(usable.frame)
        markers, dropped_par = drop_pseudoautosomal(
            usable, raw.header.meta.get("build", "")
        )
        usable = release(usable)
        require_map_order(markers.frame, str(config.annotation))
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
    enforce_sex_check(sex, inputs.pedigree, config.sex_check)
    enforce_absolute_sex_check(sex, inputs.pedigree, config.sex_check)
    pop_het, best_pop = population_tests(
        called, called_genotypes, inputs, raw.header, config
    )
    test_note = population_test_note(
        called,
        called_genotypes,
        genotyped_individuals(inputs),
        autosomal_rows(read.markers).size,
        config,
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
        ordered, config.pop, config.binsize, config.resolved_min_dist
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
        sex=sex_calls(result.sex, result.inputs.frame),
        x_masked=result.masked_x,
        sample_matching=result.inputs.matching,
        population_fit=result.population_fit,
        relatedness=summarise_relatedness(result.relatedness, config.relatedness_check),
        pop_het_test=None if config.pop_het_test is None else str(config.pop_het_test),
        best_pop_test=config.best_pop_test,
        population_test_note=result.population_test_note,
        merlin_bits=family_bits(result.linkage.pedigree),
    )
