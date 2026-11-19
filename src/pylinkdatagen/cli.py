"""linkdatagen command line interface."""

from pathlib import Path
from typing import TYPE_CHECKING, Annotated

import typer

from pylinkdatagen import tool_version
from pylinkdatagen.qc import MendelAction, SexCheckPolicy

if TYPE_CHECKING:
    import polars as pl

    from pylinkdatagen.io.annotation import Regions
    from pylinkdatagen.run.output import Program
    from pylinkdatagen.run.pipeline import CallableBeds

app = typer.Typer(no_args_is_help=True, add_completion=False)
annot_app = typer.Typer(
    no_args_is_help=True, help="Build and inspect annotation resources."
)
app.add_typer(annot_app, name="annot")

ABSENT_WINDOW = 10_000
"""Default of `--absent-window`, in bp; the same as `RunConfig.absent_window`."""


def bad_option(message: str, option: str) -> typer.BadParameter:
    """A usage error naming the offending option."""
    return typer.BadParameter(message, param_hint=option)


@annot_app.command("build")
def annot_build(
    sites: Annotated[
        list[Path],
        typer.Argument(
            help="Sites tables (chrom, pos, id, ref, alt, then ALT frequencies).",
            exists=True,
        ),
    ],
    genetic_map: Annotated[
        Path,
        typer.Option(
            "--map", help="Eagle-format genetic map for the same build.", exists=True
        ),
    ],
    out: Annotated[
        Path, typer.Option("--out", help="Annotation file to write (.tsv.gz).")
    ],
    male_map: Annotated[
        Path | None,
        typer.Option(
            help="Eagle-format male (paternal) map, for cm_male.", exists=True
        ),
    ] = None,
    female_map: Annotated[
        Path | None,
        typer.Option(
            help="Eagle-format female (maternal) map, for cm_female.", exists=True
        ),
    ] = None,
    build: Annotated[
        str, typer.Option(help="Genome build name for the header.")
    ] = "GRCh38",
    panel: Annotated[
        str, typer.Option(help="Marker panel description for the header.")
    ] = "1000G_30x_biallelic_snv_maf0.05",
    map_name: Annotated[str, typer.Option(help="Genetic map description.")] = (
        "decode2019_avg_hg38 (interpolated; X is female)"
    ),
    frequencies: Annotated[
        str, typer.Option(help="Frequency source description.")
    ] = "1000G_30x",
    panel_vcf: Annotated[
        list[Path] | None,
        typer.Option(
            help="Sites-only VCF/BCF of the full panel (repeatable); sites sharing "
            "a position with, or lying inside, another panel record are dropped.",
            exists=True,
        ),
    ] = None,
    min_span_af: Annotated[
        float,
        typer.Option(
            help="Lowest AF of a deletion that drops the sites it covers.",
            min=0.0,
            max=1.0,
        ),
    ] = 0.01,
) -> None:
    """Build a version-2 annotation from sites tables and a genetic map."""
    from pylinkdatagen.chromosomes import canonical_build
    from pylinkdatagen.resources.build import (
        BuildInfo,
        build_annotation,
        read_eagle_map,
        read_sites,
        write_annotation,
    )

    canonical = canonical_build(build)
    if canonical is None:
        raise bad_option(
            f"unknown build {build!r}; use GRCh37 or GRCh38 (or hg19, hg38)", "--build"
        )
    sex_maps = {
        column: read_eagle_map(path)
        for column, path in (("cm_male", male_map), ("cm_female", female_map))
        if path is not None
    }
    table = read_sites(sites)
    exclusions = None
    panel_filter = None
    if panel_vcf:
        exclusions = panel_conflicts(table, panel_vcf, min_span_af)
        panel_filter = f"conflicts_removed; min_span_af={min_span_af:g}"
    annotation = build_annotation(
        table, read_eagle_map(genetic_map), sex_maps, exclusions
    )
    info = BuildInfo(
        canonical,
        panel,
        map_name,
        frequencies,
        tool_version(),
        panel_filter=panel_filter,
    )
    write_annotation(out, annotation, info)
    typer.echo(f"Wrote {annotation.height} markers to {out}")


def panel_conflicts(
    sites: "pl.DataFrame", panel_vcf: list[Path], min_span_af: float
) -> "pl.DataFrame":
    """Sites that conflict with the full panel, with a count per cause echoed."""
    import polars as pl

    from pylinkdatagen.resources.panel import (
        exclusion_counts,
        panel_exclusions,
        read_panel_records,
    )

    # One file at a time keeps memory to one chromosome's panel records.
    exclusions = pl.concat(
        panel_exclusions(sites, read_panel_records([path]), min_span_af)
        for path in panel_vcf
    ).unique()
    for cause, count in exclusion_counts(exclusions).items():
        typer.echo(f"Panel conflicts, {cause}: {count} positions")
    total = exclusions.select("chrom", "pos").n_unique()
    typer.echo(f"Panel conflicts, total: {total} positions")
    return exclusions


def show_version(value: bool) -> None:
    """Print the package version and exit."""
    if value:
        typer.echo(tool_version())
        raise typer.Exit()


@app.callback()
def linkdatagen(
    version: Annotated[
        bool,
        typer.Option(
            "--version",
            callback=show_version,
            is_eager=True,
            help="Show the version and exit.",
        ),
    ] = False,
) -> None:
    """Prepare family SNP genotypes for linkage analysis."""


def parse_programs(spec: str) -> tuple["Program", ...]:
    """The `--prog` list as programs."""
    from pylinkdatagen.run.output import Program

    try:
        return tuple(Program(p.strip()) for p in spec.split(","))
    except ValueError as error:
        allowed = ", ".join(Program)
        raise typer.BadParameter(f"{error}; choose from {allowed}") from error


def parse_region_option(spec: str | None) -> "Regions | None":
    """The `--regions` list as chromosome intervals."""
    from pylinkdatagen.errors import InputError
    from pylinkdatagen.io.annotation import parse_regions

    if not spec:
        return None
    try:
        return parse_regions(",".join(item.strip() for item in spec.split(",")))
    except InputError as error:
        raise bad_option(str(error), "--regions") from error


def parse_callable(specs: list[str]) -> "CallableBeds":
    """The `--callable` options as a shared BED and per-sample BEDs.

    A spec naming an existing file is shared by every sample; otherwise it is split
    at its first `=` into a VCF sample name and a path.
    """
    from pylinkdatagen.run.pipeline import CallableBeds

    shared: Path | None = None
    per_sample: dict[str, Path] = {}
    for spec in specs:
        if Path(spec).is_file():
            if shared is not None:
                raise bad_option(f"two shared BEDs, {shared} and {spec}", "--callable")
            shared = Path(spec)
            continue
        sample, sep, path = spec.partition("=")
        if not sep or not sample or not Path(path).is_file():
            raise bad_option(f"{spec} is neither a file nor SAMPLE=FILE", "--callable")
        if sample in per_sample:
            raise bad_option(f"two BEDs for sample {sample}", "--callable")
        per_sample[sample] = Path(path)
    return CallableBeds(shared, per_sample)


@app.command("run")
def run(
    ped: Annotated[
        Path, typer.Option(help="Pedigree file (six columns).", exists=True)
    ],
    vcf: Annotated[
        list[Path],
        typer.Option(help="VCF, BCF or gVCF; repeat for several files.", exists=True),
    ],
    annot: Annotated[
        Path, typer.Option(help="Version-2 annotation (.tsv.gz).", exists=True)
    ],
    pop: Annotated[str, typer.Option(help="Population for allele frequencies.")],
    out: Annotated[Path, typer.Option(help="Output directory.")],
    binsize: Annotated[
        float, typer.Option(help="Bin size in cM; 0 keeps all.", min=0)
    ] = 0.3,
    min_dist: Annotated[
        float | None,
        typer.Option(
            help="Minimum cM between selected markers [default: from binsize].", min=0
        ),
    ] = None,
    mendel: Annotated[
        MendelAction, typer.Option(help="What to do with Mendel errors.")
    ] = MendelAction.REMOVE_SNPS,
    sex_check: Annotated[
        SexCheckPolicy, typer.Option(help="What to do on a failed sex check.")
    ] = SexCheckPolicy.WARN,
    min_dp: Annotated[
        int, typer.Option(help="Minimum FORMAT/DP of a call.", min=0)
    ] = 10,
    min_gq: Annotated[
        int, typer.Option(help="Minimum FORMAT/GQ of a call.", min=0)
    ] = 20,
    keep_filtered: Annotated[
        bool, typer.Option(help="Use records that fail FILTER.")
    ] = False,
    absent_as_ref: Annotated[
        bool,
        typer.Option(
            help="Call a sample homozygous reference at annotation sites its VCF has "
            "no record at, inside its --callable BED or, without one, within "
            "--absent-window of its own usable calls. Only for VCFs joint-called "
            "for one or a few families; prefer gVCFs or calling at the panel sites."
        ),
    ] = False,
    callable_beds: Annotated[
        list[str] | None,
        typer.Option(
            "--callable",
            help="With --absent-as-ref, a BED of callable regions as SAMPLE=PATH for "
            "one VCF sample, or PATH for every sample; repeat for several.",
        ),
    ] = None,
    absent_window: Annotated[
        int,
        typer.Option(
            help="With --absent-as-ref, fill a sample without a --callable BED only "
            "within this many bp of a record where its call is usable.",
            min=0,
        ),
    ] = ABSENT_WINDOW,
    sample_names: Annotated[
        Path | None,
        typer.Option(
            help="Lines of 'IID name' or 'FID IID name' mapping pedigree "
            "individuals to VCF sample names.",
            exists=True,
        ),
    ] = None,
    regions: Annotated[
        str | None,
        typer.Option(
            help="Comma-separated chromosomes or ranges, e.g. 1,chr5:1-2000,X."
        ),
    ] = None,
    prog: Annotated[str, typer.Option(help="Outputs: merlin, plink.")] = "merlin,plink",
) -> None:
    """Prepare linkage inputs from VCF genotypes and a version-2 annotation."""
    from pylinkdatagen.io.genotypes.vcf import COHORT_SAMPLES, VcfFilters
    from pylinkdatagen.io.pedigree import read_sample_names
    from pylinkdatagen.run.output import write_run
    from pylinkdatagen.run.pipeline import RunConfig, run_pipeline, summarise

    if not absent_as_ref and (callable_beds or absent_window != ABSENT_WINDOW):
        raise bad_option(
            "only applies with --absent-as-ref", "--callable/--absent-window"
        )
    config = RunConfig(
        ped=ped,
        vcfs=tuple(vcf),
        annotation=annot,
        pop=pop,
        binsize=binsize,
        min_dist=min_dist,
        mendel=mendel,
        sex_check=sex_check,
        filters=VcfFilters(min_dp=min_dp, min_gq=min_gq, pass_only=not keep_filtered),
        absent_as_ref=absent_as_ref,
        absent_window=absent_window,
        callable_beds=parse_callable(callable_beds or []),
        sample_names=read_sample_names(sample_names),
        regions=parse_region_option(regions),
    )
    programs = parse_programs(prog)
    result = run_pipeline(config)
    if uncovered := result.vcf_report.uncovered_chromosomes:
        typer.echo(
            f"Warning: no VCF has records on chromosomes {', '.join(uncovered)}",
            err=True,
        )
    if cohort := result.vcf_report.cohort_files:
        typer.echo(
            f"Warning: --absent-as-ref used on VCFs with more than {COHORT_SAMPLES} "
            f"samples ({', '.join(cohort)}); absent sites in a cohort VCF are mostly "
            "coverage gaps or filtered records, so re-genotype instead",
            err=True,
        )
    summary = summarise(result, config)
    write_run(out, result, config, summary, programs)
    counts = summary.markers
    typer.echo(
        f"{counts.called} sites called, {counts.after_mendel} after Mendel "
        f"checks, {counts.selected} selected. Outputs in {out}"
    )
