"""linkdatagen command line interface."""

import math
import warnings
import zlib
from collections.abc import Generator, Sequence
from contextlib import contextmanager
from pathlib import Path
from typing import TYPE_CHECKING, Annotated, TextIO

import typer

from pylinkdatagen import tool_version
from pylinkdatagen.options import (
    ABSENT_WINDOW,
    MAX_REF_MISMATCH,
    MIN_SPAN_AF,
    MendelAction,
    PopHetMode,
    Program,
    RelatednessCheckPolicy,
    SexCheckPolicy,
    WfhbsMode,
)

if TYPE_CHECKING:
    from pylinkdatagen.io.annotation import Regions
    from pylinkdatagen.run.pipeline import CallableBeds

app = typer.Typer(no_args_is_help=True, add_completion=False)
annot_app = typer.Typer(
    no_args_is_help=True, help="Build and inspect annotation resources."
)
app.add_typer(annot_app, name="annot")

AnnotOut = Annotated[
    Path, typer.Option("--out", help="Annotation file to write (.tsv.gz).")
]
MinSpanAf = Annotated[
    float,
    typer.Option(
        help="Lowest AF of a deletion that drops the sites it covers.",
        min=0.0,
        max=1.0,
    ),
]
Phase3Deletions = Annotated[
    bool,
    typer.Option(
        help="Read --panel-vcf deletions as 1000 Genomes phase 3 writes them: "
        "<CN0> and <DEL> alleles are deletions whatever their SVTYPE, and one "
        "without END ends at POS + |SVLEN|. A <DEL> with SVTYPE=DEL and no END "
        "ends there without this option.",
    ),
]


def check_phase3_deletions(
    phase3_deletions: bool, panel_vcf: list[Path] | None
) -> None:
    """Stop when --phase3-deletions is given without any --panel-vcf."""
    if phase3_deletions and not panel_vcf:
        raise typer.BadParameter(
            "--phase3-deletions changes how --panel-vcf records are read, so it "
            "needs at least one --panel-vcf",
            param_hint="--phase3-deletions",
        )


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
    out: AnnotOut,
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
    min_span_af: MinSpanAf = MIN_SPAN_AF,
    phase3_deletions: Phase3Deletions = False,
) -> None:
    """Build a version-2 annotation from sites tables and a genetic map."""
    import polars as pl

    from pylinkdatagen.annot.output import conflict_lines
    from pylinkdatagen.annot.pipeline import AnnotConfig, build_pipeline
    from pylinkdatagen.chromosomes import canonical_build
    from pylinkdatagen.resources.build import write_annotation

    canonical = canonical_build(build)
    if canonical is None:
        raise typer.BadParameter(
            f"unknown build {build!r}; use GRCh37 or GRCh38 (or hg19, hg38)",
            param_hint="--build",
        )
    check_phase3_deletions(phase3_deletions, panel_vcf)
    config = AnnotConfig(
        sites=tuple(sites),
        genetic_map=genetic_map,
        build=canonical,
        panel=panel,
        map_name=map_name,
        frequencies=frequencies,
        male_map=male_map,
        female_map=female_map,
        panel_vcfs=tuple(panel_vcf or ()),
        min_span_af=min_span_af,
        phase3_deletions=phase3_deletions,
    )

    def echo_conflicts(exclusions: pl.DataFrame) -> None:
        for line in conflict_lines(exclusions):
            typer.echo(line)

    result = build_pipeline(config, echo_conflicts)
    write_annotation(out, result.annotation, result.info)
    typer.echo(f"Wrote {result.annotation.height} markers to {out}")


def check_output_file(path: Path, option: str, inputs: Sequence[Path]) -> None:
    """Stop before any work unless `path` can be written: its folder exists, it is not
    a folder, and it is not one of `inputs`."""
    folder = path.resolve().parent
    if not folder.is_dir():
        raise typer.BadParameter(
            f"the folder {folder} does not exist", param_hint=option
        )
    if path.is_dir():
        raise typer.BadParameter("it is a folder, not a file", param_hint=option)
    # `samefile` sees hard links of files that exist. The resolved path also catches
    # a file that does not exist yet, such as a `--report` that names the `--out` file.
    resolved = path.resolve()
    same_path = any(resolved == p.resolve() for p in inputs)
    same_file = path.exists() and any(path.samefile(p) for p in inputs if p.exists())
    if same_path or same_file:
        raise typer.BadParameter("it would overwrite an input file", param_hint=option)


@annot_app.command("convert-legacy")
def annot_convert_legacy(
    source: Annotated[
        Path,
        typer.Argument(
            help="Original LINKDATAGEN Illumina annotation (annot610.txt and the like).",
            exists=True,
            dir_okay=False,
        ),
    ],
    out: AnnotOut,
    keep_ambiguous: Annotated[
        bool,
        typer.Option(
            "--keep-ambiguous",
            help="Keep strand-ambiguous A/T and C/G SNPs, which r997 drops by default.",
        ),
    ] = False,
) -> None:
    """Convert an original LINKDATAGEN Illumina annotation (GRCh37) to version 2."""
    from pylinkdatagen.annot.legacy import convert_legacy
    from pylinkdatagen.annot.output import require_gzip_name, write_legacy_conversion
    from pylinkdatagen.errors import InputError

    check_output_file(out, "--out", [source])
    try:
        require_gzip_name(out)
    except InputError as error:
        raise typer.BadParameter(str(error), param_hint="--out") from error
    try:
        conversion = convert_legacy(source, keep_ambiguous=keep_ambiguous)
    except InputError as error:
        raise typer.BadParameter(str(error), param_hint="SOURCE") from error
    try:
        write_legacy_conversion(out, conversion)
    except OSError as error:
        raise typer.BadParameter(str(error), param_hint="--out") from error
    for count, reason in (
        (conversion.dropped.no_position, "without a chromosome or position"),
        (conversion.dropped.no_alleles, "without two different SNP_type alleles"),
        (conversion.dropped.no_rs_id, "without an rs-like ID"),
        (conversion.dropped.ambiguous, "that are strand-ambiguous (A/T or C/G)"),
    ):
        if count:
            typer.echo(f"Left out {count} markers {reason}.")
    typer.echo(f"Wrote {conversion.annotation.height} markers to {out}")


@annot_app.command("from-manifest")
def annot_from_manifest(
    sites: Annotated[
        list[Path],
        typer.Argument(
            help="Sites tables (chrom, pos, id, ref, alt, then ALT frequencies) of "
            "the manifests' build. Only the chromosomes they cover are written.",
            exists=True,
            dir_okay=False,
        ),
    ],
    manifest: Annotated[
        list[Path],
        typer.Option(
            help="Illumina manifest CSV of the chip, such as GSA-24v3-0_A2.csv. "
            "Repeat it for the versions of one chip, to write the union of their "
            "markers.",
            exists=True,
            dir_okay=False,
        ),
    ],
    genetic_map: Annotated[
        Path,
        typer.Option(
            "--map",
            help="Eagle-format genetic map for the same build.",
            exists=True,
            dir_okay=False,
        ),
    ],
    out: AnnotOut,
    build: Annotated[
        str,
        typer.Option(help="Genome build of the manifest, GRCh37 or GRCh38."),
    ] = "GRCh38",
    male_map: Annotated[
        Path | None,
        typer.Option(
            help="Eagle-format male map, for cm_male.", exists=True, dir_okay=False
        ),
    ] = None,
    female_map: Annotated[
        Path | None,
        typer.Option(
            help="Eagle-format female map, for cm_female.", exists=True, dir_okay=False
        ),
    ] = None,
    panel: Annotated[
        str | None,
        typer.Option(
            help="Frequency panel description for the header. Default for GRCh38: "
            "1000G_30x_biallelic_snv_maf0.05. Required for other builds."
        ),
    ] = None,
    map_name: Annotated[
        str | None,
        typer.Option(
            help="Genetic map description. Default for GRCh38: decode2019_avg_hg38 "
            "(interpolated; X is female). Required for other builds."
        ),
    ] = None,
    frequencies: Annotated[
        str | None,
        typer.Option(
            help="Frequency source description. Default for GRCh38: 1000G_30x. "
            "Required for other builds."
        ),
    ] = None,
    panel_vcf: Annotated[
        list[Path] | None,
        typer.Option(
            help="Sites-only VCF/BCF of the full panel (repeatable), as for "
            "`annot build`. A marker whose site shares its position with, or lies "
            "inside, another panel record gets no frequency and is left out. Without "
            "it the sites tables alone decide, and the GRCh38 tables hold only "
            "biallelic SNVs, so such sites look clean.",
            exists=True,
            dir_okay=False,
        ),
    ] = None,
    min_span_af: MinSpanAf = MIN_SPAN_AF,
    phase3_deletions: Phase3Deletions = False,
    report: Annotated[
        Path | None,
        typer.Option(help="Write the marker counts to this JSON file as well."),
    ] = None,
) -> None:
    """Build a version-2 array annotation from an Illumina manifest CSV."""
    from pylinkdatagen.annot.manifest import ManifestConfig, build_from_manifest
    from pylinkdatagen.annot.output import (
        ReportWriteError,
        count_lines,
        require_gzip_name,
        write_manifest_outputs,
    )
    from pylinkdatagen.chromosomes import canonical_build
    from pylinkdatagen.errors import InputError
    from pylinkdatagen.io.output import part_path

    canonical = canonical_build(build)
    if canonical not in ("GRCh37", "GRCh38"):
        raise typer.BadParameter(
            f"unknown build {build!r}; use GRCh37 or GRCh38 (or hg19, hg38)",
            param_hint="--build",
        )
    inputs = [
        *sites,
        *manifest,
        genetic_map,
        *(p for p in (male_map, female_map) if p is not None),
        *(panel_vcf or ()),
    ]
    check_phase3_deletions(phase3_deletions, panel_vcf)
    check_output_file(out, "--out", inputs)
    staging = [part_path(out), part_path(part_path(out))]
    if any(p.resolve() == s.resolve() for p in inputs for s in staging):
        raise typer.BadParameter(
            "an input file has the name of the staging file", param_hint="--out"
        )
    if report is not None:
        check_output_file(report, "--report", [*inputs, out, *staging])
    try:
        require_gzip_name(out)
    except InputError as error:
        raise typer.BadParameter(str(error), param_hint="--out") from error
    # The header text describes the GRCh38 inputs, so it is not guessed for GRCh37.
    for value, option in (
        (panel, "--panel"),
        (map_name, "--map-name"),
        (frequencies, "--frequencies"),
    ):
        if value is None and canonical != "GRCh38":
            raise typer.BadParameter(
                f"give {option} to describe the {canonical} inputs", param_hint=option
            )
    config = ManifestConfig(
        manifests=tuple(manifest),
        sites=tuple(sites),
        genetic_map=genetic_map,
        build=canonical,
        panel=panel or "1000G_30x_biallelic_snv_maf0.05",
        map_name=map_name or "decode2019_avg_hg38 (interpolated; X is female)",
        frequencies=frequencies or "1000G_30x",
        male_map=male_map,
        female_map=female_map,
        panel_vcfs=tuple(panel_vcf or ()),
        min_span_af=min_span_af,
        phase3_deletions=phase3_deletions,
    )
    try:
        result = build_from_manifest(config)
    except InputError as error:
        hint = getattr(error, "param_hint", "--manifest")
        raise typer.BadParameter(str(error), param_hint=hint) from error
    try:
        write_manifest_outputs(out, report, result)
    except ReportWriteError as error:
        raise typer.BadParameter(str(error), param_hint="--report") from error
    except OSError as error:
        raise typer.BadParameter(str(error), param_hint="--out") from error
    for line in count_lines(result):
        typer.echo(line)
    typer.echo(f"Wrote {result.annotation.height} markers to {out}")


@annot_app.command("fetch")
def annot_fetch(
    name: Annotated[
        str | None,
        typer.Argument(
            help="Name of a release annotation, with or without .tsv.gz. "
            "Without a name, the names are listed."
        ),
    ] = None,
    release: Annotated[
        str | None,
        typer.Option(
            help="Release tag to download from, such as v0.3.0. Default: the "
            "release of the installed version."
        ),
    ] = None,
    list_names: Annotated[
        bool, typer.Option("--list", help="List the release annotation names.")
    ] = False,
    out: Annotated[
        Path | None,
        typer.Option(
            "--out",
            help="Also copy the verified file to this path.",
            dir_okay=False,
        ),
    ] = None,
) -> None:
    """Download a release annotation to the cache and print its path."""
    import shutil

    from pylinkdatagen.resources.release import (
        RELEASE_ANNOTATIONS,
        fetch_annotation,
        installed_release_tag,
    )

    if name is None or list_names:
        for known in RELEASE_ANNOTATIONS:
            typer.echo(known)
        return
    if out is not None:
        check_output_file(out, "--out", [])
    cached = fetch_annotation(
        name, release or installed_release_tag(), from_installed=release is None
    )
    if out is None or out.resolve() == cached.resolve():
        typer.echo(cached)
        return
    try:
        shutil.copyfile(cached, out)
    except OSError as error:
        raise typer.BadParameter(str(error), param_hint="--out") from error
    typer.echo(out)


check_app = typer.Typer(
    no_args_is_help=True,
    help="Check an input file with the reader of `run`. No output is written.",
)
app.add_typer(check_app, name="check")


@check_app.command("ped")
def check_ped(
    path: Annotated[Path, typer.Argument(metavar="PED", help="Pedigree file.")],
) -> None:
    """Check a pedigree and print its counts, or the first error."""
    from pylinkdatagen.check.output import pedigree_lines
    from pylinkdatagen.check.pipeline import check_pedigree
    from pylinkdatagen.errors import InputError

    try:
        summary = check_pedigree(path)
    except (InputError, OSError, EOFError, UnicodeDecodeError, zlib.error) as error:
        raise typer.BadParameter(str(error), param_hint="PED") from error
    typer.echo("\n".join(pedigree_lines(path, summary)))


@check_app.command("annot")
def check_annot(
    path: Annotated[
        Path, typer.Argument(metavar="ANNOT", help="Annotation file of any format.")
    ],
    pop: Annotated[
        str | None,
        typer.Option(
            help="Population to prepare the annotation for, as `run --pop` does. "
            "Without it the file is only read and described."
        ),
    ] = None,
) -> None:
    """Describe an annotation, and with --pop apply the checks of a run."""
    from pylinkdatagen.check.output import annotation_lines
    from pylinkdatagen.check.pipeline import check_annotation
    from pylinkdatagen.errors import InputError

    try:
        summary = check_annotation(path, pop)
    except (InputError, OSError, EOFError, UnicodeDecodeError, zlib.error) as error:
        raise typer.BadParameter(str(error), param_hint="ANNOT") from error
    typer.echo("\n".join(annotation_lines(path, summary)))


@check_app.command("geno")
def check_geno(
    vcf: Annotated[
        list[Path] | None,
        typer.Option("--vcf", help="VCF, BCF or gVCF file. Repeat for more files."),
    ] = None,
    finalreport: Annotated[
        str | None,
        typer.Option(
            "--finalreport",
            help="Illumina FinalReports: a folder, a file or a file-name prefix.",
        ),
    ] = None,
) -> None:
    """Check genotype files and list the samples in them."""
    from pylinkdatagen.check.output import final_report_lines, vcf_lines
    from pylinkdatagen.check.pipeline import check_final_reports, check_vcfs
    from pylinkdatagen.errors import InputError

    require_one_genotype_input(vcf, finalreport)
    try:
        if vcf:
            lines = vcf_lines(check_vcfs(vcf))
        else:
            assert finalreport is not None
            lines = final_report_lines(check_final_reports(finalreport))
    except (InputError, OSError, EOFError, UnicodeDecodeError, zlib.error) as error:
        raise typer.BadParameter(
            str(error), param_hint="--vcf" if vcf else "--finalreport"
        ) from error
    typer.echo("\n".join(lines))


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


def parse_programs(spec: str) -> tuple[Program, ...]:
    """The `--prog` list as programs."""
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
        raise typer.BadParameter(str(error), param_hint="--regions") from error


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
                raise typer.BadParameter(
                    f"two shared BEDs, {shared} and {spec}", param_hint="--callable"
                )
            shared = Path(spec)
            continue
        sample, sep, path = spec.partition("=")
        if not sep or not sample or not Path(path).is_file():
            raise typer.BadParameter(
                f"{spec} is neither a file nor SAMPLE=FILE", param_hint="--callable"
            )
        if sample in per_sample:
            raise typer.BadParameter(
                f"two BEDs for sample {sample}", param_hint="--callable"
            )
        per_sample[sample] = Path(path)
    return CallableBeds(shared, per_sample)


def population_test_warning(
    note: str, named: int, read_vcfs: bool, tested: int | None = None
) -> str:
    """The warning for a population test on poorly covered individuals.

    A variant-only VCF is named as the cause only when the run read VCFs and most
    of the `tested` individuals are below the threshold. `named` is the number of
    individuals in `note`. One or two named individuals usually mean a poor sample.
    """
    variant_only = read_vcfs and tested is not None and 2 * named > tested
    cause = (
        ", which is few on a variant-only VCF"
        if variant_only
        else ", so individuals with many missing calls give chi-squares that mean little"
    )
    return (
        f"the population tests are not reliable: {note}. They count only the "
        f"markers that have a call{cause}; see the troubleshooting page."
    )


@contextmanager
def clean_warnings() -> Generator[None]:
    """Print the package's warnings as `Warning: <message>` lines when raised.

    The package's own warnings report data quality, so they are always shown, every
    time. Other categories go to the original `showwarning`, under the user's filters;
    while the block is active they lose the tracemalloc `source` detail.
    """
    from pylinkdatagen.errors import LinkdatagenWarning

    with warnings.catch_warnings():
        original = warnings.showwarning

        def show(
            message: Warning | str,
            category: type[Warning],
            filename: str,
            lineno: int,
            file: TextIO | None = None,
            line: str | None = None,
        ) -> None:
            if issubclass(category, LinkdatagenWarning):
                typer.echo(f"Warning: {message}", err=True)
            else:
                original(message, category, filename, lineno, file, line)

        warnings.simplefilter("always", LinkdatagenWarning)
        warnings.showwarning = show  # ty: ignore[invalid-assignment]
        yield


VCF_ONLY_OPTIONS = {
    "min_dp": "--min-dp",
    "min_gq": "--min-gq",
    "keep_filtered": "--keep-filtered",
    "max_ref_mismatch": "--max-ref-mismatch",
    "absent_as_ref": "--absent-as-ref",
    "callable_beds": "--callable",
    "absent_window": "--absent-window",
}
"""Options of `run` that only read VCFs, by parameter name."""


def given_on_command_line(ctx: typer.Context, name: str) -> bool:
    """Whether the option with parameter name `name` was typed, not defaulted.

    Typer ships its own copy of click, so the source's name is compared rather
    than the enum member.
    """
    source = ctx.get_parameter_source(name)
    return source is not None and source.name == "COMMANDLINE"


def require_one_genotype_input(vcf: list[Path] | None, finalreport: str | None) -> None:
    """Stop unless exactly one of `--vcf` and `--finalreport` is given."""
    if vcf and finalreport:
        raise typer.BadParameter(
            "give --vcf or --finalreport, not both", param_hint="--vcf/--finalreport"
        )
    if not vcf and not finalreport:
        raise typer.BadParameter(
            "give the genotypes: --vcf for VCFs or --finalreport for Illumina "
            "FinalReports",
            param_hint="--vcf/--finalreport",
        )


def reject_vcf_only_options(ctx: typer.Context) -> None:
    """Stop when a VCF-only option was given on the command line (with
    `--finalreport`)."""
    given = [
        flag
        for name, flag in VCF_ONLY_OPTIONS.items()
        if given_on_command_line(ctx, name)
    ]
    if given:
        verb = "applies" if len(given) == 1 else "apply"
        raise typer.BadParameter(
            f"{', '.join(given)} only {verb} to --vcf", param_hint="--finalreport"
        )


@app.command("run")
def run(
    ctx: typer.Context,
    ped: Annotated[
        Path, typer.Option(help="Pedigree file (six columns).", exists=True)
    ],
    annot: Annotated[
        Path,
        typer.Option(
            help="Version-2 annotation (.tsv.gz) with --vcf; the original "
            "LINKDATAGEN Illumina annotation (annotIllumina) with --finalreport.",
            exists=True,
        ),
    ],
    pop: Annotated[str, typer.Option(help="Population for allele frequencies.")],
    out: Annotated[Path, typer.Option(help="Output directory.")],
    vcf: Annotated[
        list[Path] | None,
        typer.Option(
            help="VCF, BCF or gVCF; repeat for several files. Give this or "
            "--finalreport.",
            exists=True,
        ),
    ] = None,
    finalreport: Annotated[
        str | None,
        typer.Option(
            help="Illumina GenomeStudio FinalReports, each with one sample or several: "
            "a folder, a file, or a file-name prefix like r997's -callDir. Only "
            "files with FinalReport in the name are found. Samples are "
            "matched by the Sample ID column. Calls join the annotation (build 37) "
            "by SNP name, and positions come from it. Give this or --vcf."
        ),
    ] = None,
    common_snps: Annotated[
        bool,
        typer.Option(
            help="With --finalreport, keep the SNPs that every sample reports and "
            "warn of the others, instead of stopping when the samples report "
            "different SNPs (r997's -removeAIS)."
        ),
    ] = False,
    binsize: Annotated[
        float, typer.Option(help="Bin size in cM; 0 keeps all.", min=0)
    ] = 0.3,
    min_dist: Annotated[
        float | None,
        typer.Option(
            help="Minimum cM between selected markers [default: from binsize].", min=0
        ),
    ] = None,
    random_snp: Annotated[
        bool,
        typer.Option(
            help="Choose a random marker in each bin instead of the most "
            "heterozygous one (r997's -randomSNP). It draws with Perl's rand, so one "
            "--seed gives one choice (see entry 67 of the differences page)."
        ),
    ] = False,
    seed: Annotated[
        int | None,
        typer.Option(
            help="Seed of the --random-snp choice (r997's -seed) [default: 12345]."
        ),
    ] = None,
    mendel: Annotated[
        MendelAction, typer.Option(help="What to do with Mendel errors.")
    ] = MendelAction.REMOVE_SNPS,
    wfhbs: Annotated[
        WfhbsMode,
        typer.Option(
            help="Remove markers where every genotyped member of a family is "
            "missing or homozygous for the same allele, so a family with no calls "
            "at a marker counts: in any family (union) or in all (intersection). "
            "With sparse VCF calls this removes many markers. The markers left are "
            "more heterozygous than chance."
        ),
    ] = WfhbsMode.OFF,
    sex_check: Annotated[
        SexCheckPolicy, typer.Option(help="What to do on a failed sex check.")
    ] = SexCheckPolicy.WARN,
    relatedness_check: Annotated[
        RelatednessCheckPolicy,
        typer.Option(
            help="What to do when a pair's genotypes disagree with its pedigree "
            "relationship (sample swap, duplicate, non-paternity)."
        ),
    ] = RelatednessCheckPolicy.WARN,
    min_dp: Annotated[
        int,
        typer.Option(
            help=(
                "Minimum FORMAT/DP of a call, or FORMAT/MIN_DP for a sample "
                "without DP (gVCF reference blocks)."
            ),
            min=0,
        ),
    ] = 10,
    min_gq: Annotated[
        int, typer.Option(help="Minimum FORMAT/GQ of a call.", min=0)
    ] = 20,
    keep_filtered: Annotated[
        bool, typer.Option(help="Use records that fail FILTER.")
    ] = False,
    max_ref_mismatch: Annotated[
        float,
        typer.Option(
            help="Stop when more than this fraction of VCF records at annotation "
            "sites have a REF base differing from the annotation, a sign of a "
            "genome build mismatch. Applies once 1,000 records are compared.",
            min=0,
            max=1,
        ),
    ] = MAX_REF_MISMATCH,
    absent_as_ref: Annotated[
        bool,
        typer.Option(
            help="Call a sample homozygous reference at annotation sites its VCF has "
            "no record at, inside its --callable BED or, without one, within "
            "--absent-window of its own usable calls. Only for VCFs joint-called "
            "for one or a few families; prefer gVCFs or calling at the panel sites. "
            "The run stops if a file has gVCF records (<NON_REF> or <*> ALTs, or "
            "reference blocks with INFO/END)."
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
            "individuals to VCF or FinalReport sample names.",
            exists=True,
        ),
    ] = None,
    regions: Annotated[
        str | None,
        typer.Option(
            help="Comma-separated chromosomes or ranges, e.g. 1,chr5:1-2000,X."
        ),
    ] = None,
    min_maf: Annotated[
        float | None,
        typer.Option(
            min=0.0,
            max=0.5,
            help="Drop annotation SNPs whose --pop minor allele frequency is below "
            "this, before selection (r997 -minMAF). With --finalreport the "
            "allele-A frequency (as the original annotation gives it) is compared as "
            "r997 does, so a SNP whose allele-A frequency is 0.93 is "
            "dropped at 0.07 (entry 55 of the differences page). The relatedness "
            "check, the sex check and the population fit use only the kept markers. A narrow range "
            "can leave too few for the relatedness check. The fit favours --pop, "
            "because markers are chosen by their --pop frequency, so run without "
            "this option to check --pop.",
        ),
    ] = None,
    max_maf: Annotated[
        float | None,
        typer.Option(
            min=0.0,
            max=0.5,
            help="Drop annotation SNPs whose --pop minor allele frequency is above "
            "this, before selection (r997 -maxMAF). With --finalreport the "
            "allele-A frequency (as the original annotation gives it) is compared as "
            "r997 does, so a SNP whose allele-A frequency is 0.57 is "
            "dropped at 0.43, because 1 - 0.43 is 0.5700000000000001 (entry 55 of the "
            "differences page). The relatedness check, the sex check and the population fit use only the kept markers. A narrow range "
            "can leave too few for the relatedness check. The fit favours --pop, "
            "because markers are chosen by their --pop frequency, so run without "
            "this option to check --pop.",
        ),
    ] = None,
    prog: Annotated[
        str, typer.Option(help="Outputs: merlin, plink, morgan.")
    ] = "merlin,plink",
    pop_het_test: Annotated[
        PopHetMode | None,
        typer.Option(
            help="Test each individual's genotypes against the --pop frequencies "
            "at markers with a frequency from 0.4 to 0.6 and write popHetTest.txt "
            "(r997's -popHetTest). summary writes the genome and autosome "
            "chi-square of each individual; the other modes also write popHetTestDetails.txt. The "
            "test uses the genotypes as called, before the Mendel action, WFHBS "
            "removal and selection remove any marker."
        ),
    ] = None,
    best_pop_test: Annotated[
        bool,
        typer.Option(
            help="Run the same test against every population in the annotation and "
            "write bestPopTest.txt, with the best population for each individual "
            "(r997's -bestPopTest). Unlike r997, the run goes on to write its "
            "other outputs."
        ),
    ] = False,
    freq: Annotated[
        bool,
        typer.Option(
            help="Also write alleleFreqs.txt: for every marker left before selection, "
            "the allele frequency estimated from the genotyped founders beside the "
            "panel's, with the allele counts."
        ),
    ] = False,
    sex_specific_map: Annotated[
        bool,
        typer.Option(
            help="Write the MERLIN .map files with female and male positions from "
            "the annotation's cm_male and cm_female columns, beside the sex-averaged "
            "cm. On X, both hold cm_female if every selected X marker has one, else cm. Marker selection still uses cm. r997 "
            "has no such option."
        ),
    ] = False,
    sex_from_x: Annotated[
        bool,
        typer.Option(
            help="Set the sex of each genotyped individual recorded as unknown (0) from the "
            "X-to-autosome heterozygosity ratio of the absolute sex check, when the ratio "
            "is clearly male or female and there are enough calls. An ambiguous ratio "
            "or too few calls leave the sex unknown. The inferred sex goes to every "
            "output. r997 has no such option."
        ),
    ] = False,
    morgan_penetrances: Annotated[
        str | None,
        typer.Option(
            help="MORGAN: the three genotype penetrances of the trait, for example "
            "'0.05,0.9,0.9' [default: r997's 0.05 0.9 0.9]."
        ),
    ] = None,
    morgan_disease_freqs: Annotated[
        str | None,
        typer.Option(
            help="MORGAN: the frequencies of the two trait alleles, for example "
            "'0.9999,0.0001' [default: r997's 0.9999 0.0001]."
        ),
    ] = None,
    morgan_iterations: Annotated[
        int | None,
        typer.Option(
            help="MORGAN: Monte Carlo iterations at each position [default: 30000].",
            min=1,
        ),
    ] = None,
    morgan_burn_in: Annotated[
        int | None,
        typer.Option(help="MORGAN: burn-in iterations [default: 1000].", min=0),
    ] = None,
) -> None:
    """Prepare linkage inputs from VCF or Illumina FinalReport genotypes."""
    from pylinkdatagen.chromosomes import X_CHROMOSOME
    from pylinkdatagen.errors import InputError
    from pylinkdatagen.io.genotypes.illumina import find_final_reports
    from pylinkdatagen.io.genotypes.vcf import (
        COHORT_SAMPLES,
        VcfFilters,
        unique_files,
    )
    from pylinkdatagen.io.pedigree import (
        check_output_stem,
        read_pedigree,
        read_sample_names,
    )
    from pylinkdatagen.population_fit import fit_warning
    from pylinkdatagen.run.complexity import bit_warnings
    from pylinkdatagen.run.output import write_relatedness_table, write_run
    from pylinkdatagen.run.pipeline import RunConfig, run_pipeline, summarise
    from pylinkdatagen.run.samples import SampleMatching, matching_warnings
    from pylinkdatagen.writers.merlin import empty_chromosome_warning
    from pylinkdatagen.writers.morgan import (
        check_morgan_names,
        marker_limit_warning,
        morgan_parameters,
    )

    require_one_genotype_input(vcf, finalreport)
    try:
        asked_programs = parse_programs(prog)
        if Program.MERLIN in asked_programs or Program.MORGAN in asked_programs:
            check_output_stem(ped)
        if Program.MORGAN in asked_programs:
            check_morgan_names(read_pedigree(ped))
    except InputError as error:
        raise typer.BadParameter(str(error), param_hint="--ped") from error
    morgan_options_unset = all(
        value is None
        for value in (
            morgan_penetrances,
            morgan_disease_freqs,
            morgan_iterations,
            morgan_burn_in,
        )
    )
    try:
        morgan = morgan_parameters(
            morgan_penetrances, morgan_disease_freqs, morgan_iterations, morgan_burn_in
        )
    except InputError as error:
        raise typer.BadParameter(str(error)) from error
    for name, value in (("--min-maf", min_maf), ("--max-maf", max_maf)):
        if value is not None and not math.isfinite(value):
            raise typer.BadParameter(f"must be a number; got {value}", param_hint=name)
    if min_maf is not None and max_maf is not None and min_maf > max_maf:
        raise typer.BadParameter(
            f"--min-maf must be at most --max-maf; got {min_maf} and {max_maf}",
            param_hint="--min-maf/--max-maf",
        )
    if finalreport:
        reject_vcf_only_options(ctx)
    if sex_specific_map and Program.MERLIN not in parse_programs(prog):
        raise typer.BadParameter(
            "only applies when --prog includes merlin", param_hint="--sex-specific-map"
        )
    if not morgan_options_unset and Program.MORGAN not in parse_programs(prog):
        raise typer.BadParameter(
            "only applies when --prog includes morgan", param_hint="--morgan-*"
        )
    if common_snps and not finalreport:
        raise typer.BadParameter(
            "only applies with --finalreport", param_hint="--common-snps"
        )
    if not absent_as_ref and (callable_beds or absent_window != ABSENT_WINDOW):
        raise typer.BadParameter(
            "only applies with --absent-as-ref", param_hint="--callable/--absent-window"
        )
    vcfs, repeats = unique_files(vcf) if vcf else ([], [])
    found = find_final_reports(finalreport) if finalreport else []
    reports, report_repeats = unique_files(found)
    for repeat, first in [*repeats, *report_repeats]:
        typer.echo(
            f"Warning: {repeat} is the same file as {first}; reading it once", err=True
        )
    if seed is not None and not random_snp:
        raise typer.BadParameter(
            "--seed sets the --random-snp choice, so it needs --random-snp",
            param_hint="--seed",
        )
    config = RunConfig(
        ped=ped,
        vcfs=tuple(vcfs),
        final_reports=tuple(reports),
        duplicate_final_reports=tuple(repeat for repeat, _ in report_repeats),
        common_snps=common_snps,
        annotation=annot,
        pop=pop,
        binsize=binsize,
        min_dist=min_dist,
        random_snp=random_snp,
        seed=12345 if seed is None else seed,
        mendel=mendel,
        wfhbs=wfhbs,
        sex_check=sex_check,
        filters=VcfFilters(
            min_dp=min_dp,
            min_gq=min_gq,
            pass_only=not keep_filtered,
            max_ref_mismatch=max_ref_mismatch,
        ),
        absent_as_ref=absent_as_ref,
        absent_window=absent_window,
        callable_beds=parse_callable(callable_beds or []),
        sample_names=read_sample_names(sample_names),
        regions=parse_region_option(regions),
        min_maf=min_maf,
        max_maf=max_maf,
        duplicate_vcfs=tuple(repeat for repeat, _ in repeats),
        relatedness_check=relatedness_check,
        pop_het_test=pop_het_test,
        best_pop_test=best_pop_test,
        founder_frequencies=freq,
        sex_specific_map=sex_specific_map,
        sex_from_x=sex_from_x,
        morgan=morgan,
    )
    programs = parse_programs(prog)

    def echo_matching(matching: SampleMatching) -> None:
        for warning in matching_warnings(matching, config.genotype_kind):
            typer.echo(f"Warning: {warning}", err=True)

    with clean_warnings():
        result = run_pipeline(
            config,
            echo_matching,
            relatedness_report=lambda check: write_relatedness_table(out, check),
        )
    for inferred in result.sex_inferred:
        typer.echo(
            f"Note: --sex-from-x set the sex of {inferred.fid} {inferred.iid} to "
            f"{inferred.sex} (X heterozygosity {inferred.x_het_ratio:.3f} times "
            "autosomal)",
            err=True,
        )
    vcf_report = result.vcf_report
    if vcf_report and (uncovered := vcf_report.uncovered_chromosomes):
        typer.echo(
            f"Warning: no VCF has records on chromosomes {', '.join(uncovered)}",
            err=True,
        )
    if vcf_report and (cohort := vcf_report.cohort_files):
        typer.echo(
            f"Warning: --absent-as-ref used on VCFs with more than {COHORT_SAMPLES} "
            f"samples ({', '.join(cohort)}); absent sites in a cohort VCF are mostly "
            "coverage gaps or filtered records, so re-genotype instead",
            err=True,
        )
    if fit_message := fit_warning(result.population_fit):
        typer.echo(f"Warning: {fit_message}", err=True)
    summary = summarise(result, config)
    if (test_note := result.population_test_note) is not None:
        typer.echo(
            "Warning: "
            + population_test_warning(
                test_note.text,
                test_note.individuals,
                result.vcf_report is not None,
                len(result.inputs.samples.genotyped()),
            ),
            err=True,
        )
    autosomes = any(slot != X_CHROMOSOME for slot in result.linkage.chromosomes)
    if Program.MERLIN in programs and autosomes:
        for warning in bit_warnings(summary.merlin_bits):
            typer.echo(f"Warning: {warning}", err=True)
    asked = [
        name
        for program, name in ((Program.MERLIN, "MERLIN"), (Program.MORGAN, "MORGAN"))
        if program in programs
    ]
    if asked:
        empty = empty_chromosome_warning(result.linkage, " and ".join(asked))
        if empty:
            typer.echo(f"Warning: {empty}", err=True)
    limit = marker_limit_warning(result.linkage)
    if Program.MORGAN in programs and limit is not None:
        typer.echo(f"Warning: {limit}", err=True)
    write_run(out, result, config, summary, programs)
    counts = summary.markers
    wfhbs_note = (
        f", {counts.after_wfhbs} after WFHBS removal" if wfhbs != WfhbsMode.OFF else ""
    )
    typer.echo(
        f"{counts.called} sites called, {counts.after_mendel} after Mendel "
        f"checks{wfhbs_note}, {counts.selected} selected. Outputs in {out}"
    )
