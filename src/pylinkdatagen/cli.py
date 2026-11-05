"""linkdatagen command line interface."""

from importlib.metadata import version
from pathlib import Path
from typing import Annotated

import typer

app = typer.Typer(no_args_is_help=True, add_completion=False)
annot_app = typer.Typer(
    no_args_is_help=True, help="Build and inspect annotation resources."
)
app.add_typer(annot_app, name="annot")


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
    ] = ("1000G_30x_biallelic_snv_maf0.05"),
    map_name: Annotated[str, typer.Option(help="Genetic map description.")] = (
        "decode2019_avg_hg38 (interpolated; X is female)"
    ),
    frequencies: Annotated[
        str, typer.Option(help="Frequency source description.")
    ] = "1000G_30x",
) -> None:
    """Build a version-2 annotation from sites tables and a genetic map."""
    from pylinkdatagen.resources.build import (
        BuildInfo,
        build_annotation,
        read_eagle_map,
        read_sites,
        write_annotation,
    )

    sex_maps = {
        column: read_eagle_map(path)
        for column, path in (("cm_male", male_map), ("cm_female", female_map))
        if path is not None
    }
    annotation = build_annotation(
        read_sites(sites), read_eagle_map(genetic_map), sex_maps
    )
    info = BuildInfo(
        build, panel, map_name, frequencies, f"linkdatagen {version('pylinkdatagen')}"
    )
    write_annotation(out, annotation, info)
    typer.echo(f"Wrote {annotation.height} markers to {out}")


def show_version(value: bool) -> None:
    """Print the package version and exit."""
    if value:
        typer.echo(f"linkdatagen {version('pylinkdatagen')}")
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


def read_sample_names(path: Path | None) -> dict[str, str]:
    """Pedigree IID to VCF sample name, from a two-column whitespace-separated file."""
    if path is None:
        return {}
    pairs = (line.split() for line in path.read_text().splitlines() if line.strip())
    return {fields[0]: fields[1] for fields in pairs}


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
    binsize: Annotated[float, typer.Option(help="Bin size in cM; 0 keeps all.")] = 0.3,
    min_dist: Annotated[
        float | None,
        typer.Option(
            help="Minimum cM between selected markers [default: from binsize]."
        ),
    ] = None,
    mendel: Annotated[
        str, typer.Option(help="Mendel error action: keep, removeSNPs or removeGPF.")
    ] = "removeSNPs",
    sex_check: Annotated[
        str, typer.Option(help="On a failed sex check: fail, warn or off.")
    ] = "warn",
    min_dp: Annotated[int, typer.Option(help="Minimum FORMAT/DP of a call.")] = 10,
    min_gq: Annotated[int, typer.Option(help="Minimum FORMAT/GQ of a call.")] = 20,
    keep_filtered: Annotated[
        bool, typer.Option(help="Use records that fail FILTER.")
    ] = False,
    absent_as_ref: Annotated[
        bool,
        typer.Option(
            help="Call annotation sites absent from every VCF homozygous reference. "
            "Only for joint-called VCFs; prefer gVCFs or calling at the panel sites."
        ),
    ] = False,
    sample_names: Annotated[
        Path | None,
        typer.Option(help="Two columns: pedigree IID, VCF sample name.", exists=True),
    ] = None,
    regions: Annotated[
        str | None, typer.Option(help="Comma-separated chromosomes, e.g. 1,5,X.")
    ] = None,
    prog: Annotated[str, typer.Option(help="Outputs: merlin, plink.")] = "merlin,plink",
) -> None:
    """Prepare linkage inputs from VCF genotypes and a version-2 annotation."""
    from pylinkdatagen.io.genotypes.vcf import VcfFilters
    from pylinkdatagen.qc import MendelAction
    from pylinkdatagen.run.output import PROGRAMS, write_run
    from pylinkdatagen.run.pipeline import RunConfig, run_pipeline

    programs = tuple(p.strip() for p in prog.split(","))
    unknown = [p for p in programs if p not in PROGRAMS]
    if unknown:
        raise typer.BadParameter(f"unknown programs: {', '.join(unknown)}")
    if sex_check not in ("fail", "warn", "off"):
        raise typer.BadParameter("--sex-check must be fail, warn or off")
    config = RunConfig(
        ped=ped,
        vcfs=tuple(vcf),
        annotation=annot,
        pop=pop,
        binsize=binsize,
        min_dist=min_dist,
        mendel=MendelAction(mendel),
        sex_check=sex_check,
        filters=VcfFilters(min_dp=min_dp, min_gq=min_gq, pass_only=not keep_filtered),
        absent_as_ref=absent_as_ref,
        sample_names=read_sample_names(sample_names),
        regions=tuple(regions.split(",")) if regions else None,
    )
    info = write_run(out, run_pipeline(config), config, programs)
    markers = info["markers"]
    typer.echo(
        f"{markers['called']} sites called, {markers['after_mendel']} after Mendel "
        f"checks, {markers['selected']} selected. Outputs in {out}"
    )
