# pylinkdatagen

`linkdatagen` prepares family SNP genotypes for linkage analysis. It checks sex and Mendelian consistency, thins markers to one informative SNP per genetic-map bin so that linkage equilibrium approximately holds, and writes input files for MERLIN, ALLEGRO, MORGAN, PLINK and other linkage programs.

This is a Python port of [LINKDATAGEN](https://bioinf.wehi.edu.au/software/linkdatagen/) from the Bahlo lab at WEHI, extended to the GRCh38 reference genome in version 0.1.0. Support for T2T-CHM13 and for PLINK 1 and PLINK 2 data is planned.

**Status:** version 0.1.0 runs `linkdatagen run` on GRCh38 whole-genome sequencing data. It reads per-sample gVCFs and joint-called VCFs. It also reads Illumina FinalReports, as the Perl tool does, with the original LINKDATAGEN build 37 Illumina annotations. Other routes, including T2T-CHM13 and PLINK input, are in development. For those, use the Perl LINKDATAGEN for now.

## Install

The repository is private, so you need collaborator access and GitHub credentials. If you signed in with `gh auth login`, run `gh auth setup-git` first so that git can use your credentials over HTTPS. You can also use the SSH form of the URL shown in the tutorial. Install the tool with [uv](https://docs.astral.sh/uv/). This puts `linkdatagen` on your `PATH`:

```sh
uv tool install "git+https://github.com/bahlolab/pylinkdatagen@v0.1.0"
linkdatagen --help
```

To try it without installing, run it once with `uvx`:

```sh
uvx --from "git+https://github.com/bahlolab/pylinkdatagen@v0.1.0" linkdatagen --help
```

The [tutorial](docs/tutorial.md) shows the SSH form of the URL. It also explains how to build MERLIN, which pylinkdatagen does not bundle. The script `scripts/build_merlin.sh` builds it.

## Quick start

You need a six-column pedigree file, one or more GRCh38 VCF, BCF or gVCF files, and the GRCh38 annotation attached to the release. The tutorial explains how to download the annotation and check its SHA-256. Choose `--pop` from the population names in the annotation's `##populations` header line.

```sh
linkdatagen run \
  --ped family.ped \
  --vcf father.g.vcf.gz --vcf mother.g.vcf.gz --vcf child1.g.vcf.gz \
  --annot ANNOTATION_FILE.tsv.gz \
  --pop EUR \
  --out run_family
```

A whole-genome trio of gVCFs took about 65 minutes and 46 GB of memory, so run it as a batch job and not on a login node. Cutting the gVCFs down first halves the reading time, as the [gVCF section of docs/wgs.md](docs/wgs.md#per-sample-gvcfs-preferred) explains.

The run writes QC reports and the input files for MERLIN and the other programs to the `--out` folder. The [tutorial](docs/tutorial.md) walks through a complete example and the MERLIN step. [Linkage from whole-genome sequencing](docs/wgs.md) covers the calling routes and the filters. [Linkage from Illumina FinalReports](docs/finalreport.md) covers array data.

## Development

```sh
uv sync
uv run pre-commit install
uv run pytest
uv run linkdatagen --help
```

Compatibility with the Perl tool is tested against a containerised copy of it running on public test data; see [docs/testing.md](docs/testing.md).

## Credits

LINKDATAGEN was written by Melanie Bahlo, Catherine Bromhead and colleagues at WEHI. If you use pylinkdatagen, please also cite the original papers below. Every intentional difference from the Perl is listed in [docs/divergences.md](docs/divergences.md). The port is being written with the help of an AI coding assistant and checked against the Perl itself; [docs/credits.md](docs/credits.md) says how.

## References

- Bahlo M, Bromhead CJ (2009). Generating linkage mapping files from Affymetrix SNP chip data. *Bioinformatics* 25(15):1961-1962.
- Smith KR, Bromhead CJ, Hildebrand MS, et al. (2011). Reducing the exome search space for Mendelian diseases using genetic linkage analysis of exome genotypes. *Genome Biology* 12:R85.

## Licence

GPL-2.0-or-later.
