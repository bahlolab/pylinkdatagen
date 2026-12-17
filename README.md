# pylinkdatagen

`linkdatagen` prepares family SNP genotypes for linkage analysis. It checks sex and Mendelian consistency, thins markers to one informative SNP per genetic-map bin which is meant to keep the selected markers close to linkage equilibrium (this is not measured yet, see [issue #77](https://github.com/bahlolab/pylinkdatagen/issues/77)), and writes input files for MERLIN and PLINK.

This is a Python port of [LINKDATAGEN](https://bioinf.wehi.edu.au/software/linkdatagen/) from the Bahlo lab at WEHI. Version 0.1.0 extended it to the GRCh38 reference genome. Version 0.2.0 added GRCh37 annotations, PLINK data through a VCF exported with plink2, and array annotations from chip manifests.

**Status:** version 0.2.0 runs `linkdatagen run` on whole-genome sequencing data and on SNP array data, on GRCh38 or GRCh37. It reads per-sample gVCFs and joint-called VCFs. Array data come as a VCF exported from PLINK files, or as Illumina FinalReports. FinalReports work with the original LINKDATAGEN build 37 Illumina annotations, as in the Perl tool. They also work with an annotation built from a chip manifest, such as the Global Screening Array. Each release from v0.2.0 on holds a genome-wide annotation for each build and a Global Screening Array annotation for GRCh37.

## Install

The repository is private. You need collaborator access to `bahlolab/pylinkdatagen`. An SSH key that is added to your GitHub account is the simplest way to authenticate. Install the tool with [uv](https://docs.astral.sh/uv/). This puts `linkdatagen` on your `PATH`:

```sh
uv tool install "git+ssh://git@github.com/bahlolab/pylinkdatagen@v0.2.0"
linkdatagen --help
```

A plain `https://` URL fails for a private repository, because uv shows no password prompt. Without an SSH key, run `gh auth login` and then `gh auth setup-git`. After that, use `git+https://github.com/bahlolab/pylinkdatagen@v0.2.0` instead. To try the tool without installing it, run it once with `uvx`:

```sh
uvx --from "git+ssh://git@github.com/bahlolab/pylinkdatagen@v0.2.0" linkdatagen --help
```

The [tutorial](docs/tutorial.md) explains how to build MERLIN, which pylinkdatagen does not bundle. The script `scripts/build_merlin.sh` builds it.

## Quick start

You need a six-column pedigree file, one or more GRCh38 VCF, BCF or gVCF files, and the GRCh38 annotation attached to the release. For GRCh37 data, use the GRCh37 annotation of the same release. The tutorial explains how to download an annotation from the Releases page and check its SHA-256. Choose `--pop` from the population names in the annotation's `##populations` header line.

```sh
linkdatagen run \
  --ped family.ped \
  --vcf father.g.vcf.gz --vcf mother.g.vcf.gz --vcf child1.g.vcf.gz \
  --annot grch38_1kg30x_decode2019.tsv.gz \
  --pop EUR \
  --out run_family
```

A whole-genome trio of gVCFs took about 65 minutes and 46 GB of memory, so run it as a batch job and not on a login node. Cutting the gVCFs down first halves the reading time, as the [gVCF section of docs/wgs.md](docs/wgs.md#per-sample-gvcfs-preferred) explains.

The run writes QC reports and the input files for MERLIN and PLINK to the `--out` folder. The [tutorial](docs/tutorial.md) walks through a complete example and the MERLIN step. [Linkage from whole-genome sequencing](docs/wgs.md) covers the calling routes and the filters. [PLINK data](docs/plink.md) covers array data that come as PLINK files. [Linkage from Illumina FinalReports](docs/finalreport.md) covers array data that come as FinalReports.

[CHANGELOG.md](CHANGELOG.md) lists the changes in each release.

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
