# pylinkdatagen

`linkdatagen` prepares family SNP genotypes for linkage analysis. It checks sex, relatedness and Mendelian consistency (whether each child's genotypes fit the parents). It then selects one informative SNP per bin of the genetic map. The aim is markers that are close to linkage equilibrium (statistically independent). Finally, it writes input files for MERLIN and PLINK.

This is a Python port of [LINKDATAGEN](https://bioinf.wehi.edu.au/software/linkdatagen/) from the Bahlo lab at WEHI. Version 0.1.0 extended it to the GRCh38 reference genome. Version 0.2.0 added GRCh37 annotations, PLINK data through a VCF exported with plink2, and array annotations from chip manifests.

Documentation: <https://bahlolab.github.io/pylinkdatagen/>, with one copy for each release.

**Status:** version 0.3.0 runs `linkdatagen run` on whole-genome sequencing data and on SNP array data, on GRCh38 or GRCh37. It reads per-sample gVCFs and joint-called VCFs. Array data come as a VCF exported from PLINK files, or as Illumina FinalReports. FinalReports work with the original LINKDATAGEN build 37 Illumina annotations, as in the Perl tool. They also work with an annotation built from a chip manifest, such as the Global Screening Array. Each release from v0.2.0 on holds a genome-wide annotation and a Global Screening Array annotation for each build.

## Install

Install the tool from [PyPI](https://pypi.org/project/pylinkdatagen/) with [uv](https://docs.astral.sh/uv/).

```sh
uv tool install pylinkdatagen
linkdatagen --help
```

To try the tool without installing it, run it once with `uvx`:

```sh
uvx --from pylinkdatagen linkdatagen --help
```

To install an unreleased commit, or a release that is not on PyPI, install from GitHub at a tag or a commit:

```sh
uv tool install "git+https://github.com/bahlolab/pylinkdatagen@v0.3.0"
```

The [tutorial](https://github.com/bahlolab/pylinkdatagen/blob/main/docs/tutorial.md) explains how to build MERLIN, and runs an example of producing a LOD plot on a simulated family.

## Quick start

You need a six-column pedigree file and one or more GRCh38 VCF, BCF or gVCF files. You also need an annotation from the [release](https://github.com/bahlolab/pylinkdatagen/releases). The tutorial explains how to download an annotation from the Releases page and check its SHA-256. Choose `--pop` from the population names in the annotation's `##populations` header line.

```sh
linkdatagen run \
  --ped family.ped \
  --vcf father.g.vcf.gz --vcf mother.g.vcf.gz --vcf child1.g.vcf.gz \
  --annot grch38_1kg30x_decode2019.tsv.gz \
  --pop EUR \
  --out run_family
```

The run writes QC reports and the input files for MERLIN and PLINK to the `--out` folder. The [tutorial](https://github.com/bahlolab/pylinkdatagen/blob/main/docs/tutorial.md) walks through a complete example and the MERLIN step. [Linkage from whole-genome sequencing](https://github.com/bahlolab/pylinkdatagen/blob/main/docs/wgs.md) covers the calling routes and the filters. [PLINK data](https://github.com/bahlolab/pylinkdatagen/blob/main/docs/plink.md) covers array data that come as PLINK files. [Linkage from Illumina FinalReports](https://github.com/bahlolab/pylinkdatagen/blob/main/docs/finalreport.md) covers array data that come as FinalReports.

## Development

```sh
uv sync
uv run pre-commit install
uv run pytest
uv run linkdatagen --help
```

Compatibility with the Perl tool is tested against a containerised copy of it running on public test data. See [docs/testing.md](https://github.com/bahlolab/pylinkdatagen/blob/main/docs/testing.md).

## Credits

LINKDATAGEN was written by Melanie Bahlo, Catherine Bromhead and colleagues at WEHI. If you use pylinkdatagen, please also cite the original papers below. Every intentional difference from the Perl is listed in [docs/divergences.md](https://github.com/bahlolab/pylinkdatagen/blob/main/docs/divergences.md). The port is being written with the help of an AI coding assistant and checked against the Perl itself. [docs/credits.md](https://github.com/bahlolab/pylinkdatagen/blob/main/docs/credits.md) says how.

## References

- Bahlo M, Bromhead CJ (2009). Generating linkage mapping files from Affymetrix SNP chip data. *Bioinformatics* 25(15):1961-1962.
- Smith KR, Bromhead CJ, Hildebrand MS, et al. (2011). Reducing the exome search space for Mendelian diseases using genetic linkage analysis of exome genotypes. *Genome Biology* 12:R85.

## Licence

GPL-2.0-or-later.
