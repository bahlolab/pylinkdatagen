# Credits and AI use

## The original LINKDATAGEN

pylinkdatagen is a port of LINKDATAGEN, written in Perl by Melanie Bahlo and Catherine Bromhead at the Walter and Eliza Hall Institute of Medical Research, with sequencing support added by Katherine Smith and later development by Rick Tankard. Their software, documentation and public test data are what make it possible to check this port at all.

If you use pylinkdatagen, please cite the original papers alongside it:

- Bahlo M, Bromhead CJ (2009). Generating linkage mapping files from Affymetrix SNP chip data. *Bioinformatics* 25(15):1961-1962. [doi:10.1093/bioinformatics/btp313](https://doi.org/10.1093/bioinformatics/btp313)
- Smith KR, Bromhead CJ, Hildebrand MS, et al. (2011). Reducing the exome search space for Mendelian diseases using genetic linkage analysis of exome genotypes. *Genome Biology* 12:R85. [doi:10.1186/gb-2011-12-9-r85](https://doi.org/10.1186/gb-2011-12-9-r85)

The Perl source is at [bahlolab/linkdatagen](https://github.com/bahlolab/linkdatagen) and the original documentation at [bioinf.wehi.edu.au/software/linkdatagen](https://bioinf.wehi.edu.au/software/linkdatagen/).

| Version | Role here |
| --- | --- |
| r997 (February 2016) | The behaviour pylinkdatagen reproduces. |
| `r997-tiebreak` | r997 with deterministic tie-breaking; the reference for exact comparisons. |
| `main` at `970177c`, `devel` at `1d5cec4` | Reference for features r997 lacks. |

## Use of AI

pylinkdatagen is being written with the help of an AI coding assistant, Claude Code (Anthropic's Claude models). It was used to read and summarise the Perl source and the published papers, draft Python code, tests and documentation, and write the scripts that run the Perl for comparison. A maintainer reviews every change before it is merged.

Correctness is not taken on trust from the assistant. Each part of the port is checked against the Perl itself, run in a container on public test data, as described in [Testing against the Perl](testing.md). Tests written with the assistant's help support that comparison but are not counted as evidence that the Perl has a bug; each entry in [Differences from the Perl](divergences.md) is to be reproduced by running the Perl.

## Validation status

The port is checked against `r997-tiebreak`, the Perl with deterministic tie-breaking, run in a container on public data. The pedigree, sex-chromosome SNP, call-rate, Mendel, selection and MERLIN and PLINK tables match it exactly on the scenarios in [Testing against the Perl](testing.md), apart from the documented [differences](divergences.md). The generated MERLIN scripts are run on a simulated family in the tests, and the PLINK files are loaded into PLINK 1.9 and plink2.

Some things have no Perl equivalent, so they are checked another way:

- GRCh38 was checked by comparing LOD scores with the hg19 results on the Smith et al. families. The maximum LOD agreed to 0.001, and the peak intervals overlapped well but not perfectly.
- Whole-genome VCFs and gVCFs were checked on public multi-generation families, with planted traits and several calling routes.
- The relatedness check, the absolute sex check and the population-fit check are new. They are checked with simulations and on the same families, not against the Perl.

Known limits (the [Known limits](limits.md) page covers the limits of the tool itself, such as linkage disequilibrium, memory and the X pseudoautosomal regions):

- The hg19 checks use three data sources (one Affymetrix 6.0 family and the Smith et al. families A, T and M), and the pedigrees of the Smith families are reconstructions.
- The public families are small. A family with more meioses would test the linkage results more strongly.
- Support for T2T-CHM13 and a direct PLINK 1 and PLINK 2 reader are planned but not implemented yet, so nothing is validated for them. PLINK data work through a VCF exported with plink2 (see [PLINK data](plink.md)).

[Testing against the Perl](testing.md) gives the results, and this section is updated as work lands.
