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

As of 4 November 2026, the code that reads pedigrees, annotations and genotype calls produces the same pedigree, sex-chromosome SNP and call-rate tables as `r997-tiebreak` on eight scenarios: three Affymetrix 6.0, three exome sequencing and two Illumina FinalReport. The counts r997 reports while reading also match.

Known limits of that validation:

- Only hg19 annotations and three data sources (one Affymetrix 6.0 family and the Smith et al. families A, T and M) have been tested.
- Marker selection, the Mendelian and sex checks, and every linkage-program output are not yet ported, so are not validated.
- GRCh38, T2T-CHM13, PLINK input and VCF output have no Perl equivalent to compare with. They will be validated separately, by comparing linkage results, and this page will say how when they exist.

This section will be kept up to date as work lands.
