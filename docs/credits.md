# Credits and AI use

## The original LINKDATAGEN

pylinkdatagen is a port of LINKDATAGEN, written in Perl at the Walter and Eliza Hall Institute of Medical Research. The Perl source names Melanie Bahlo, Catherine Bromhead, Thomas Scerri, Katherine Smith, Rick Tankard and Luke Gandolfo as the copyright holders for 2009 to 2014. Their software, documentation and public test data are what make it possible to check this port at all.

If you use pylinkdatagen, please cite the original papers alongside it:

- Bahlo M, Bromhead CJ (2009). Generating linkage mapping files from Affymetrix SNP chip data. *Bioinformatics* 25(15):1961-1962. [doi:10.1093/bioinformatics/btp313](https://doi.org/10.1093/bioinformatics/btp313)
- Smith KR, Bromhead CJ, Hildebrand MS, et al. (2011). Reducing the exome search space for Mendelian diseases using genetic linkage analysis of exome genotypes. *Genome Biology* 12:R85. [doi:10.1186/gb-2011-12-9-r85](https://doi.org/10.1186/gb-2011-12-9-r85)

The Perl source is at [bahlolab/linkdatagen](https://github.com/bahlolab/linkdatagen) and the original documentation at [bioinf.wehi.edu.au/software/linkdatagen](https://bioinf.wehi.edu.au/software/linkdatagen/).

| Version | Role here |
| --- | --- |
| r997 (February 2016) | The behaviour pylinkdatagen reproduces. |
| `r997-tiebreak` | r997 with deterministic tie-breaking; the reference for exact comparisons. |
| `main` at `970177c`, `devel` at `1d5cec4` | Reference for features r997 lacks. |

## Methods and data

pylinkdatagen writes input for other tools and uses public data. Please cite them as well when your work relies on them.

- MERLIN: Abecasis GR, Cherny SS, Cookson WO, Cardon LR (2002). Merlin: rapid analysis of dense genetic maps using sparse gene flow trees. *Nature Genetics* 30:97-101. [doi:10.1038/ng786](https://doi.org/10.1038/ng786)
- PLINK 1: Purcell S, Neale B, Todd-Brown K, et al. (2007). PLINK: a tool set for whole-genome association and population-based linkage analyses. *American Journal of Human Genetics* 81(3):559-575. [doi:10.1086/519795](https://doi.org/10.1086/519795)
- PLINK 1.9 and 2: Chang CC, Chow CC, Tellier LC, Vattikuti S, Purcell SM, Lee JJ (2015). Second-generation PLINK: rising to the challenge of larger and richer datasets. *GigaScience* 4:7. [doi:10.1186/s13742-015-0047-8](https://doi.org/10.1186/s13742-015-0047-8)
- KING: Manichaikul A, Mychaleckyj JC, Rich SS, Daly K, Sale M, Chen WM (2010). Robust relationship inference in genome-wide association studies. *Bioinformatics* 26:2867-2873. [doi:10.1093/bioinformatics/btq559](https://doi.org/10.1093/bioinformatics/btq559)
- HapMap II, the source of the genetic map positions in the legacy Illumina annotations: The International HapMap Consortium (2007). A second generation human haplotype map of over 3.1 million SNPs. *Nature* 449:851-861. [doi:10.1038/nature06258](https://doi.org/10.1038/nature06258)
- HapMap 3, the source of the frequencies for 11 populations in the legacy Illumina annotations: The International HapMap 3 Consortium (2010). Integrating common and rare genetic variation in diverse human populations. *Nature* 467:52-58. [doi:10.1038/nature09298](https://doi.org/10.1038/nature09298)
- SHAPEIT2, which phased the 1000 Genomes phase 3 panel: Delaneau O, Zagury JF, Marchini J (2013). Improved whole-chromosome phasing for disease and population genetic studies. *Nature Methods* 10(1):5-6. [doi:10.1038/nmeth.2307](https://doi.org/10.1038/nmeth.2307)
- MVNcall, which called the phase 3 genotypes: Menelaou A, Marchini J (2013). Genotype calling and phasing using next-generation sequencing reads and a haplotype scaffold. *Bioinformatics* 29(1):84-91. [doi:10.1093/bioinformatics/bts632](https://doi.org/10.1093/bioinformatics/bts632)
- deCODE 2019 genetic map: Halldorsson BV, et al. (2019). Characterizing mutagenic effects of recombination through a sequence-level genetic map. *Science* 363:eaau1043. [doi:10.1126/science.aau1043](https://doi.org/10.1126/science.aau1043)
- 1000 Genomes 30x panel: Byrska-Bishop M, et al. (2022). High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. *Cell* 185:3426-3440. [doi:10.1016/j.cell.2022.08.004](https://doi.org/10.1016/j.cell.2022.08.004)
- 1000 Genomes phase 3: The 1000 Genomes Project Consortium (2015). A global reference for human genetic variation. *Nature* 526:68-74. [doi:10.1038/nature15393](https://doi.org/10.1038/nature15393)
- Platinum Pedigree: Porubsky D, et al. (2025). Human de novo mutation rates from a four-generation pedigree reference. *Nature* 643:427-436. [doi:10.1038/s41586-025-08922-2](https://doi.org/10.1038/s41586-025-08922-2)
- Platinum Pedigree, second paper: Kronenberg ZN, et al. (2025). The Platinum Pedigree: a long-read benchmark for genetic variants. *Nature Methods* 22:1669-1676. [doi:10.1038/s41592-025-02750-y](https://doi.org/10.1038/s41592-025-02750-y)

[Building the annotations](annotations.md#data-sources-and-attribution) says which of these sources each annotation file uses.

## Licence

pylinkdatagen is a modified translation of LINKDATAGEN and is released under GPL-2.0-or-later. The `NOTICE` file in the repository names the copyright holders of the original.

## Use of AI

pylinkdatagen is being written with the help of an AI coding assistant, Claude Code (Anthropic's Claude models). It was used to read and summarise the Perl source and the published papers, draft Python code, tests and documentation, and write the scripts that run the Perl for comparison. A maintainer reviews every change before it is merged.

Correctness is not taken on trust from the assistant. Each part of the port is checked against the Perl itself, run in a container on public test data, as described in [How linkdatagen is tested](testing.md). Tests written with the assistant's help support that comparison but are not counted as evidence that the Perl has a bug; each entry in [Differences from the Perl](divergences.md) is to be reproduced by running the Perl.

## Validation status

The port is checked against `r997-tiebreak`, the Perl with deterministic tie-breaking, run in a container on public data. The pedigree, sex-chromosome SNP, call-rate, Mendel, selection and MERLIN and PLINK tables match it exactly on the scenarios in [How linkdatagen is tested](testing.md), apart from the documented [differences](divergences.md). The generated MERLIN scripts are run on a simulated family in the tests, and the PLINK files are loaded into PLINK 1.9 and plink2.

Some things have no Perl equivalent, so they are checked another way:

- GRCh38 was checked by comparing LOD scores with the hg19 results on the Smith et al. families. The maximum LOD agreed to 0.001, and the peak intervals overlapped well but not perfectly.
- Whole-genome VCFs and gVCFs were checked on public multi-generation families, with planted traits and several calling routes.
- The relatedness check, the absolute sex check and the population-fit check are new. They are checked with simulations and on the same families, not against the Perl.

Known limits:

- The hg19 checks use three data sources (one Affymetrix 6.0 family and the Smith et al. families A, T and M), and the pedigrees of the Smith families are reconstructions.
- The public families are small. A family with more meioses would test the linkage results more strongly.
- Support for T2T-CHM13 and a direct PLINK 1 and PLINK 2 reader are planned but not implemented yet, so nothing is validated for them. PLINK data work through a VCF exported with plink2 (see [PLINK data](plink.md)).

[How linkdatagen is tested](testing.md) gives the results, and this section is updated as work lands.
