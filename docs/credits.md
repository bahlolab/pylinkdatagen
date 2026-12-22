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

The table below is written by `scripts/validation_report.py` from the scenario list, the golden file and the oracle tests, and a test fails when it is out of date. It lists what the repository compares. It does not list test results from any one machine.

<!-- validation-table:begin (written by scripts/validation_report.py) -->

The oracle runs 87 scenarios on public data. The output file counts come from `tests/oracle/golden.json`, which holds the output checksums of the `r997-tiebreak` runs. Each oracle test compares the port with that run, and CI checks that a fresh Perl run still matches the golden file.

| Scenario | Data | Options | Output files | Stages compared | Result |
| --- | --- | --- | --- | --- | --- |
| `affy_all` | Affymetrix, chip 6 | `-prog all`, `-binsize 0.3`, `-MendelErrors removeSNPs` | 401 | readers, Mendel and call-rate checks, marker selection, MERLIN and PLINK files | Compared stage by stage, apart from documented divergences |
| `affy_keep_bin0` | Affymetrix, chip 6 | `-prog me,pl,cp`, `-binsize 0`, `-MendelErrors keep` | 163 | Mendel and call-rate checks, marker selection, MERLIN and PLINK files | Compared stage by stage, apart from documented divergences |
| `affy_gpf_random` | Affymetrix, chip 6 | `-prog me,pl`, `-MendelErrors removeGPF`, `-randomSNP`, `-seed 12345` | 142 | Mendel and call-rate checks, marker selection | Compared stage by stage, apart from documented divergences |
| `affy_wfhbs` | Affymetrix, chip 6 | `-prog me,al,mo,pr`, `-MendelErrors removeSNPs`, `-removeWFHBS` | 303 | Mendel and call-rate checks, marker selection, MERLIN files | Compared stage by stage, apart from documented divergences |
| `affy_wfhbs_union_fams` | Affymetrix, chip 6 | `-prog me`, `-MendelErrors removeSNPs`, `-removeWFHBS u` | 139 | Mendel and call-rate checks, marker selection, MERLIN files | Compared stage by stage, apart from documented divergences |
| `affy_wfhbs_inter_fams` | Affymetrix, chip 6 | `-prog me`, `-MendelErrors removeSNPs`, `-removeWFHBS i` | 139 | Mendel and call-rate checks, marker selection, MERLIN files | Compared stage by stage, apart from documented divergences |
| `affy_freq_pophet` | Affymetrix, chip 6 | `-prog me`, `-freq`, `-popHetTest verbose`, `-pop YRI`, `-MendelErrors removeSNPs` | 142 | readers, Mendel and call-rate checks, marker selection, allele frequencies | Compared stage by stage, apart from documented divergences |
| `affy_freq_keep` | Affymetrix, chip 6 | `-prog me,pl`, `-freq`, `-MendelErrors keep` | 142 | Mendel and call-rate checks, marker selection, allele frequencies | Compared stage by stage, apart from documented divergences |
| `affy_freq_regions` | Affymetrix, chip 6 | `-prog me,pl`, `-freq`, `-regions 1,22,X`, `-MendelErrors removeSNPs` | 42 | Mendel and call-rate checks, marker selection, allele frequencies | Compared stage by stage, apart from documented divergences |
| `affy_bestpop` | Affymetrix, chip 6 | `-bestPopTest`, `-MendelErrors removeSNPs` | 18 | none | Perl output pinned by the golden file only, no test compares the port |
| `affy_regions_maf` | Affymetrix, chip 6 | `-prog me,pl`, `-regions 1,5,22`, `-minMAF 0.1`, `-binsize 0.5`, `-minDist 0.3`, `-MendelErrors removeSNPs` | 41 | readers, Mendel and call-rate checks, marker selection, MERLIN and PLINK files | Compared stage by stage, apart from documented divergences |
| `mps_famA` | sequencing VCF, chip 1 | `-pop CEU`, `-prog all`, `-MendelErrors removeSNPs` | 402 | readers, Mendel and call-rate checks, marker selection, MERLIN and PLINK files | Compared stage by stage, apart from documented divergences |
| `mps_famT` | sequencing VCF, chip 1 | `-pop CEU`, `-prog me,al,mo,pl`, `-MendelErrors removeSNPs` | 283 | Mendel and call-rate checks, marker selection | Compared stage by stage, apart from documented divergences |
| `mps_famM` | sequencing VCF, chip 1 | `-pop CEU`, `-prog all`, `-MendelErrors removeSNPs` | 402 | readers, Mendel and call-rate checks, marker selection, MERLIN and PLINK files | Compared stage by stage, apart from documented divergences |
| `mps_famM_hapmap3` | sequencing VCF, chip 2 | `-pop TSI`, `-prog me,pl`, `-MendelErrors removeSNPs` | 142 | readers, Mendel and call-rate checks, marker selection, MERLIN and PLINK files | Compared stage by stage, apart from documented divergences |
| `illumina_famA_610` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 141 | readers, Mendel and call-rate checks, marker selection, MERLIN and PLINK files, `run --finalreport` | Compared stage by stage, apart from documented divergences |
| `illumina_famT_610` | Illumina, chip 2 | `-pop CEU`, `-prog me,al,pl`, `-MendelErrors removeSNPs` | 211 | readers, Mendel and call-rate checks, marker selection, MERLIN and PLINK files, `run --finalreport` | Compared stage by stage, apart from documented divergences |
| `illumina_famA_610_exact` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 142 | `run --finalreport` | Whole run byte for byte, apart from documented divergences |
| `illumina_famT_610_exact` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 142 | `run --finalreport` | Whole run byte for byte, apart from documented divergences |
| `illumina_famT_610_pophet_exact` | Illumina, chip 2 | `-pop CEU`, `-binsize 0`, `-MendelErrors keep`, one step each with `-popHetTest summary` / `-popHetTest verbose` / `-popHetTest perChr` / `-popHetTest perChrVerbose` | 68 | population tests | Compared stage by stage, apart from documented divergences |
| `illumina_famA_610_pophet_exact` | Illumina, chip 2 | `-pop TSI`, `-popHetTest perChrVerbose`, `-binsize 0`, `-MendelErrors keep` | 18 | population tests | Compared stage by stage, apart from documented divergences |
| `illumina_famT_610_bestpop_exact` | Illumina, chip 2 | `-bestPopTest`, `-binsize 0`, `-MendelErrors keep` | 19 | population tests | Compared stage by stage, apart from documented divergences |
| `illumina_famA_610_bestpop_exact` | Illumina, chip 2 | `-bestPopTest`, `-binsize 0`, `-MendelErrors keep` | 19 | population tests | Compared stage by stage, apart from documented divergences |
| `illumina_famT_probe_ids` | Illumina, chip 2 | `-pop CEU`, `-prog me,al,pl`, `-MendelErrors removeSNPs` | 212 | Mendel and call-rate checks, marker selection, MERLIN and PLINK files, `run --finalreport` | Compared stage by stage, apart from documented divergences |
| `illumina_famT_probe_ids_exact` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 143 | `run --finalreport` | Whole run byte for byte, apart from documented divergences |
| `illumina_famT_probe_ids_gpf` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeGPF` | 143 | Mendel and call-rate checks, marker selection, MERLIN and PLINK files | Compared stage by stage, apart from documented divergences |
| `illumina_famT_probe_ids_freq` | Illumina, chip 2 | `-pop CEU`, `-prog me`, `-freq`, `-MendelErrors removeSNPs` | 141 | Mendel and call-rate checks, marker selection, allele frequencies | Compared stage by stage, apart from documented divergences |
| `illumina_famT_hapmap2u` | Illumina, chip 7 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 26 | none | Perl output pinned by the golden file only, no test compares the port |
| `affy_random_seed7_bin05` | Affymetrix, chip 6 | `-prog me`, `-randomSNP`, `-seed 7`, `-binsize 0.5`, `-minDist 0.1`, `-MendelErrors removeSNPs` | 139 | Mendel and call-rate checks, marker selection, MERLIN files | Compared stage by stage, apart from documented divergences |
| `affy_random_default_seed_regions` | Affymetrix, chip 6 | `-prog me`, `-randomSNP`, `-regions 2,7,X`, `-MendelErrors removeSNPs` | 39 | Mendel and call-rate checks, marker selection | Compared stage by stage, apart from documented divergences |
| `mps_famM_random` | sequencing VCF, chip 1 | `-pop CEU`, `-prog me`, `-randomSNP`, `-seed 2026`, `-binsize 0.2`, `-minDist 0.05`, `-MendelErrors removeSNPs` | 140 | Mendel and call-rate checks, marker selection | Compared stage by stage, apart from documented divergences |
| `illumina_famT_610_minmaf_exact` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs`, `-minMAF 0.25` | 142 | `run --finalreport` | Whole run byte for byte, apart from documented divergences |
| `illumina_famT_610_maf_range_exact` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs`, `-minMAF 0.1`, `-maxMAF 0.4` | 142 | `run --finalreport` | Whole run byte for byte, apart from documented divergences |
| `illumina_famT_610_maf_boundary_exact` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs`, `-minMAF 0.07`, `-maxMAF 0.33` | 142 | `run --finalreport` | Whole run byte for byte, apart from documented divergences |
| `illumina_famT_610_removeais_exact` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs`, `-removeAIS` | 145 | `run --finalreport` | Whole run byte for byte, apart from documented divergences |
| `illumina_famT_610_randomsnp_exact` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs`, `-randomSNP`, `-seed 7` | 142 | `run --finalreport` | Whole run byte for byte, apart from documented divergences |
| `edge_all_missing_all` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 36 | edge-case stops | Where r997 stops or does nothing, the port's stop is checked, apart from documented divergences |
| `edge_all_missing_child` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 36 | edge-case outputs | Compared stage by stage, apart from documented divergences |
| `edge_base` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 36 | edge-case outputs | Compared stage by stage, apart from documented divergences |
| `edge_bz2_calls` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 36 | edge-case outputs | Compared stage by stage, apart from documented divergences |
| `edge_crlf_annot` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 36 | edge-case outputs | Compared stage by stage, apart from documented divergences |
| `edge_crlf_calls` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 36 | edge-case outputs | Compared stage by stage, apart from documented divergences |
| `edge_crlf_ped` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 36 | edge-case outputs | Compared stage by stage, apart from documented divergences |
| `edge_dup_annot` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 36 | edge-case outputs | Compared stage by stage, apart from documented divergences |
| `edge_dup_report_conflict` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 5 | edge-case stops | Where r997 stops or does nothing, the port's stop is checked, apart from documented divergences |
| `edge_dup_report_same` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 5 | edge-case stops | Where r997 stops or does nothing, the port's stop is checked, apart from documented divergences |
| `edge_empty_annot` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 26 | edge-case stops | Where r997 stops or does nothing, the port's stop is checked, apart from documented divergences |
| `edge_empty_chrom` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 36 | edge-case outputs | Compared stage by stage, apart from documented divergences |
| `edge_empty_ped` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 2 | edge-case stops | Where r997 stops or does nothing, the port's stop is checked, apart from documented divergences |
| `edge_empty_report` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 5 | edge-case stops | Where r997 stops or does nothing, the port's stop is checked, apart from documented divergences |
| `edge_equal_cm_bins` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 36 | edge-case outputs | Compared stage by stage, apart from documented divergences |
| `edge_gz_calls` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 36 | edge-case outputs | Compared stage by stage, apart from documented divergences |
| `edge_header_only_annot` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 26 | edge-case stops | Where r997 stops or does nothing, the port's stop is checked, apart from documented divergences |
| `edge_header_only_report` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 5 | edge-case stops | Where r997 stops or does nothing, the port's stop is checked, apart from documented divergences |
| `edge_no_typed_parents` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 36 | edge-case outputs | Compared stage by stage, apart from documented divergences |
| `edge_one_sample` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 36 | edge-case outputs | Compared stage by stage, apart from documented divergences |
| `edge_one_snp_chrom` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 36 | edge-case outputs | Compared stage by stage, apart from documented divergences |
| `div_01_mindist0` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs`, `-minDist 0` | 16 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_05_one_selected_marker` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 42 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_13_pedigree_path` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 17 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_18_calldir_no_slash` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 5 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_19_header_with_digit` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 2 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_31_frequency_out_of_range` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 37 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_32_unparsable_snp_type` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs`, `-binsize 0.05` | 37 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_32_snp_type_control` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs`, `-binsize 0.05` | 37 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_15_fastphase_regions` | Illumina, chip 2 | `-pop CEU`, `-prog me,fp`, `-regions 1`, `-MendelErrors removeSNPs` | 53 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_16_sex_check_stop` | Illumina, chip 2 | `-pop CEU`, `-prog me`, `-MendelErrors removeSNPs` | 9 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_16_sex_check_control` | Illumina, chip 2 | `-pop CEU`, `-prog me`, `-MendelErrors removeSNPs` | 35 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_33_crlf_sample_list` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 5 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_34_two_pedigree_errors` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 2 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_37_unknown_sex_child` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 32 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_37_male_child_control` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 37 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_38_unknown_sex_het_child` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 37 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_38_female_het_child_control` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 37 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_65_blank_pedigree_line` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 2 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_62_stem_with_space` | Illumina, chip 2 | `1.ped"`, `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs` | 37 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_30_row_count_only` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs`, `-binsize 0.05` | 37 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_51_bestpop_with_prog` | Illumina, chip 2 | `-bestPopTest`, `-prog me`, `-MendelErrors removeSNPs` | 1 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_58_array_style_names` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs`, `-binsize 0.05` | 37 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_63_genome_script_x_only` | Illumina, chip 2 | `-pop CEU`, `-prog me`, `-regions X`, `-MendelErrors removeSNPs` | 30 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_66_short_annotation_row` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs`, `-binsize 0.05` | 37 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_71_long_names` | Illumina, chip 2 | `-pop CEU`, `-prog me,mo`, `-MendelErrors removeSNPs` | 43 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_30_remove_ais` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs`, `-binsize 0.05`, `-removeAIS` | 37 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_30_missing_rows_no_option` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs`, `-binsize 0.05` | 5 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_46_two_samples_per_file` | Illumina, chip 2 | `-pop CEU`, `-prog me,pl`, `-MendelErrors removeSNPs`, `-binsize 0.05` | 37 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_51_bestpop_with_pop` | Illumina, chip 2 | `-bestPopTest`, `-pop CEU`, `-MendelErrors removeSNPs` | 1 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |
| `div_71_name_with_comma` | Illumina, chip 2 | `-pop CEU`, `-prog me,mo`, `-MendelErrors removeSNPs` | 43 | r997 side of register entries (port not run) | Shows what the register says r997 does; the port is not run |

Pinned Perl versions:

- r997 (SHA-256 of the release archive): `95820aecab024d0f66cfe65f1a039ecd790154f298030ddc138203702f430bde`
- main (commit of bahlolab/linkdatagen): `970177c`
- devel (commit of bahlolab/linkdatagen): `1d5cec4`
- r997-tiebreak: r997 with `tests/oracle/r997-tiebreak.patch` applied, which orders ties deterministically

<!-- validation-table:end -->

Some things have no Perl equivalent, so they are checked another way:

- GRCh38 was checked by comparing LOD scores with the hg19 results on the Smith et al. families. The maximum LOD agreed to 0.001, and the peak intervals overlapped well but not perfectly.
- Whole-genome VCFs and gVCFs were checked on public multi-generation families, with planted traits and several calling routes.
- The relatedness check, the absolute sex check and the population-fit check are new. They are checked with simulations and on the same families, not against the Perl.

Known limits:

- The hg19 checks use three data sources (one Affymetrix 6.0 family and the Smith et al. families A, T and M), and the pedigrees of the Smith families are reconstructions.
- The public families are small. A family with more meioses would test the linkage results more strongly.

[How linkdatagen is tested](testing.md) gives the results.
