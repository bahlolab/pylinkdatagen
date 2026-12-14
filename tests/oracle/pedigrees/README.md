# Reconstructed pedigrees for the Smith et al. (2011) families

The public Smith et al. (2011) test data contain genotypes for the four sequenced people but no pedigree files. These pedigrees are reconstructed from the paper's descriptions so that the Perl and Python tools can be run on the data. They are test fixtures, not the families' true pedigrees, and are not suitable for reproducing the paper's LOD scores.

Sex was checked against chrX heterozygosity in each person's HapMap II VCF: A-7 0.116 and M-3 0.089 (female), M-4 0.008 and T-1 0.010 (male).

| File | Family | Structure |
| --- | --- | --- |
| `famA.ped` | A, recessive | Affected daughter A-7 of first cousins (8 and 9); grandparents 1 and 2 are the shared ancestors. Only A-7 is genotyped. |
| `famT.ped` | T, recessive | Affected son T-1 of first cousins once removed: father 8 is a first cousin of mother 11's mother 9. Only T-1 is genotyped. |
| `famM.ped` | M, dominant | Affected siblings M-3 (female) and M-4 (male) with ungenotyped parents 1 and 2. |

Sample-linkage files: `*.ws` are `-whichSamplesFile` files (columns of the BRLMM call file); `*.wsl` are `-whichSamplesList` files naming each person's Illumina FinalReport, relative to `-callDir`.

## 1000 Genomes three-generation families

The 30x 1000 Genomes release (Byrska-Bishop et al. 2022) includes three families with three sequenced generations. The release's pedigree table (`20130606_g1k_3202_samples_ped_population.txt`) gives them different family IDs in each generation; these files join each family under one ID. Every member is in the 30x phased panel, and affection status is unknown (0). `scripts/annotation/validate_families.sbatch` runs them.

| File | Population | Structure |
| --- | --- | --- |
| `kg_chs.ped` | CHS | HG00656 and HG00657 with children HG00658 and HG00702; HG00702 and HG00701 with son HG00703. |
| `kg_mxl1.ped` | MXL | NA19679 and NA19678 with daughters NA19675 and NA19680; NA19675 and NA19676 with daughter NA19677. |
| `kg_mxl2.ped` | MXL | NA19661 and NA19660 with children NA19662 and NA19685; NA19685 and NA19684 with daughter NA19686. |

## Affymetrix test family split into families

`affy_fams.ped` and `affy_fams3.ped` regroup the people of the WEHI Affymetrix test pedigree (`ped1.ped`) for the WFHBS oracle scenarios. Family D keeps 23 and 26 with their ungenotyped parents and grandparents. Family E holds 9, her daughter 56 and 56's ungenotyped father 55. In this file 9 is a founder. `affy_fams3.ped` adds family F, one ungenotyped person. The `.ws` files map each row to the same call-file column as `ped1.ped` and `wsf`.

`affy_founders.ped` is for the `-freq` scenarios. Family D holds 23 (a female) and 26 (a male), both made founders, and family E is as in `affy_fams.ped`, with 9 a founder. Three genotyped founders, one of them male, give `alleleFreqs.txt` counts to compare.
