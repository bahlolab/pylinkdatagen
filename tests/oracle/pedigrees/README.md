# Reconstructed pedigrees for the Smith et al. (2011) families

The public Smith et al. (2011) test data contain genotypes for the four sequenced people but no pedigree files. These pedigrees are reconstructed from the paper's descriptions so that the Perl and Python tools can be run on the data. They are test fixtures, not the families' true pedigrees, and are not suitable for reproducing the paper's LOD scores.

Sex was checked against chrX heterozygosity in each person's HapMap II VCF: A-7 0.116 and M-3 0.089 (female), M-4 0.008 and T-1 0.010 (male).

| File | Family | Structure |
| --- | --- | --- |
| `famA.ped` | A, recessive | Affected daughter A-7 of first cousins (8 and 9); grandparents 1 and 2 are the shared ancestors. Only A-7 is genotyped. |
| `famT.ped` | T, recessive | Affected son T-1 of first cousins once removed: father 8 is a first cousin of mother 11's mother 9. Only T-1 is genotyped. |
| `famM.ped` | M, dominant | Affected siblings M-3 (female) and M-4 (male) with ungenotyped parents 1 and 2. |

Sample-linkage files: `*.ws` are `-whichSamplesFile` files (columns of the BRLMM call file); `*.wsl` are `-whichSamplesList` files naming each person's Illumina FinalReport, relative to `-callDir`.
