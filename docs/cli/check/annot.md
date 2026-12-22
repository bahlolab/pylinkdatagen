# linkdatagen check annot

The command detects the format of the annotation and reads it without filters. It prints the format, the number of markers, the chromosomes, any markers without a chromosome and, for a version-2 annotation, the build and the populations. A file that cannot be parsed is reported as an error.

For a version-2 annotation it applies the checks of `run` that need no pedigree or population choice. The checks that depend on the population are made for each population in the header, and the command works on one small copy of the rows on chromosomes 1 to 22 and X outside the X pseudoautosomal regions, shared by populations that have the same missing frequencies.

- If the markers have REF alleles, the annotation is for `--vcf`. It must have population frequencies. Every marker must have a REF allele, and no marker ID may repeat. A marker with no ALT allele is not an error, and the command notes how many there are. For each population, some marker with a frequency must be on chromosomes 1 to 22 or X, and the genetic map must not decrease along a chromosome.
- If no marker has REF or ALT, it is an array annotation for `--finalreport`. It must have population frequencies, its aliases must be unambiguous and no marker may be on the bottom strand. For each population, the same marker and map checks apply, and every frequency on chromosomes 1 to 22 and X must be from 0 to 1.
- A mix of markers with and without REF is an error.

If some populations fail a check and others pass, the command succeeds and prints a line `Note: population <name>: <reason>` for each one that fails. If every population fails, it stops and names each with its reason.

A legacy Illumina annotation works with `run --finalreport`, and `linkdatagen annot convert-legacy` converts it to version 2. The Affymetrix and universal legacy layouts are read, but `run` does not accept them, and the command says so. An empty annotation is an error. The command does not apply the population choice, the MAF options and `--regions` filters of `run`, because they need the options of a run.

::: linkdatagen check annot
