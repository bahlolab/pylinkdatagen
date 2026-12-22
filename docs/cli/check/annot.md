# linkdatagen check annot

The command detects the format of the annotation and reads it without filters. It prints the format, the number of markers, the chromosomes, any markers without a chromosome and, for a version-2 annotation, the build and the populations. A file that cannot be parsed is reported as an error.

For a version-2 annotation it applies the checks of `run` that need no pedigree or population choice.

- If the markers have REF alleles, the annotation is for `--vcf`. Every marker must have a REF allele, no marker ID may repeat, some marker must be on chromosomes 1 to 22 or X, and the genetic map must not decrease along a chromosome (checked for each population). A marker with no ALT allele is not an error, and the command notes how many there are.
- If no marker has REF or ALT, it is an array annotation for `--finalreport`. It must have population frequencies, its aliases must be unambiguous and no marker may be on the bottom strand.
- A mix of markers with and without REF is an error.

A legacy Illumina annotation works with `run --finalreport`, and `linkdatagen annot convert-legacy` converts it to version 2. The Affymetrix and universal legacy layouts are read, but `run` does not accept them, and the command says so. An empty annotation is an error. The command does not apply the population, frequency and `--regions` filters of `run`, because they need the options of a run.

::: linkdatagen check annot
