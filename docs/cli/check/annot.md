# linkdatagen check annot

The command detects the format of the annotation and reads it without filters. It prints the format, the number of markers, the chromosomes, any markers without a chromosome and, for a version-2 annotation, the build and the populations.

For a version-2 annotation it applies the checks that `run` applies. If the markers have REF and ALT, the annotation is for `--vcf`, every marker must have both alleles and no marker ID may repeat. If no marker has them, it is an array annotation for `--finalreport`. A mix of the two is an error.

The legacy layouts (Affymetrix, Illumina and universal) are read, but `run` does not accept them. The command says so. Only a legacy Illumina annotation can be converted, with `linkdatagen annot convert-legacy`. An empty annotation is an error. The command does not apply the population filters of `run`.

::: linkdatagen check annot
