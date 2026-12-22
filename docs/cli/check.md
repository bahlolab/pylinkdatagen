# linkdatagen check

These commands read one input file with the same reader that `linkdatagen run` uses, and print a short summary or the first error. They write no output files. Use them to find a problem in a pedigree, an annotation or a set of genotype files before a long run.

::: linkdatagen check

## linkdatagen check ped

::: linkdatagen check ped

The command reads the pedigree and applies the checks of the run: six columns on every line, valid parents, no repeated individual and no loop. It prints the number of individuals, families and founders, and the counts of sex and affection codes.

## linkdatagen check annot

::: linkdatagen check annot

The command detects the format of the annotation and reads it without filters. It prints the format, the number of markers, the chromosomes and, for a version-2 annotation, the build and the populations. It also says whether the markers have REF and ALT alleles, which makes the annotation usable with `--vcf`, or only an array annotation for `--finalreport`.

## linkdatagen check geno

::: linkdatagen check geno

With `--vcf`, the command opens each file, lists its sample names, and says whether an index is found beside it. For a file that is not a stream, it also prints the first record. With `--finalreport`, it finds the files as `run` does and lists the samples in each. It does not read every record, so a problem deep in a file shows only in a run.
