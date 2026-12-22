# linkdatagen check annot

Without `--pop`, the command reads the file and describes it. It prints the format, the number of markers, the chromosomes, the build, the populations and what the annotation is for: an array annotation for `--finalreport`, or REF alleles for `--vcf` (when any marker has a REF allele). If only some markers have REF, it notes how many have none, because a run drops some rows before it checks them. A legacy Illumina annotation works with `run --finalreport`, and `linkdatagen annot convert-legacy` converts it to version 2. The Affymetrix and universal legacy layouts are read, but `run` does not accept them. The command stops on a file that cannot be parsed and on an empty annotation. It prints "annotation is readable", because the checks of a run depend on the population.

With `--pop POP`, the command does the steps of `run` for that population, in the order of `run`, with its functions and default options, and prints "annotation is valid for run with --pop POP" and the number of markers that a run can use. The steps are:

1. Read the annotation as a run does. For an array annotation this is the reader of `run --finalreport`, with its filters and checks.
2. Check the population, keep the markers on chromosomes 1 to 22 and X that have a `POP` frequency, and stop if none are left.
3. Drop the markers in the X pseudoautosomal regions of the build. The annotation must name a known build if it has X markers.
4. For a `--vcf` annotation, stop on a repeated marker ID or a marker with no REF allele among the markers that are left.
5. Stop if the genetic map has a missing value or decreases along a chromosome.

Rows that a run drops before these checks, such as chromosome Y or MT, do not stop the command, and the count leaves out the pseudoautosomal markers. The command notes how many array markers have a first allele that is not A. A run stops on such a marker only if a FinalReport holds it. The command does not apply `--regions`, the MAF options or the checks that need a pedigree or genotypes.

::: linkdatagen check annot
