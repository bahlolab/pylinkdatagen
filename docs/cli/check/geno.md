# linkdatagen check geno

With `--vcf`, the command opens each file and lists its sample names. For a file that is not a stream, it reads the first record and, if an index is beside the file, checks that the index returns that record and warns if the index is older than the file, as `run` does. It does not read the other records, so a problem deeper in a file shows only in a run.

With `--finalreport`, it finds the files as `run` does and reads each one with the reader of `run`, but keeps the calls of the first sample only, so the memory stays small. The repeated-SNP test therefore applies to the first sample. A file with no data rows, or with several samples and no `Sample ID` column, is an error. It lists the samples in each file.

The command does not match samples to a pedigree or to an annotation.

::: linkdatagen check geno
