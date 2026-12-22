# linkdatagen check geno

With `--vcf`, the command opens each file, lists its sample names, and says whether an index is found beside it. For a file that is not a stream, it also prints the first record. With `--finalreport`, it finds the files as `run` does and lists the samples in each. It does not read every record, so a problem deep in a file shows only in a run.

::: linkdatagen check geno
