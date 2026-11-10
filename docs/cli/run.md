# linkdatagen run

This command reads a pedigree, one or more VCF, BCF or gVCF files and a version-2 annotation, then runs the sex check, the Mendel checks, marker selection and the MERLIN and PLINK writers.

::: linkdatagen run

## Matching individuals to VCF samples

An individual is genotyped when its IID is a sample name in any of the VCF files. When names differ, `--sample-names` maps them, one individual per line, as `IID name` or `FID IID name`. A line with a family ID applies only to that family, so two families that both use IID `1` can point at different samples. Two pedigree rows that resolve to the same VCF sample stop the run.

## Which calls are used

Each annotation site is genotyped from records at its position whose REF base matches the annotation. A sample's call is the number of copies of the site's ALT allele; a sample carrying any other allele at that position is missing. Records that cannot speak for a site leave it missing: a REF base that differs from the annotation (often a sign of a different reference build), and a multi-base REF (an indel starting at the site).

gVCF reference blocks give homozygous reference calls at every annotation site they cover. Haploid calls, as callers write for male X outside the pseudoautosomal regions, count as homozygous, whether a record mixes haploid and diploid samples or holds a single male. Calls with more than two alleles are missing.

## `--absent-as-ref`

A joint-called VCF usually omits sites where every sample matches the reference. `--absent-as-ref` calls such sites homozygous reference, but only between the first and last record each file has on a chromosome, and only for the samples in that file. A chromosome a file has no records on is left missing, and the run warns about chromosomes no file covers. Prefer gVCFs, or calling at the annotation sites, where possible. [Linkage from WGS](../wgs.md#joint-called-vcfs) explains when filling is safe; it is not for cohort VCFs.

## Pseudoautosomal regions

Markers in the X pseudoautosomal regions are dropped for now. The regions are found from the annotation's `##build` line, which may be GRCh37 or GRCh38 or a common alias such as `hg19`, `hg38` or `GRCh38.p14`. A run with X markers on any other build stops rather than keeping the pseudoautosomal markers.

See [Linkage from WGS](../wgs.md) for how to prepare sequencing calls for this command.
