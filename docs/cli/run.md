# linkdatagen run

This command reads a pedigree, an annotation and genotype calls. The calls are VCF, BCF or gVCF files (`--vcf`), or Illumina FinalReports (`--finalreport`). It checks sex, relatedness and Mendelian consistency, selects markers, and writes MERLIN and PLINK files.

::: linkdatagen run

## Matching individuals to VCF samples

The run matches each individual ID (IID) in the pedigree to a sample name in the VCF files. If the names differ, give a `--sample-names` file with one line per individual, as `IID name` or `FID IID name`. A line with a family ID (FID) applies only to that family, so two families can both use the IID `1`. If two individuals match the same VCF sample, the run stops.

## Which calls are used

At each annotation site, the run uses the VCF records with the same position and the same REF base. It treats the records as follows:

- The genotype is the number of copies of the site's ALT allele.
- If a sample carries another allele at the site, its genotype is missing.
- If the REF base differs from the annotation, the run ignores the record. Many such records are a sign of a different genome build.
- If the REF allele has more than one base (an indel), the run ignores the record.
- A gVCF reference block gives a homozygous reference call at every annotation site that it covers.
- A haploid call, as for a male on X, counts as homozygous.
- A call with more than two alleles is missing.

## `--absent-as-ref`

A joint-called VCF usually omits the sites where every sample matches the reference. With `--absent-as-ref`, the run calls such a site homozygous reference for a sample, but only with evidence that the sample had coverage there. The evidence is one of these:

- If the sample has a `--callable` BED file, the site is inside one of its intervals.
- If it has no BED file, the site is within `--absent-window` bp of a usable call for that sample.

The run does not fill a chromosome that has no records in the file. Do not use this option on a cohort VCF, where most absent sites are gaps in coverage. The run warns about files with more than 100 samples. If you can, use gVCFs or call at the annotation sites. [Linkage from WGS](../wgs.md#joint-called-vcfs) explains when the option is safe and how to make a BED file.

## Relatedness check

The run compares the observed relatedness of every pair of genotyped individuals with the pedigree, and writes each pair to `relatedness.txt`. If a pair does not agree with the pedigree, `--relatedness-check` decides what happens:

- `warn` (the default) prints a warning.
- `fail` writes the table and then stops the run.
- `off` skips the check.

Between families, the run flags only duplicate samples. It lists other relatives and gives one warning for them. [Linkage from WGS](../wgs.md#relatedness-check) describes the estimates, and [`relatedness.txt`](../outputs.md#relatednesstxt) describes the table and the thresholds.

## Pseudoautosomal regions

The run drops the markers in the X pseudoautosomal regions. It finds the regions from the `##build` line of the annotation, which is GRCh37, GRCh38 or an alias such as `hg19` or `hg38`. If the annotation has X markers on another build, the run stops.

See [Linkage from WGS](../wgs.md) for how to prepare sequencing calls for this command.
