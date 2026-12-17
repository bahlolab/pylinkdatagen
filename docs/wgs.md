# Linkage from whole-genome sequencing

This page describes how to prepare whole-genome sequencing (WGS) calls for `linkdatagen run`. The examples use GRCh38. For GRCh37, use the GRCh37 annotation (see [Building the annotations](annotations.md)).

## What you need

- A pedigree file in the [PED format](https://gatk.broadinstitute.org/hc/en-us/articles/360035531972-PED-Pedigree-format), with six columns: family ID, individual ID, father, mother, sex and affection status. If you want to analyse X, give the sex of everyone.
- One or more VCF, BCF or gVCF files on GRCh38 or GRCh37. Chromosome names can have the `chr` prefix or not.
- An annotation on the same build as the calls. Download one from the [releases page](https://github.com/bahlolab/pylinkdatagen/releases), or build your own with [`linkdatagen annot build`](cli/annot/build.md).
- A population for the allele frequencies (`--pop`).

### Choosing the population

The `##populations` line in the annotation header lists the populations. Use the 1000 Genomes population closest to the ancestry of the family. If no single population fits, use a continental group: `EUR`, `AFR`, `AMR`, `EAS` or `SAS`. An ancestry outside these groups can fit poorly.

If the frequencies are too low for the family, LOD scores increase and can show false peaks. The risk is highest in consanguineous families with untyped founders. The run compares your choice with the genotypes and warns if another population fits clearly better (see [Population fit](#population-fit)).

## Known limitation: the X pseudoautosomal regions are dropped

`linkdatagen run` drops every marker in the two X pseudoautosomal regions (PARs), and no option keeps them. MINX treats every X marker as X-linked, so it cannot analyse these regions correctly. The field `markers.pseudoautosomal_dropped` in `run.json` gives the number of dropped markers.

## Getting calls at every panel site

The run needs a call at every annotation site, including the sites where the family matches the reference. There are three ways to get such calls. We tested them with GATK HaplotypeCaller, DRAGEN and DeepVariant.

### Per-sample gVCFs (preferred)

A gVCF covers every position, with variant calls and with reference blocks (ranges that match the reference). The documentation of your caller explains how to write one. Give each file with `--vcf`:

```sh
linkdatagen run \
  --ped family.ped \
  --vcf father.g.vcf.gz --vcf mother.g.vcf.gz --vcf child1.g.vcf.gz \
  --annot grch38_1kg30x_decode2019.tsv.gz --pop EUR \
  --out run_family
```

A reference block gives a homozygous reference call at every annotation site that it covers, if it passes the [call filters](#call-filters). The depth of a block is `FORMAT/DP`, or `FORMAT/MIN_DP` if the block has no `DP`, as in DeepVariant.

These rules apply to the files:

- Every file must hold at least one sample from the pedigree.
- The genotype of a sample at a site must come from one file. You can split the calls by chromosome or by region, if every file holds every sample.
- If you give a file twice, the run reads it once and prints a warning.

To make the reading faster, index the files with `bcftools index` or `tabix`.

#### Making large gVCFs faster to read

Before the run, cut each gVCF down to the records that overlap an annotation site. `--targets-overlap record` keeps the reference blocks and deletions that span a site, so the calls do not change.

```sh
zcat grch38_1kg30x_decode2019.tsv.gz | grep -v '^#' \
  | awk -v OFS='\t' '{print "chr"$1, $2}' | bgzip > panel_pos.tsv.gz
tabix -s1 -b2 -e2 panel_pos.tsv.gz
bcftools view -T panel_pos.tsv.gz --targets-overlap record \
  -Oz -o child1.sites.g.vcf.gz child1.g.vcf.gz
bcftools index -t child1.sites.g.vcf.gz
```

We measured this on a DeepVariant gVCF, on a node with 4 CPUs:

| | Full gVCF | After the cut |
| --- | ---: | ---: |
| Records | 90 million | 8 million |
| Time to read | 22 minutes | 10.5 minutes |

The cut takes 1 minute. It does not reduce the memory, which depends on the number of annotation sites. A run on a trio needed 46 GB and took 65 minutes. HaplotypeCaller gVCFs have about four times as many records and take about three times as long to read.

### Calling at the panel sites

If you have only BAM or CRAM files, we recommend that you make gVCFs with DeepVariant or GATK HaplotypeCaller. You can also call genotypes only at the annotation sites, with bcftools. First, write the sites from the annotation. If your alignments have no `chr` prefix, remove `"chr"` from the command.

```sh
zcat grch38_1kg30x_decode2019.tsv.gz | grep -v '^#' \
  | awk -v OFS='\t' '{print "chr"$1, $2, $5","$6}' \
  | bgzip > panel_sites.tsv.gz
tabix -s1 -b2 -e2 panel_sites.tsv.gz
```

Then call all family members together at those sites, and keep the depth and genotype quality fields:

```sh
bcftools mpileup -f GRCh38.fa -T panel_sites.tsv.gz -a FORMAT/AD,FORMAT/DP -Ou \
    father.cram mother.cram child1.cram \
  | bcftools call -m -C alleles -T panel_sites.tsv.gz -a GQ \
      --ploidy GRCh38 -S sexes.txt -Oz -o family_sites.vcf.gz
bcftools index family_sites.vcf.gz
```

`sexes.txt` has one line per sample, with the sample name and `M` or `F`. It makes bcftools call males as haploid on X. Do not give `-v` to `bcftools call`, because it removes the homozygous reference sites.

### Joint-called VCFs

A joint-called VCF usually holds only the sites where at least one sample has a variant. The best solution is to genotype the family again at every annotation site. If you have the per-sample gVCFs or the GenomicsDB workspace, you can do this with GATK:

```sh
zcat grch38_1kg30x_decode2019.tsv.gz | grep -v '^#' \
  | awk -v OFS='\t' '{print "chr"$1, $2 - 1, $2}' > panel_sites.bed
gatk GenotypeGVCFs -R GRCh38.fa -V gendb://family_db \
  -L panel_sites.bed --include-non-variant-sites -O family_sites.vcf.gz
```

You can also run GATK over whole chromosomes with `--include-non-variant-sites`.

#### `--absent-as-ref`, when re-genotyping is not possible

In a variant-only VCF, a site without a record is missing for everyone, so the run drops it. The sites that remain are those where a family member carries the ALT allele. This selection makes the alleles of the family look rarer than they are, and can increase LOD scores.

`--absent-as-ref` calls an absent site homozygous reference instead. This is correct only if every sample matches the reference there. The site can also be absent because it had no coverage, or because the pipeline filtered it out. The table gives the chance that a site with ALT frequency *p* is absent because all samples match the reference:

| Samples in the joint call | *p* = 0.05 | *p* = 0.2 | *p* = 0.5 |
|---|---|---|---|
| 5 (one family) | 0.60 | 0.11 | 0.001 |
| 50 | 0.006 | < 10⁻⁹ | < 10⁻³⁰ |
| 500 | < 10⁻²² | < 10⁻⁹⁶ | < 10⁻³⁰⁰ |

Use this option only if the VCF was called for one family or a few families. In a larger cohort, most absent sites are gaps in coverage, and the option fills in wrong genotypes. Genotype the family again instead.

The run fills a site for a sample only with evidence of coverage:

- With a `--callable` BED file, the run fills the sites inside its intervals. Give `--callable SAMPLE=path.bed` for each sample, or `--callable path.bed` for all samples.
- Without a BED file, the run fills the sites within `--absent-window` bp (10 kb by default) of a usable call for that sample.

To make a BED file from each alignment file, use `mosdepth`. This command uses a minimum depth of 10, as `--min-dp` does by default:

```sh
MOSDEPTH_Q0=LOW MOSDEPTH_Q1=CALLABLE \
  mosdepth --no-per-base --quantize 0:10: --fasta GRCh38.fa child1 child1.cram
zcat child1.quantized.bed.gz | awk '$4 == "CALLABLE"' | gzip > child1.callable.bed.gz
```

After the run, look at `vcf.imputed_ref_per_sample` in `run.json`, which gives the number of filled sites for each sample.

## Matching pedigree individuals to VCF samples

The run matches each individual ID (IID) in the pedigree to a sample name in the VCF files. To list the sample names, run `bcftools query -l file.vcf.gz`. Individuals without a sample stay in the pedigree as untyped.

If the names differ, write a `--sample-names` file with one line per individual, as `IID name` or `FID IID name`:

```text
FAM1 1 DNA-2024-0153
FAM1 2 DNA-2024-0154
FAM1 3 DNA-2024-0201
```

A line with a family ID (FID) applies only to that family. If two individuals match the same sample, or if no individual matches, the run stops.

A spelling mistake in a name makes the individual untyped. The run therefore warns about these cases before it reads the calls:

- An individual has no VCF sample.
- A VCF sample is not in the pedigree.
- A family has fewer than two typed members, or no typed affected member.

Affection status must be 0 (unknown), 1 (unaffected) or 2 (affected). PLINK writes -9 for unknown, so change it to 0.

### Streamed input

You can give a stream to `--vcf`, such as `--vcf <(bcftools view -T panel.bed file.bcf)`. Give each stream only once.

!!! warning "The run cannot detect a stream that stops early"
    If `bcftools` fails during the run, the run finishes with the records that it received and shows no error. For important data, write the filtered file first and give that file to `--vcf`.

## Call filters

The run uses a call if its depth is at least 10 (`--min-dp`), its `FORMAT/GQ` is at least 20 (`--min-gq`), and the FILTER of the record is `PASS` or `RefCall`. A call that fails is missing for that sample only. To use records that fail FILTER, give `--keep-filtered`.

If a sample carries a deletion that covers an annotation site, the run sets its genotype there to missing, because at most one copy of the site is left. The deletion call must pass the same filters. Other samples keep their calls. The run does not read copy-number calls that have only `FORMAT/CN`.

## Checking a run

The run writes a record of what it did to `run.json`. [Outputs of `linkdatagen run`](outputs.md) defines every field. If a check fails, read [Troubleshooting](troubleshooting.md). For WGS data, look at these fields first:

- `sample_matching.unmatched_individuals` and `sample_matching.unused_vcf_samples`: names that did not match.
- `vcf.ref_mismatch`: records whose REF base differs from the annotation. Many of them mean that the VCF is on another build.
- `vcf.unknown_build_files`: files whose build the run cannot find from the contig lengths. Make sure yourself that the build is correct.
- `vcf.uncovered_chromosomes`: chromosomes without records in any file.
- `vcf.failed_filter` and `vcf.failed_calls`: records and calls that the filters removed.
- `markers`: the number of markers left after each step.
- `relatedness.flagged` and `sex`: the results of the checks below.

If one individual has many Mendel errors, the cause is more often a wrong pedigree or a sample swap than poor calls. Look at the sample names before you change the filters.

### Relatedness check

The Mendel check finds a problem only in a child with a genotyped parent. The relatedness check compares every pair of genotyped individuals with the pedigree. It finds sample swaps, duplicate samples, non-paternity, and half-siblings entered as full siblings. One such error can hide the true locus, so look at every flagged pair before you run MERLIN.

The check compares two values of the kinship coefficient. The expected value comes from the pedigree and includes consanguinity. The observed value is the KING-robust estimate (Manichaikul et al., 2010), which does not use allele frequencies, so a wrong population does not affect it. The check also uses IBS0, the share of markers where the two individuals are homozygous for different alleles. IBS0 is close to 0 for a parent and child, but not for full siblings.

[`--relatedness-check`](cli/run.md#relatedness-check) decides what happens to a flagged pair. [`relatedness.txt`](outputs.md#relatednesstxt) describes the table and the limits for a flag.

### Population fit

`populationFit.txt` lists the populations in the annotation, with the best fit first. It uses the typed founders. If a family has no typed founder, it uses the first typed individual.

The most useful column is `gap`, which shows how much worse a population fits than the best one. It is about twice the F<sub>ST</sub> (a measure of genetic distance) between the family and the population. Typical values are 0.01 between neighbouring populations, 0.02 to 0.04 between European and Middle Eastern ancestry, and 0.2 between continents. Compare the values within one run only. [`populationFit.txt`](outputs.md#populationfittxt) describes the other columns.

The fit needs calls where the family matches the reference, so a variant-only VCF gives an unreliable result.

### Absolute sex check

The check divides the share of heterozygous calls on X by the share on the autosomes. A male has one X, so the ratio is close to 0. For a female, it is usually between 0.6 and 1.

| Ratio | Inferred sex |
| --- | --- |
| Below 0.2 | Male |
| 0.2 to 0.4 | Ambiguous |
| Above 0.4 | Female |

An ambiguous ratio can mean a contaminated sample or an unusual number of sex chromosomes. If an individual has fewer than 500 calls on X or 1,000 on the autosomes, the run does not infer the sex.
