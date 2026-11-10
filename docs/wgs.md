# Linkage from whole-genome sequencing

This page describes how to prepare whole-genome sequencing (WGS) calls for `linkdatagen run` on GRCh38. The command needs a genotype for every family member at every annotation site, including sites where the whole family matches the reference. Most of the work is making sure those reference calls are present in the VCFs, so that a missing record means "not called" rather than "not variant".

## What you need

- A pedigree file with six columns (family ID, individual ID, father, mother, sex, affection status). Sex must be filled in for X-linked analysis, because males are expected to be hemizygous on X.
- One or more VCF, BCF or gVCF files aligned to GRCh38. Chromosome names with or without the `chr` prefix both work.
- A version-2 GRCh38 annotation, such as the 1000 Genomes 30x panel with the deCODE 2019 map built by `linkdatagen annot build`.
- A population for the allele frequencies, chosen from the annotation's `##populations` header line. Use the 1000 Genomes population closest to the family's ancestry, or the continental group (`EUR`, `AFR`, `AMR`, `EAS`, `SAS`) when no single population fits.

## Getting calls at every panel site

There are three ways to produce VCFs the command can use. They are listed from most to least reliable.

### Per-sample gVCFs (preferred)

A gVCF has records for every position, as variant calls or as reference blocks, so a site with no record really was not called. GATK HaplotypeCaller with `-ERC GVCF`, DeepVariant with `--output_gvcf` and DRAGEN all write suitable files. Give each file with its own `--vcf` option:

```sh
linkdatagen run \
  --ped family.ped \
  --vcf father.g.vcf.gz --vcf mother.g.vcf.gz --vcf child1.g.vcf.gz \
  --annot grch38_1kg30x_decode2019.tsv.gz --pop EUR \
  --out run_family
```

Reference blocks give homozygous reference calls at every annotation site they cover. A block's call is used only if the block passes the depth and quality thresholds below, using the block's own `FORMAT/DP` and `FORMAT/GQ`. DeepVariant's `RefCall` filter value is accepted as a valid reference call.

Index the files with `bcftools index` or `tabix`. With an index, only the annotation's chromosomes are read; without one, the whole file is scanned.

### Calling at the panel sites

If gVCFs are not available but the BAM or CRAM files are, call genotypes only at the annotation sites and write every site, not only variant ones. With bcftools, first write the sites from the annotation (adding the `chr` prefix when the alignments use it):

```sh
zcat grch38_1kg30x_decode2019.tsv.gz | grep -v '^#' \
  | awk -v OFS='\t' '{print "chr"$1, $2, $5","$6}' \
  | bgzip > panel_sites.tsv.gz
tabix -s1 -b2 -e2 panel_sites.tsv.gz
```

Then call all family members together at those sites, keeping the depth and genotype quality fields:

```sh
bcftools mpileup -f GRCh38.fa -T panel_sites.tsv.gz -a FORMAT/AD,FORMAT/DP -Ou \
    father.cram mother.cram child1.cram \
  | bcftools call -m -C alleles -T panel_sites.tsv.gz -a GQ \
      --ploidy GRCh38 -S sexes.txt -Oz -o family_sites.vcf.gz
bcftools index family_sites.vcf.gz
```

`sexes.txt` has one line per sample, the sample name and `M` or `F`, so that males are called haploid on X outside the pseudoautosomal regions. Do not pass `-v` to `bcftools call`: it would drop the homozygous reference sites this approach exists to keep. GATK users can get the same result by running GenotypeGVCFs with `--include-non-variant-sites` on a combined gVCF.

### Joint-called variant-only VCFs, with `--absent-as-ref`

A joint-called VCF from a cohort pipeline usually contains only sites where at least one sample carries a variant. Without further information, every other annotation site is missing, which removes most markers. `--absent-as-ref` calls those absent sites homozygous reference instead.

This is an assumption, not an observation: a site with no coverage is called reference just like a site where everyone matches the reference. Use it only when all of the following hold:

- the VCF was joint-called, so a site appears when any sample in it carries a variant;
- every family member given in that file was part of the joint call;
- the file is a variant-only VCF, not a gVCF.

Do not combine `--absent-as-ref` with gVCFs. In a gVCF, a gap between records is a region without usable coverage, and the option would turn it into reference calls. Absent sites are filled only between the first and last record a file has on each chromosome, and only for that file's samples; the run warns about chromosomes no file has records on. Mendel checks catch some of the errors this assumption introduces, but a wrong reference call that is consistent with the rest of the family goes undetected.

## Matching pedigree individuals to VCF samples

An individual is genotyped when its individual ID (IID) is a sample name in one of the VCFs. List the sample names with `bcftools query -l file.vcf.gz` and compare them with the pedigree. Individuals without a matching sample, such as founders with no DNA, are kept in the pedigree as untyped.

When the names differ, write a `--sample-names` file with one individual per line, either as `IID name` or as `FID IID name`:

```text
FAM1 1 DNA-2024-0153
FAM1 2 DNA-2024-0154
FAM1 3 DNA-2024-0201
```

A line with a family ID applies only to that family, which is needed when several families reuse the same IIDs. The run stops if two pedigree individuals resolve to the same VCF sample, or if no individual matches any sample. Each `--vcf` file must contain at least one of the pedigree's samples.

## Call filters

By default, a sample's call is used when its `FORMAT/DP` is at least 10 and its `FORMAT/GQ` at least 20, and the record's FILTER is `PASS` (or `RefCall`). A call that fails is missing for that sample only. Change the thresholds with `--min-dp` and `--min-gq`, or use records that fail FILTER with `--keep-filtered`. A threshold on a field the file's header does not declare is skipped for that file. The defaults suit 30x WGS; lower `--min-dp` for low-coverage data rather than turning the filters off.

## Checking a run

`run.json` in the output directory records what happened while reading the VCFs. The fields worth checking first are:

- `vcf.ref_mismatch`: records whose REF base differs from the annotation. More than a handful usually means the VCFs are on a different reference build from the annotation.
- `vcf.failed_filter` and `vcf.failed_calls`: records and calls removed by FILTER and by the depth and quality thresholds.
- `vcf.imputed_ref`: calls filled in by `--absent-as-ref`.
- `vcf.uncovered_chromosomes`: annotation chromosomes no VCF has records on.
- `markers.called`, `markers.after_mendel` and `markers.selected`: markers left after reading, after the Mendel checks and after thinning to one marker per bin.

The sex check and Mendel tables follow the Perl LINKDATAGEN layout. A large number of Mendel errors concentrated in one individual is more often a pedigree or sample swap than poor calling, so check the sample mapping before lowering thresholds. Markers in the X pseudoautosomal regions are dropped (see [Differences from the Perl](divergences.md)).
