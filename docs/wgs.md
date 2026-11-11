# Linkage from whole-genome sequencing

This page describes how to prepare whole-genome sequencing (WGS) calls for `linkdatagen run` on GRCh38. The command needs a genotype for every family member at every annotation site, including sites where the whole family matches the reference. Most of the work is making sure those reference calls are present in the VCFs, so that a missing record means "not called" rather than "not variant".

## What you need

- A pedigree file with six columns (family ID, individual ID, father, mother, sex, affection status). Sex must be filled in for X-linked analysis, because males are expected to be hemizygous on X.
- One or more VCF, BCF or gVCF files aligned to GRCh38. Chromosome names with or without the `chr` prefix both work.
- A version-2 GRCh38 annotation, such as the 1000 Genomes 30x panel with the deCODE 2019 map built by `linkdatagen annot build`. Build it with `--panel-vcf` so that sites sharing a position with, or lying inside, another panel variant are left out; calls at such sites are less reliable.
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

### Joint-called VCFs

A cohort pipeline's joint-called VCF usually contains only sites where at least one sample carries a variant. The best fix is to re-genotype at the panel sites, which needs no assumptions. Cohort pipelines normally keep the per-sample gVCFs or a GenomicsDB workspace, so the family can be genotyped at every annotation site with GATK:

```sh
zcat grch38_1kg30x_decode2019.tsv.gz | grep -v '^#' \
  | awk -v OFS='\t' '{print "chr"$1, $2 - 1, $2}' > panel_sites.bed
gatk GenotypeGVCFs -R GRCh38.fa -V gendb://family_db \
  -L panel_sites.bed --include-non-variant-sites -O family_sites.vcf.gz
```

With several million intervals GATK can be slow to start. Running over whole chromosomes with `--include-non-variant-sites` also works: `linkdatagen run` picks out the panel sites itself.

#### `--absent-as-ref`, when re-genotyping is not possible

If only a variant-only VCF is available, annotation sites without a record are missing for everyone, and `linkdatagen run` drops markers that no one was called at. The markers that remain are then only those where some family member carries the ALT allele. Marker selection and the linkage programs use population allele frequencies, so this selection makes the family's alleles look rarer than they are, which can inflate allele sharing and LOD scores. Losing markers is the smaller problem.

`--absent-as-ref` calls absent sites homozygous reference instead. Whether that is right depends on why a site is absent: either every sample in the joint call matches the reference, or the site had no usable coverage or was removed by the pipeline's variant filtering. Which explanation is likely depends on how many samples were called together. Treating the samples as unrelated, the chance that a site with ALT frequency *p* is absent because all *n* samples are homozygous reference is about (1 − <i>p</i>)<sup>2<i>n</i></sup>:

| Samples in the joint call | *p* = 0.05 | *p* = 0.2 | *p* = 0.5 |
|---|---|---|---|
| 5 (one family) | 0.60 | 0.11 | 0.001 |
| 50 | 0.006 | < 10⁻⁹ | < 10⁻³⁰ |
| 500 | < 10⁻²² | < 10⁻⁹⁶ | < 10⁻³⁰⁰ |

Relatives share alleles, so the true values for a family are somewhat higher. In a VCF called for one family, most absent sites really are homozygous reference and `--absent-as-ref` is mostly right. In a cohort VCF of more than a few dozen samples, almost every absent panel site is a coverage gap or a filtered record, and the option fills in reference calls that were never observed. Do not use it there; re-genotype instead.

Use `--absent-as-ref` only for a variant-only VCF joint-called for the family alone or a few families, never with gVCFs (a gap between gVCF records is a region without usable coverage). Absent sites are filled only between the first and last record a file has on each chromosome, and only for that file's samples. After the run, compare `vcf.imputed_ref` in `run.json` with the number of sites times the number of samples: a large share of imputed calls means the result rests heavily on the assumption. Mendel checks catch some wrong reference calls, but not those consistent with the rest of the family.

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

A sample that carries a deletion spanning an annotation site has at most one copy of the site, so it is set missing there, whatever the site's own record or `--absent-as-ref` would have said. The reader works this out for each ALT allele of a record upstream: a sequence allele removes the REF bases it does not share with REF at either end (so an insertion removes nothing), and a symbolic `<DEL>` or `<CN0>` removes the bases up to `INFO/END`, or up to POS plus `|SVLEN|` when END is absent. Only samples carrying an allele that removes the site are set missing, and only when their call at the deletion record passes `--min-dp` and `--min-gq`. Records that fail FILTER are not used for this unless `--keep-filtered` is given. Copy-number calls given only as `FORMAT/CN` are not read. Non-carriers keep their calls. GATK's `*` allele at the site itself already sets carriers missing; this check covers callers and joint VCFs that do not write it.

## Checking a run

`run.json` in the output directory records what happened while reading the VCFs. The fields worth checking first are:

- `vcf.ref_mismatch`: records whose REF base differs from the annotation. More than a handful usually means the VCFs are on a different reference build from the annotation.
- `vcf.failed_filter` and `vcf.failed_calls`: records at annotation sites removed by FILTER, and calls removed by the depth and quality thresholds.
- `vcf.imputed_ref`: calls filled in by `--absent-as-ref`.
- `vcf.deletion_records` and `vcf.deleted_calls`: records with an allele that removes an annotation site, and the carrier calls set missing because of them. A call already set missing for carrying another allele at the site (`vcf.other_allele_calls`) is counted only once, under whichever record was read first.
- `vcf.uncovered_chromosomes`: annotation chromosomes no VCF has records on.
- `markers.called`, `markers.after_mendel` and `markers.selected`: markers left after reading, after the Mendel checks and after thinning to one marker per bin.

The sex check and Mendel tables follow the Perl LINKDATAGEN layout. A large number of Mendel errors concentrated in one individual is more often a pedigree or sample swap than poor calling, so check the sample mapping before lowering thresholds. Markers in the X pseudoautosomal regions are dropped (see [Differences from the Perl](divergences.md)).
