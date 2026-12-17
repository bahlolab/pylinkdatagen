# Linkage from whole-genome sequencing

This page describes how to prepare whole-genome sequencing (WGS) calls for `linkdatagen run`. The examples use the GRCh38 genome build, see [annotations](annotations.md) if you would like to use a different genome build.


## What you need

In order to run `linkdatagen run` on WGS data, the following inputs are required:


- A pedigree file in the [PED format](https://gatk.broadinstitute.org/hc/en-us/articles/360035531972-PED-Pedigree-format) with six columns (family ID, individual ID, father, mother, sex, affection status). Sex must be filled and non-missing in for X-linked analysis.
- One or more VCF, BCF or gVCF files aligned to GRCh38 or GRCh37. Chromosome names with or without the `chr` prefix both work.
- A version-2 annotation on the same build as the variant calls. You can use either the provided annotations available for the version of linkdatagen, on the [releases page](https://github.com/bahlolab/pylinkdatagen/releases). It is also possible to build your own via `linkdatagen annot build` (see also [annotations](annotations.md)).

- A population for the allele frequencies, chosen from the annotation's `##populations` header line. Use the 1000 Genomes population closest to the family's ancestry, or the continental group (`EUR`, `AFR`, `AMR`, `EAS`, `SAS`) when no single population fits. The run checks the choice against the family's founders and warns when another population fits clearly better (see `populationFit.txt` under [Checking a run](#checking-a-run)); the check needs calls where the family matches the reference, from gVCFs, all-sites VCFs or `--absent-as-ref`. Populations that are outside of these ancestries may fit poorly. Frequencies that are too low for the family inflate LOD scores and can produce false peaks, most of all in consanguineous families with untyped founders.

## Known limitation: the X pseudoautosomal regions are dropped

`linkdatagen run` drops every annotation marker inside the two X pseudoautosomal regions (PARs) before it reads genotypes, and dropped marker counts are logged in the field `markers.pseudoautosomal_dropped` in `run.json`.

MINX treats every X marker as X-linked, so it could not analyse PAR markers correctly even if they were kept. linkdatagen cannot analyse the PARs yet, and no option keeps these markers. The run drops these markers because the original Perl program counts heterozygous male genotypes there as errors (entry 17 in [Differences from the Perl](divergences.md)).

## Getting calls at every panel site

There are three ways to produce VCFs the command can use. We have tested these pathways in three callers GATK HaplotypeCaller, DRAGEN and DeepVariant.

### Per-sample gVCFs (preferred)

A gVCF has records for every position, as variant calls or as reference blocks, see the aforementioned callers' documentation for details on emitting gVCFs.
In linkadatagen you specify them with the `--vcf` option:

```sh
linkdatagen run \
  --ped family.ped \
  --vcf father.g.vcf.gz --vcf mother.g.vcf.gz --vcf child1.g.vcf.gz \
  --annot grch38_1kg30x_decode2019.tsv.gz --pop EUR \
  --out run_family
```

Reference blocks give homozygous reference calls at every annotation site they cover. A block's call is used only if the block passes the depth and quality thresholds below, using the block's own `FORMAT/GQ` and depth. The depth is the block's `FORMAT/DP` when it has one. DeepVariant blocks carry `FORMAT/MIN_DP` and no `DP`, so for them the depth is `MIN_DP`, the lowest depth across the block. GATK HaplotypeCaller blocks contain both tags but `DP` is used by default. DeepVariant's `RefCall` filter value is accepted as a valid reference call.

Each  sample's genotype at an annotation site must come from one file. Files that hold different chromosomes, or different blocks of one chromosome (as scattered cohort pipelines write them), each with every sample, are merged as if they were one file.

Every file must hold at least one pedigree sample: a file with none is an error. A file given twice, including through a symbolic link or another path to it, is read once, with a warning, and the repeat is listed under `duplicate_vcfs` in `run.json`.

Index the files with `bcftools index` or `tabix` to speed up file reading.

The reading time depends on the number of records. On a node with 4 CPUs, a genome-wide DeepVariant gVCF of 90 million records took 22 minutes to read. A full run on a trio of such gVCFs took 65 minutes and needed 46 GB of memory. HaplotypeCaller writes about four times as many records as DeepVariant over the same region, and its gVCFs take about three times as long to read.

To halve the reading time, cut each gVCF down to the records that overlap an annotation site before the run. With `--targets-overlap record`, bcftools keeps the reference blocks and deletions that span a site, so the calls do not change:

```sh
zcat grch38_1kg30x_decode2019.tsv.gz | grep -v '^#' \
  | awk -v OFS='\t' '{print "chr"$1, $2}' | bgzip > panel_pos.tsv.gz
tabix -s1 -b2 -e2 panel_pos.tsv.gz
bcftools view -T panel_pos.tsv.gz --targets-overlap record \
  -Oz -o child1.sites.g.vcf.gz child1.g.vcf.gz
bcftools index -t child1.sites.g.vcf.gz
```

On the 90-million-record gVCF, bcftools took 1 minute and kept 8 million records. The run then read the file in 10.5 minutes and gave the same calls. The memory use did not fall, because it depends on the number of annotation sites, not on the number of records.

### Calling at the panel sites

If only BAM or CRAM files are available, we strongly recommend producing gVCFs from one of either DeepVariant or GATK HaplotypeCaller. However, it is possible to call genotypes only at the annotation sites.

With bcftools, first write the sites from the annotation (adding the `chr` prefix when the alignments use it):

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

`sexes.txt` has one line per sample, the sample name and `M` or `F`, so that males are called haploid on X outside the pseudoautosomal regions. Do not pass `-v` to `bcftools call`: it would drop the homozygous reference sites this approach exists to keep.

### Joint-called VCFs

A cohort pipeline's joint-called VCF usually contains only sites where at least one sample carries a variant. The best fix is to re-genotype at the panel sites. Cohort pipelines normally keep the per-sample gVCFs or a GenomicsDB workspace, so the family can be genotyped at every annotation site with GATK:

```sh
zcat grch38_1kg30x_decode2019.tsv.gz | grep -v '^#' \
  | awk -v OFS='\t' '{print "chr"$1, $2 - 1, $2}' > panel_sites.bed
gatk GenotypeGVCFs -R GRCh38.fa -V gendb://family_db \
  -L panel_sites.bed --include-non-variant-sites -O family_sites.vcf.gz
```

Running over whole chromosomes with `--include-non-variant-sites` also works.

#### `--absent-as-ref`, when re-genotyping is not possible

If variant-only VCF is available, annotation sites without a record are missing for everyone, and as a consequence `linkdatagen run` will drop markers where no one was called. The markers that remain are then only those where some family member carries the ALT allele. This can inflate LOD scores because most linkage programs use population allele frequency estimates, and this selection can make a family's alleles appear rarer than they truly are.

`--absent-as-ref` calls absent sites homozygous reference instead. Whether that is right depends on why a site is absent: either every sample in the joint call matches the reference, or the site had no usable coverage or was removed by the pipeline's variant filtering. Which explanation is likely depends on how many samples were called together. Treating the samples as unrelated, the chance that a site with ALT frequency *p* is absent because all *n* samples are homozygous reference is about (1 − <i>p</i>)<sup>2<i>n</i></sup>:

| Samples in the joint call | *p* = 0.05 | *p* = 0.2 | *p* = 0.5 |
|---|---|---|---|
| 5 (one family) | 0.60 | 0.11 | 0.001 |
| 50 | 0.006 | < 10⁻⁹ | < 10⁻³⁰ |
| 500 | < 10⁻²² | < 10⁻⁹⁶ | < 10⁻³⁰⁰ |

Relatives share alleles, so the true values for a family are somewhat higher. In a VCF called for one family, most absent sites really are homozygous reference and `--absent-as-ref` is mostly right. In a cohort VCF of more than a few dozen samples this option will fill in variants that are not really there, we strongly recommend re-genotyping instead.

Use `--absent-as-ref` only for a variant-only VCF joint-called for the family alone or a few families.

Additional options are provided if you believe a sample should have been called, these options are described below.

- **A callable BED** given with `--callable`. Absent sites inside the sample's BED intervals are filled; sites outside them are left missing, however close to a record. Give `--callable SAMPLE=path.bed` for each VCF sample, or `--callable path.bed` once for a track that applies to every sample (a sample's own BED takes precedence). Both plain and gzip-compressed BED files work.
- **Nearby calls**, for samples without a BED. Absent sites are filled only within `--absent-window` bp (10 kb by default) of a record where that sample's own call is usable: the record passes FILTER, and the sample's GT is called and passes `--min-dp` and `--min-gq`. A sample that is a no-call, or too shallow, across a stretch of the genome is therefore not filled there, even if its relatives are.


To produce a callable BED, you can use `mosdepth`, which writes one from each alignment file with a minimum depth of 10 (matching the default `--min-dp`):

```sh
MOSDEPTH_Q0=LOW MOSDEPTH_Q1=CALLABLE \
  mosdepth --no-per-base --quantize 0:10: --fasta GRCh38.fa child1 child1.cram
zcat child1.quantized.bed.gz | awk '$4 == "CALLABLE"' | gzip > child1.callable.bed.gz
```

After the run, compare `vcf.imputed_ref_per_sample` in `run.json` with the number of sites.

## Matching pedigree individuals to VCF samples

An individual is genotyped when its individual ID (IID) is a sample name in one of the VCFs. List the sample names with `bcftools query -l file.vcf.gz` and compare them with the pedigree. Individuals without a matching sample, such as founders with no DNA, are kept in the pedigree as untyped.

When the names differ, write a `--sample-names` file with one individual per line, either as `IID name` or as `FID IID name`:

```text
FAM1 1 DNA-2024-0153
FAM1 2 DNA-2024-0154
FAM1 3 DNA-2024-0201
```

A line with a family ID applies only to that family, which is needed when several families reuse the same IIDs. The run stops if two pedigree individuals resolve to the same VCF sample, or if no individual matches any sample; in the second case the message shows a few of the names looked for and a few of the VCF sample names. Each `--vcf` file must contain at least one of the pedigree's samples.

A misspelt IID or a sample-sheet suffix makes an individual untyped, so the run reports every gap in the matching. As soon as the pedigree is matched, before the VCFs are read, it prints a warning for each of the following:

- unaffected or unknown pedigree individuals with no VCF sample;
- VCF samples that no pedigree individual uses;
- affected individuals with no VCF sample;
- families with fewer than two typed members;
- families that have affected members but none of them are typed.

The affection column must be 0 (unknown), 1 (unaffected) or 2 (affected). The run stops on any other value and names the individual. PLINK writes missing affection as -9, which must be changed to 0 for `linkdatagen run`.

### Streamed input

A stream given to `--vcf` is opened exactly once in a run, and a regular file twice. The sample names and the contig lengths come from the first open of a file and its records from the second, while a stream gives all three from its one open, so a stream such as `--vcf <(bcftools view -T panel.bed file.bcf)` works. A stream has no index, so it is read from start to end. An indexed regular file (a `.tbi` or `.csi` next to it) is still read by chromosome and skips chromosomes that are not in the annotation. A regular file is opened to read its header, closed, and opened again when its records are read, so a long list of files never has more than one open. A stream cannot be reopened, so it stays open from the sample-name read until the end of the run. A stream can be read only once, so give each stream to one `--vcf` only.

A stream that ends early looks like a file that ends normally. If `bcftools` fails or is killed part-way through, the run finishes on the records it received, with no error. For a long or important input, write the filtered file first (`bcftools view -T panel.bed file.bcf -Ob -o part.bcf`), which reports a failure through its exit status, and pass that file. At the end of the run compare `vcf.records` in `run.json` with the number the writer produced (`bcftools view -H ... | wc -l`, run separately). The two agree only when the stream is the only `--vcf`, because `vcf.records` is summed over all `--vcf` inputs and, for an indexed file, counts only the records on annotation chromosomes.

## Call filters

By default, a sample's call is used when its depth is at least 10 and its `FORMAT/GQ` at least 20, and the record's FILTER is `PASS` (or `RefCall`). A call that fails is missing for that sample only. Change the thresholds with `--min-dp` and `--min-gq`, or use records that fail FILTER with `--keep-filtered`.

A sample that carries a deletion spanning an annotation site has at most one copy of the site, so it is set missing there, whatever the site's own record or `--absent-as-ref` would have said. The reader works this out for each ALT allele of a record upstream: a sequence allele removes the REF bases it does not share with REF at either end (so an insertion removes nothing), and a symbolic `<DEL>` or `<CN0>` removes the bases up to `INFO/END`, or up to POS plus `|SVLEN|` when END is absent. Only samples carrying an allele that removes the site are set missing, and only when their call at the deletion record passes `--min-dp` and `--min-gq`. Records that fail FILTER are not used for this unless `--keep-filtered` is given. Copy-number calls given only as `FORMAT/CN` are not read. Non-carriers keep their calls. GATK's `*` allele at the site itself already sets carriers missing; this check covers callers and joint VCFs that do not write it.

## Checking a run

`linkdatagen` produces a manfiest containing the details of a finished run called
`run.json` which records what happened while reading the VCFs. [Outputs of `linkdatagen run`](outputs.md) describes every output file and field, and [Troubleshooting](troubleshooting.md) explains what to do when a check fails. For WGS analysis the fields worth inspecting are:

- `sample_matching.unmatched_individuals` and `sample_matching.unused_vcf_samples`: pedigree individuals without a VCF sample (with the sample name looked for), and VCF samples the pedigree does not use. `sample_matching.untyped_affected` lists the affected individuals among the first.
- `sample_matching.families`: for each family, its number of members, typed members, affected members and typed affected members.
- `vcf.ref_mismatch`: records whose REF base differs from the annotation. These calls are not used. A few can come from differences between reference releases, but many mean the VCFs are on a different build from the annotation.
- `vcf.unknown_build_files`: VCFs whose build could not be checked from their contig lengths. Check by hand that these are on the annotation's build.
- `vcf.failed_filter` and `vcf.failed_calls`: records at annotation sites removed by FILTER, and calls removed by the depth and quality thresholds.
- `vcf.imputed_ref` and `vcf.imputed_ref_per_sample`: calls filled in by `--absent-as-ref`, in total and per VCF sample. `callable` and `absent_window` record which samples were filled from a BED and the window used for the rest.
- `vcf.cohort_files`: files used with `--absent-as-ref` that have more than 100 samples.
- `vcf.deletion_records` and `vcf.deleted_calls`: records with an allele that removes an annotation site, and the carrier calls set missing because of them. A call already set missing for carrying another allele at the site (`vcf.other_allele_calls`) is counted only once, under whichever record was read first.
- `vcf.uncovered_chromosomes`: annotation chromosomes no VCF has records on.
- `duplicate_vcfs`: `--vcf` paths that named a file already given, which were not read again.
- `markers.called`, `markers.after_mendel`, `markers.after_wfhbs` and `markers.selected`: markers left after reading, after the Mendel checks, after `--wfhbs` removal and after thinning to one marker per bin. Without `--wfhbs`, `markers.after_wfhbs` equals `markers.after_mendel`.
- `relatedness.status`: `run`, `off`, or the reason the relatedness check could not classify any pair, such as too few markers (see below).
- `relatedness.flagged`: pairs of individuals whose genotypes disagree with their relationship in the pedigree. `relatedness.cross_family` lists pairs in different families that look related, and `relatedness.no_heterozygous` lists individuals with no heterozygous call at the markers used. `relatedness.markers` and `relatedness.pairs` give the markers the check used and the pairs it compared, and `relatedness.span_cm` gives the autosomal genetic length in cM that those markers cover (see below).
- `sex`: the absolute sex check of each genotyped individual, described below.

A large number of Mendel errors concentrated in one individual is more often a pedigree or sample swap than poor calling, so check the sample mapping before lowering thresholds. Markers in the X pseudoautosomal regions are dropped. If you have used the original Perl version please see [Differences from the Perl](divergences.md)).

### Relatedness check

The Mendel check only finds a problem in a child with a genotyped parent. The relatedness check compares every pair of genotyped individuals, in the same family or in different families, with what the pedigree says about them. It finds sample swaps, duplicate samples, non-paternity, and half-siblings entered as full siblings. In a fully penetrant parametric analysis, one such error near the disease locus can exclude the true locus, so check every flagged pair before running the linkage program.

For each pair, the expected kinship coefficient comes from the pedigree. Founders are taken to be unrelated, and consanguineous loops are followed, so the children of a first-cousin marriage get their extra kinship. Individuals in different families are expected to be unrelated. The observed kinship is the KING-robust estimate (Manichaikul and others, 2010), which needs no allele frequencies and so is not misled by ancestry.

The check also reports IBS0, the share of markers at which the two individuals are homozygous for different alleles. A parent and child share an allele at every marker, so their IBS0 is close to zero, while full siblings have a clear IBS0.

The check uses at most 100,000 autosomal markers with a minor allele frequency of at least 0.05 in the chosen population, spread evenly over the genome, so it takes well under a second. It reads the calls before the Mendel action, because removing Mendel-error markers would hide most of the evidence against a false parent.

`--relatedness-check` sets what happens to a flagged pair and to an individual without heterozygous calls. With `warn`, the default, the run prints a warning for each, naming the individuals and, for a pair, the expected and observed relationship with both the pedigree kinship and the KING-robust values. With `fail`, the run writes `relatedness.txt` and then stops with every message in one error; no other output is written. Relatives across families and a check that could not run only give warnings, even with `fail`. With `off`, the check is skipped and no table is written.

The table `relatedness.txt` has one tab-separated line for every pair of genotyped individuals, after a header line. Its columns are the two family and individual IDs, the pedigree kinship (`ExpectedKinship`), the value KING-robust should show for it (`ExpectedKING`), the relationship in the pedigree (parent-offspring, full siblings, or the degree of the pedigree kinship), the observed KING-robust kinship, the IBS0 rate, the number of markers called in both individuals, the autosomal cM those markers cover (`SpanCM`), the observed relationship, and whether the pair is flagged (`Yes` or `No`). Values that cannot be estimated are `NA`.

### Population fit

`populationFit.txt` shows how well each population in the annotation fits the family's genotypes, best first. It is computed from the typed founders; a family with no typed founder contributes its first typed individual in pedigree order instead, and `run.json` lists these under `population_fit.stand_ins`. It uses the autosomal markers left after the Mendel checks, at most 100,000 of them, evenly spaced in genome order (chromosome, position, then ID). A population with frequencies at fewer than 95% of those markers is left out of the comparison, the others are compared on the markers where all of them have a frequency. The columns are:

- `mean_log_likelihood`: the mean log-likelihood per called genotype under Hardy-Weinberg proportions with the population's allele frequencies. Higher (closer to zero) is a better fit. Values depend on the markers, so compare them within one run, not between runs.
- `gap`: how far the population's mean log-likelihood is below the best one. It is roughly twice the F<sub>ST</sub> between the family's ancestry and the population: about 0.01 for neighbouring populations of one continent, 0.02 to 0.04 between European and Middle Eastern ancestry (F<sub>ST</sub> 0.01 to 0.02), and 0.2 between continents.
- `gap_se`: the standard error of `gap`, from a jackknife that leaves out one of 100 contiguous blocks of markers at a time, so that nearby markers in linkage disequilibrium are not counted as independent.
- `correlation`: the correlation between the fitted individuals' allele frequencies and the population's, across markers. With only a few individuals it is well below 1 even for the right population, so read it as a ranking.
- `chosen`: `yes` for the `--pop` population.
- `status`: `ok`, or why the fit cannot be trusted (the same for every population except those left out).

### Absolute sex check

For each genotyped individual the absolute sex check divides the proportion of heterozygous calls on X (outside the pseudoautosomal regions) by the proportion on chromosomes 1 to 22. Dividing by the autosomal rate removes most of the effect of the calling route: a VCF with every site called has many homozygous reference calls and low heterozygosity on both, and a variant-only VCF has high heterozygosity on both.

A male has one X, so the ratio is close to 0, while a female's ratio is usually between about 0.6 and 1. An individual is inferred male below a ratio of 0.2, female above 0.4, and ambiguous in between. An ambiguous ratio can come from a contaminated or mixed sample or a sex chromosome aneuploidy.

A ratio from few calls is too noisy to trust, so no sex is inferred for an individual with fewer than 500 called X genotypes or fewer than 1,000 called autosomal genotypes. This happens when `--regions` keeps only a short stretch of X, for example. Such an individual is not flagged for a mismatch or an ambiguous ratio, and the table marks the row as not checked.
