# Linkage from whole-genome sequencing

This page describes how to prepare whole-genome sequencing (WGS) calls for `linkdatagen run`. The examples are on GRCh38. Calls on GRCh37 work in the same way with the GRCh37 annotation. That annotation was checked with 1000 Genomes phase 3 genotypes of a trio, and not yet with sequencing calls of a family on GRCh37. The command needs a genotype for every family member at every annotation site, including sites where the whole family matches the reference. Most of the work is making sure those reference calls are present in the VCFs, so that a missing record means "not called" rather than "not variant".

## What you need

- A pedigree file with six columns (family ID, individual ID, father, mother, sex, affection status). Sex must be filled in for X-linked analysis, because males are expected to be hemizygous on X.
- One or more VCF, BCF or gVCF files aligned to GRCh38 or GRCh37. Chromosome names with or without the `chr` prefix both work.
- A version-2 annotation on the same build as the calls. Use the annotation of the release, or build one with `linkdatagen annot build`, such as the 1000 Genomes 30x panel with the deCODE 2019 map. Build it with `--panel-vcf` so that sites sharing a position with, or lying inside, another panel variant are left out; calls at such sites are less reliable. If you build or edit an annotation yourself, every marker needs a genetic position, and positions must not decrease as the physical position increases along a chromosome (neighbouring markers may share a value). The run stops and names the first marker that breaks this rule, because MERLIN orders markers by genetic position and a misplaced marker gives false recombinations. Markers at the same position are checked in ID order, the order in which they are written. `linkdatagen annot build` applies the same check to the genetic map it reads and to the annotation it builds, so a bad map fails before any annotation is written.
- A population for the allele frequencies, chosen from the annotation's `##populations` header line. Use the 1000 Genomes population closest to the family's ancestry, or the continental group (`EUR`, `AFR`, `AMR`, `EAS`, `SAS`) when no single population fits. The run checks the choice against the family's founders and warns when another population fits clearly better (see `populationFit.txt` under [Checking a run](#checking-a-run)); the check needs calls where the family matches the reference, from gVCFs, all-sites VCFs or `--absent-as-ref`. 1000 Genomes has no Middle Eastern, North African or Turkish population, so for families of that ancestry the best available population can still fit poorly. Frequencies that are too low for the family inflate LOD scores and can produce false peaks, most of all in consanguineous families with untyped founders.

## Known limitation: the X pseudoautosomal regions are dropped

`linkdatagen run` drops every annotation marker inside the two X pseudoautosomal regions (PARs) before it reads genotypes. On GRCh38 these are chrX:10,001-2,781,479 (PAR1) and chrX:155,701,383-156,030,895 (PAR2), 1-based and inclusive. On the 1000 Genomes GRCh38 annotation this removes about 20,000 markers before selection. The count for your run is `markers.pseudoautosomal_dropped` in `run.json`.

Only the GRCh37 and GRCh38 regions are known. On any other build, such as T2T-CHM13, a run that includes X markers stops with an error of the form `genome build 'chm13' has no known X pseudoautosomal regions; the annotation's ##build must be one of ... (or an alias)`.

The dropped markers are absent from every output, including the X files, so the run gives no linkage evidence at the tips of X. A disease locus inside a PAR cannot be found. Separately, MINX treats every X marker as X-linked, so it could not analyse PAR markers correctly even if they were kept. linkdatagen cannot analyse the PARs yet, and no option keeps these markers. The run drops these markers because the Perl program counts heterozygous male genotypes there as errors (entry 17 in [Differences from the Perl](divergences.md)). Issue [#7](https://github.com/bahlolab/pylinkdatagen/issues/7) tracks treating the PARs as autosomal instead.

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

Reference blocks give homozygous reference calls at every annotation site they cover. A block's call is used only if the block passes the depth and quality thresholds below, using the block's own `FORMAT/GQ` and depth. The depth is the block's `FORMAT/DP` when it has one. DeepVariant blocks carry `FORMAT/MIN_DP` and no `DP`, so for them the depth is `MIN_DP`, the lowest depth across the block. GATK HaplotypeCaller blocks carry both, and `DP` is used, as for every record that has it; `MIN_DP` is not consulted then, so that `--min-dp` means the same on GATK blocks and variant records. DeepVariant's `RefCall` filter value is accepted as a valid reference call.

Each genotyped sample's call at an annotation site must come from one file. Files that hold different chromosomes, or different blocks of one chromosome (as scattered cohort pipelines write them), each with every sample, are merged as if they were one file. A sample's gVCF given together with a joint-called VCF that also contains the sample is not allowed. Calls are not merged across files, so at every site where the later file has a record, its call would replace the earlier one, even with a missing call from a reference block that fails the thresholds. The result would be a mix of the two files that depends on the order of the `--vcf` options. The run therefore stops at the first site where a second file has a record for a sample, either a call or a reference block over the site, and the error names the sample, the site and both files. A deletion that only spans a site does not count, because carriers are set missing there whatever the order of the files. Samples that are not in the pedigree can be in any number of files, but every file must hold at least one pedigree sample: a file with none is an error. A file given twice, including through a symbolic link or another path to it, is read once, with a warning, and the repeat is listed under `duplicate_vcfs` in `run.json`.

Index the files with `bcftools index` or `tabix`. With an index, only the annotation's chromosomes are read; without one, the whole file is scanned.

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

`sexes.txt` has one line per sample, the sample name and `M` or `F`, so that males are called haploid on X outside the pseudoautosomal regions. For GRCh37 data, change `--ploidy GRCh38` to `--ploidy GRCh37` together with the FASTA and the sites file, because the pseudoautosomal boundaries differ between the builds. Do not pass `-v` to `bcftools call`: it would drop the homozygous reference sites this approach exists to keep. GATK users can get the same result by running GenotypeGVCFs with `--include-non-variant-sites` on a combined gVCF.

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

Use `--absent-as-ref` only for a variant-only VCF joint-called for the family alone or a few families, never with gVCFs. A gap between gVCF records is a region without usable coverage, so the run stops when a file used with the option is a gVCF, recognised by a record with a `<NON_REF>` or `<*>` ALT allele or by a reference block with `INFO/END`. Give gVCFs without the option instead. The run warns when a file used with the option has more than 100 samples.

Even in a family VCF, an absent site is called reference only where there is evidence that the sample could have been called there, and only for the samples of a file with records on that chromosome. The evidence comes from one of two places.

- **A callable BED** given with `--callable`. Absent sites inside the sample's BED intervals are filled; sites outside them are left missing, however close to a record. Give `--callable SAMPLE=path.bed` for each VCF sample, or `--callable path.bed` once for a track that applies to every sample (a sample's own BED takes precedence). Both plain and gzip-compressed BED files work, with 0-based, half-open coordinates as usual; header, `track` and `browser` lines are skipped.
- **Nearby calls**, for samples without a BED. Absent sites are filled only within `--absent-window` bp (10 kb by default) of a record where that sample's own call is usable: the record passes FILTER, and the sample's GT is called and passes `--min-dp` and `--min-gq`. A sample that is a no-call, or too shallow, across a stretch of the genome is therefore not filled there, even if its relatives are.

The default window rests on variant density. A 30x genome has about 4.5 million variant records over 3.1 Gb, about one every 700 bp, and in a family VCF each sample is also called at its relatives' variants. A 10 kb stretch would hold about 14 records in which the sample is called, so a stretch with none is much more likely a coverage gap or a filtered region than a run of reference sequence (the chance of seeing none by chance is below 10⁻⁶). Lower-coverage data, or regions of low diversity, call for a smaller window or a BED.

A callable BED is the stronger evidence. `mosdepth` writes one from each alignment file; with a minimum depth of 10, matching the default `--min-dp`:

```sh
MOSDEPTH_Q0=LOW MOSDEPTH_Q1=CALLABLE \
  mosdepth --no-per-base --quantize 0:10: --fasta GRCh38.fa child1 child1.cram
zcat child1.quantized.bed.gz | awk '$4 == "CALLABLE"' | gzip > child1.callable.bed.gz
```

After the run, compare `vcf.imputed_ref_per_sample` in `run.json` with the number of sites: a large share of imputed calls means the result rests heavily on the assumption, and a sample with many more than its relatives deserves a look. Mendel checks catch some wrong reference calls, but not those consistent with the rest of the family.

## Matching pedigree individuals to VCF samples

An individual is genotyped when its individual ID (IID) is a sample name in one of the VCFs. List the sample names with `bcftools query -l file.vcf.gz` and compare them with the pedigree. Individuals without a matching sample, such as founders with no DNA, are kept in the pedigree as untyped.

When the names differ, write a `--sample-names` file with one individual per line, either as `IID name` or as `FID IID name`:

```text
FAM1 1 DNA-2024-0153
FAM1 2 DNA-2024-0154
FAM1 3 DNA-2024-0201
```

A line with a family ID applies only to that family, which is needed when several families reuse the same IIDs. The run stops if two pedigree individuals resolve to the same VCF sample, or if no individual matches any sample; in the second case the message shows a few of the names looked for and a few of the VCF sample names. Each `--vcf` file must contain at least one of the pedigree's samples.

A misspelt IID or a sample-sheet suffix makes an individual untyped, so the run reports every gap in the matching. As soon as the pedigree is matched, before the VCFs are read, it prints a warning on standard error for each of the following, and keeps going:

- unaffected or unknown pedigree individuals with no VCF sample;
- VCF samples that no pedigree individual uses;
- affected individuals (affection 2) with no VCF sample;
- families with fewer than two typed members;
- families that have affected members but none of them typed.

Individuals are listed with the sample name that was looked for when `--sample-names` renamed them. An untyped affected individual is often expected, for example a deceased relative with no DNA, but an affected individual lost to a name mismatch costs most of a family's power, so read these warnings before running the linkage analysis. Warnings list at most 10 names; `run.json` lists them all (see below).

The affection column must be 0 (unknown), 1 (unaffected) or 2 (affected). The run stops on any other value and names the individual. PLINK writes missing affection as -9, which must be changed to 0 for `linkdatagen run`.

### Streamed input

A stream given to `--vcf` is opened exactly once in a run, and a regular file twice. The sample names and the contig lengths come from the first open of a file and its records from the second, while a stream gives all three from its one open, so a stream such as `--vcf <(bcftools view -T panel.bed file.bcf)` works. A stream has no index, so it is read from start to end. An indexed regular file (a `.tbi` or `.csi` next to it) is still read by chromosome and skips chromosomes that are not in the annotation. A regular file is opened to read its header, closed, and opened again when its records are read, so a long list of files never has more than one open. A stream cannot be reopened, so it stays open from the sample-name read until the end of the run. A stream can be read only once, so give each stream to one `--vcf` only.

A stream that ends early looks like a file that ends normally. If `bcftools` fails or is killed part-way through, the run finishes on the records it received, with no error. For a long or important input, write the filtered file first (`bcftools view -T panel.bed file.bcf -Ob -o part.bcf`), which reports a failure through its exit status, and pass that file. With a stream, compare `vcf.records` in `run.json` with the number the writer produced (`bcftools view -H ... | wc -l`, run separately). The two agree only when the stream is the only `--vcf`, because `vcf.records` is summed over all `--vcf` inputs and, for an indexed file, counts only the records on annotation chromosomes. Anything under `/dev/`, such as `/dev/stdin` or `/dev/fd/N`, is treated as a stream even when it points at a regular file.

## Call filters

By default, a sample's call is used when its depth is at least 10 and its `FORMAT/GQ` at least 20, and the record's FILTER is `PASS` (or `RefCall`). A call that fails is missing for that sample only. Change the thresholds with `--min-dp` and `--min-gq`, or use records that fail FILTER with `--keep-filtered`. The depth is the sample's `FORMAT/DP`, or its `FORMAT/MIN_DP` where `DP` is absent or missing, as in a gVCF reference block. The fallback is per sample, so a merged gVCF record with `DP` for one sample and only `MIN_DP` for another tests each on its own field. A call with neither value fails. A record with neither field gets no depth test. A threshold on a field the file's header does not declare is skipped for that file; the depth threshold is kept if the header declares either `DP` or `MIN_DP`. The defaults suit 30x WGS; lower `--min-dp` for low-coverage data rather than turning the filters off.

A sample that carries a deletion spanning an annotation site has at most one copy of the site, so it is set missing there, whatever the site's own record or `--absent-as-ref` would have said. The reader works this out for each ALT allele of a record upstream: a sequence allele removes the REF bases it does not share with REF at either end (so an insertion removes nothing), and a symbolic `<DEL>` or `<CN0>` removes the bases up to `INFO/END`, or up to POS plus `|SVLEN|` when END is absent. Only samples carrying an allele that removes the site are set missing, and only when their call at the deletion record passes `--min-dp` and `--min-gq`. Records that fail FILTER are not used for this unless `--keep-filtered` is given. Copy-number calls given only as `FORMAT/CN` are not read. Non-carriers keep their calls. GATK's `*` allele at the site itself already sets carriers missing; this check covers callers and joint VCFs that do not write it.

## Checking a run

The run stops if the VCFs and the annotation look to be on different genome builds. This matters most for gVCFs, because a reference block gives a homozygous reference call at every annotation site it covers without any REF base to compare. A gVCF on the wrong build would therefore give calls that look plausible but are wrong. Two checks guard against this:

- Before a VCF's records are read, the `##contig` lengths of chromosomes 1 to 22 and X in its header are compared with the GRCh37 and GRCh38 lengths. If the lengths match a different build from the annotation's `##build`, the run stops and names the file and the build its lengths match. A file with no contig lengths, or with lengths that match neither build, cannot be checked; it is still read and is listed in `vcf.unknown_build_files`. The check is skipped when the annotation's build is not GRCh37 or GRCh38. Each VCF is opened only once, so a stream such as `<(bcftools view ...)` gets the same check.
- While a VCF is read, the run stops as soon as at least 1,000 of its SNP and one-base reference records at annotation sites have been compared and more than 1% of them have a REF base that differs from the annotation. Bases are compared without regard to case, so the lowercase bases of a soft-masked reference match. The records compared are those called at a site, those with another ALT allele (their REF matched), one-base records with no ALT whose REF matched, and those whose REF differed, which in `run.json` is `vcf.sites_called` plus `vcf.other_allele_records` plus `vcf.ref_only_matched` plus `vcf.ref_mismatch`. The error message gives the file and both counts. The same limit is applied to all files together after reading. With fewer than 1,000 records compared, a fraction above the limit only prints a warning. Change the limit with `--max-ref-mismatch`, a fraction from 0 to 1. On VCFs and an annotation on the same build the fraction is normally 0.

`run.json` in the output directory records what happened while reading the VCFs. [Outputs of `linkdatagen run`](outputs.md) describes every output file and field, and [Troubleshooting](troubleshooting.md) explains what to do when a check fails. The fields worth checking first are:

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

The sex check and Mendel tables follow the Perl LINKDATAGEN layout. A large number of Mendel errors concentrated in one individual is more often a pedigree or sample swap than poor calling, so check the sample mapping before lowering thresholds. Markers in the X pseudoautosomal regions are dropped (see [the known limitation](#known-limitation-the-x-pseudoautosomal-regions-are-dropped) and [Differences from the Perl](divergences.md)).

### Relatedness check

The Mendel check only finds a problem in a child with a genotyped parent. It misses two siblings whose samples were swapped, and it says nothing in a family where no parent was sequenced. The relatedness check compares every pair of genotyped individuals, in the same family or in different families, with what the pedigree says about them. It finds sample swaps, duplicate samples, non-paternity, and half-siblings entered as full siblings. In a fully penetrant parametric analysis, one such error near the disease locus can exclude the true locus, so check every flagged pair before running the linkage program.

For each pair, the expected kinship coefficient comes from the pedigree. Founders are taken to be unrelated, and consanguineous loops are followed, so the children of a first-cousin marriage get their extra kinship. Individuals in different families are expected to be unrelated. The observed kinship is the KING-robust estimate (Manichaikul and others, 2010), which needs no allele frequencies and so is not misled by ancestry.

The check also reports IBS0, the share of markers at which the two individuals are homozygous for different alleles. A parent and child share an allele at every marker, so their IBS0 is close to zero, while full siblings have a clear IBS0.

The check uses at most 100,000 autosomal markers with a minor allele frequency of at least 0.05 in the chosen population, spread evenly over the genome, so it takes well under a second. It reads the calls before the Mendel action, because removing Mendel-error markers would hide most of the evidence against a false parent.

Each pair is put into a degree with the usual KING cut points: duplicate or monozygotic twin above 0.354, first degree from 0.177, second degree from 0.0884, third degree from 0.0442, and unrelated below that. First-degree pairs with an IBS0 of at most 0.005 are called parent-offspring, the others full siblings. KING-robust reads low for an inbred individual, whose heterozygosity is reduced, so the observed value is compared with the value KING-robust should show for the pedigree. This value equals the pedigree kinship when neither individual is inbred.

Within a family, the rule depends on the expected KING value, not the pedigree degree (the two differ for inbred pairs). A pair recorded as parent and child or as full siblings, a pair whose expected KING degree is duplicate, and a pair whose pedigree kinship is 0 get the strict rule. Under it a pair is flagged in three cases. The first is when its observed degree differs from its expected degree and the two values differ by more than 0.03. The second is when the pedigree says parent and child and the IBS0 is above 0.005. The third is when the pedigree says first degree but not parent and child, for example full siblings, and the pair looks like parent and child. This last case catches a parent's sample in a sibling's tube, even in a family with no genotyped parent. Pairs with pedigree kinship 0, such as spouses, share no genome by descent, so undeclared consanguinity, for example spouses who are first cousins, is flagged.

Every other pair has a pedigree kinship above 0: distant relatives, and consanguineous pairs such as half-siblings who are also first cousins (3/16), whose kinship lies in the first-degree range but who are not recorded as parent and child or full siblings. The genome that distant relatives share varies from pair to pair, so a grandparent and grandchild, expected at 0.125, can show 0.08 and look like third-degree relatives. Such a pair is flagged when it looks like a duplicate or like parent and child (IBS0 of at most 0.005, which no true distant pair shows). It is also flagged when its observed degree differs from its expected degree and the observed and expected KING values differ by more than the larger of 0.03 and a margin of 4 standard deviations of that spread.

The standard deviation is 0.0309 times the pedigree kinship to the power 0.323, fitted to a simulation of 100,000 pairs of each relationship (`scripts/kinship_spread.py`, see [Testing](testing.md#spread-of-kinship-between-relatives)). The margin is 0.063 at an expected 0.125, 0.050 at 0.0625, 0.040 at 0.031 and 0.032 at 0.0156. In the simulation of whole-genome coverage at most about 0.1% of true pairs of any simulated relationship fall outside it.

The spread was fitted on outbred relatives; for an inbred pair the margin is sized from the pedigree kinship in the same way. Partial coverage widens the spread, which grows roughly as the square root of the genome length over the length covered. The margin is therefore multiplied by that factor, never by less than 1, using the `SpanCM` of the pair. In a simulation with 1,744 cM covered, the shares outside were 0.05% for grandparent and grandchild, 0.13% for great-grandparent and under 0.01% for half-siblings and first cousins, against 1.7%, 1.8%, 0.16% and 0.25% without the factor.

A swap with an unrelated sample shows near 0, which is outside the margin for second-degree pairs and for first cousins when the markers cover more than about 2,300 cM. With less coverage a swap between first cousins is not flagged, because the margin has grown past their kinship of 0.0625.

This margin has a price. At an expected 0.125 it is 0.063, which is larger than the 0.0625 gap to the third degree, so a pair recorded as half-siblings or as grandparent and grandchild that is really a first-cousin or great-grandparent pair is no longer flagged, and the same holds for the reverse when coverage is partial. The earlier rule flagged these; the new rule gives them up to remove false flags on true relatives. Pairs recorded as second cousins that are really first cousins are flagged only above an observed kinship of about 0.048 at whole-genome coverage and 0.062 at 1,750 cM, so about half are missed at low coverage.

The 0.1% false-flag figure assumes dense data (WGS or a genome-wide array, with about 100,000 shared markers and estimator noise of SD 0.005); a pair with few shared markers has more estimator noise and so more false flags. What the check still catches is sample swaps between close relatives, related spouses, hidden parent-offspring pairs (by IBS0), and pairs recorded as close but seen as unrelated. A great-grandparent pair that is not far enough from its expectation, for example 0.032 against 0.0625, is not flagged.

Across families, only a duplicate sample is flagged. Other relatives in different families are not flagged, because a large pedigree is often split into sub-pedigrees to fit the limits of MERLIN, and the relatives then sit in different families. They appear in the table and in `relatedness.cross_family`, and the run gives one warning that counts them. Check that list when the families were not split on purpose, because it can also show a swap between families.

An individual with no heterozygous call at the markers used has no kinship estimate, and this is a quality failure in itself. Its pairs get `NA` and the run reports the individual. Pairs that share fewer than 1,000 called markers are also `NA`, and are not flagged. When no pair can be classified, for example in a small `--regions` window or a run with only X markers, the run warns that the check did not run and records the reason in `relatedness.status`.

A pair is also `NA` unless the markers called in both individuals cover at least 1,750 cM of the autosomes, about half the genome. Relatives inherit a random share of their common ancestors' genome, and on a short stretch that share often falls in another degree. In simulations on chromosome 22 alone, half of true full-sibling pairs and 71% of second-degree pairs fell outside their degree. On half the genome the rates were 0.5% and 6%, and on the whole genome 0% and 1%.

The run measures coverage in 5 cM bins along each chromosome's genetic map. A bin counts for a pair when it holds a marker that both individuals have called. Markers in a few short windows, for example a `--regions` window at each end of every chromosome, count only the bins they fill. A pair with one member from a single-chromosome or exome VCF also gets `NA`, even when the other members cover the whole genome. When the markers used cover less than 1,750 cM in all, every pair gets `NA` and the run warns that the check did not run. The table still gives each pair's KING-robust kinship and IBS0.

`--relatedness-check` sets what happens to a flagged pair and to an individual without heterozygous calls. With `warn`, the default, the run prints a warning for each, naming the individuals and, for a pair, the expected and observed relationship with both the pedigree kinship and the KING-robust values. With `fail`, the run writes `relatedness.txt` and then stops with every message in one error; no other output is written. Relatives across families and a check that could not run only give warnings, even with `fail`. With `off`, the check is skipped and no table is written.

The table `relatedness.txt` has one tab-separated line for every pair of genotyped individuals, after a header line. Its columns are the two family and individual IDs, the pedigree kinship (`ExpectedKinship`), the value KING-robust should show for it (`ExpectedKING`), the relationship in the pedigree (parent-offspring, full siblings, or the degree of the pedigree kinship), the observed KING-robust kinship, the IBS0 rate, the number of markers called in both individuals, the autosomal cM those markers cover (`SpanCM`), the observed relationship, and whether the pair is flagged (`Yes` or `No`). Values that cannot be estimated are `NA`.

### Population fit

`populationFit.txt` shows how well each population in the annotation fits the family's genotypes, best first. It is computed from the typed founders; a family with no typed founder contributes its first typed individual in pedigree order instead, and `run.json` lists these under `population_fit.stand_ins`. It uses the autosomal markers left after the Mendel checks, at most 100,000 of them, evenly spaced in genome order (chromosome, position, then ID). A population with frequencies at fewer than 95% of those markers is left out of the comparison, and its `status` says so; the others are compared on the markers where all of them have a frequency. The columns are:

- `mean_log_likelihood`: the mean log-likelihood per called genotype under Hardy-Weinberg proportions with the population's allele frequencies. Higher (closer to zero) is a better fit. Values depend on the markers, so compare them within one run, not between runs.
- `gap`: how far the population's mean log-likelihood is below the best one. It is roughly twice the F<sub>ST</sub> between the family's ancestry and the population: about 0.01 for neighbouring populations of one continent, 0.02 to 0.04 between European and Middle Eastern ancestry (F<sub>ST</sub> 0.01 to 0.02), and 0.2 between continents.
- `gap_se`: the standard error of `gap`, from a jackknife that leaves out one of 100 contiguous blocks of markers at a time, so that nearby markers in linkage disequilibrium are not counted as independent.
- `correlation`: the correlation between the fitted individuals' allele frequencies and the population's, across markers. With only a few individuals it is well below 1 even for the right population, so read it as a ranking.
- `chosen`: `yes` for the `--pop` population.
- `status`: `ok`, or why the fit cannot be trusted (the same for every population except those left out).

The fit needs calls at sites where the family matches the reference, so it only works with gVCFs, all-sites VCFs or `--absent-as-ref`. A variant-only VCF has records only where someone carries the ALT allele, so founders look rarely homozygous for REF and the fit favours populations with higher ALT frequencies. When any fitted individual is called at fewer than 80% of the usable autosomal annotation sites (`population_fit.coverage` in `run.json`), the status is `not reliable: low call coverage`, followed by the lowest coverage and that individual, for example `not reliable: low call coverage (0.52 in F P1)`. No warning is given. A variant-only VCF gives every founder low coverage, and a poor sample gives low coverage in one individual. With fewer than 1,000 scored markers, for example a small `--regions` selection, the status is `too few markers` followed by the count, for example `too few markers (420 < 1000)`, and no warning is given either. An X-only run reports `no autosomal markers to score`.

When the status is `ok`, the run prints a warning if the chosen population is not the best, its gap is more than 0.02, which corresponds to an F<sub>ST</sub> of about 0.01, and the gap is more than twice its standard error. Below that, a continental group in place of one of its populations, or a close neighbour, makes little difference. Above it, rerun with the best population, or, when the best population also fits poorly, consider frequencies from a reference panel that matches the family's ancestry. The warning never changes the frequencies used. `run.json` records the same table under `population_fit`, with `chosen`, `best`, `gap`, `gap_se`, `status`, `individuals`, `coverage`, `markers` (markers scored) and `genotypes` (genotypes scored).

### Absolute sex check

The Perl sex check in `chrX_HetRatePerSample.txt` compares each individual's X heterozygosity with the mean of the others recorded with the same sex in the run. In a single family the mislabelled individual moves that mean towards itself, so the z-score rarely flags anyone. `run` therefore also checks each individual against fixed limits. For each genotyped individual it divides the proportion of heterozygous calls on X (outside the pseudoautosomal regions) by the proportion on chromosomes 1 to 22. Dividing by the autosomal rate removes most of the effect of the calling route: a VCF with every site called has many homozygous reference calls and low heterozygosity on both, and a variant-only VCF has high heterozygosity on both.

A male has one X, so his ratio is close to 0. A female's ratio is usually between about 0.6 and 1. An individual is inferred male below a ratio of 0.2, female above 0.4, and ambiguous in between. An ambiguous ratio can come from a contaminated or mixed sample or a sex chromosome aneuploidy.

A ratio from few calls is too noisy to trust, so no sex is inferred for an individual with fewer than 500 called X genotypes or fewer than 1,000 called autosomal genotypes. This happens when `--regions` keeps only a short stretch of X, for example. Such an individual is not flagged for a mismatch or an ambiguous ratio, and the table marks the row as not checked.

A genotyped individual is flagged when the inferred sex differs from the recorded one, when the ratio is ambiguous, or when the recorded sex is unknown (0) and the run has X markers, because MINX needs a sex for every individual. For an unknown sex the message gives the inferred sex, if there is one, so the pedigree can be corrected in one step. `--sex-check` decides what a flag does, as it does for the z-score: `fail` stops the run, `warn` reports each flag and carries on, and under `off` the run neither warns nor stops on either check (it still writes the z-scores it can compute). A flagged individual should be resolved before analysing X: a female recorded as male loses her heterozygous X calls as Mendel errors, and a male recorded as female inflates X homozygosity. An individual without genotypes whose sex is unknown cannot be checked, but MINX still needs a sex for them, so `run` warns about each one when the run has X markers, under both `fail` and `warn`.

An individual of unknown sex (0) with genotypes is handled as follows when the run has X markers. MINX reads sex 0 as female, and so does the Mendel check, which would count a male's hemizygous X calls as errors against his father and remove the markers because of him. Under `fail`, the run stops, and the message gives the family and individual IDs and the sex that the X heterozygosity suggests. Under `warn`, the default, the run gives the same message as a warning, sets that individual's X calls to missing before the Mendel check, and lists the individual in `x_masked` in `run.json`. The masked calls are missing in every output, including the call rates in `genotypeCallRateHomHetMiss.txt`, and an X marker that no other individual has a call at is dropped, so the individual adds no X information (the sex check tables still describe the calls before masking, because they are the evidence for the flag), but no X marker is lost because of them. Under `off`, nothing is changed and the individual is checked as a female. To keep the X data of such an individual, correct the sex in the pedigree and rerun.

`--sex-check` also decides what happens to the Perl-compatible z-score check. The z-scores of a sex cannot be computed when every genotyped individual of that sex is heterozygous at every X marker. Under `fail`, the run then stops with the message "Every genotyped female is heterozygous at every X SNP" (or male). Under `warn`, the run warns that the z-score check cannot be computed, names the sex in the message, writes `na` for that sex in `chrX_HetRatePerSample.txt` and still scores the other sex. Under `off`, the run writes the z-scores that can be computed, writes `na` for the rest, and neither warns nor stops on them.

The results are in `chrX_HetRatioPerSample.txt`, which the Perl does not write, and in the `sex` list of `run.json`. The table has one row per pedigree individual with the recorded sex, the numbers of called X and autosomal genotypes (`XCalls`, `AutoCalls`), X heterozygosity (`ProHetX`), autosomal heterozygosity (`ProHetAuto`), their ratio (`HetRatioX`), the inferred sex (`na` when none is inferred), and a last column. That column gives the reason for a flag, `not checked` with the reason when there are too few calls, or `ok`. Individuals without genotypes show `na` in every column after the sex, with the last column noting an unknown sex. The `run.json` list has the same values for each genotyped individual.

This check runs only in `linkdatagen run`. The Perl-compatible z-score check and its table are as in the Perl, apart from what `--sex-check` changes above.
