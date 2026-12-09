# Troubleshooting

This page is organised by symptom. Each entry lists the likely causes, a check that tells them apart, and what to do. The files and fields it mentions are described in [Outputs of `linkdatagen run`](outputs.md).

Several checks are being added to `linkdatagen run`. Where one of them will change an entry, a note names the issue. Until that issue is closed, the entry describes the current behaviour.

## No pedigree individual matches a VCF sample

**Symptom.** The run stops with `no pedigree individual matches a VCF sample name`, or with `<file>: none of the requested samples are in this file`. A milder form: the run finishes, but `pedigree.txt` shows `No` in the `Genotyped?` column for someone who was sequenced.

**Likely causes.**

- The VCF sample names are not the pedigree IIDs. Sequencing pipelines often use laboratory or DNA numbers, or join the family and individual IDs, such as `FAM1_3`.
- A small difference in spelling: case, a suffix such as `_S1` or `-DNA`, or leading zeros.
- The pedigree columns are not what the run expects. The file must have six columns in the order FID, IID, father, mother, sex, affection.
- One of the `--vcf` files belongs to another family.

**How to tell them apart.** List the sample names of each file with `bcftools query -l file.vcf.gz`. List the IIDs with `cut -f2 family.ped` (or `awk '{print $2}' family.ped` if the file is space-separated). Put the two lists side by side. If no name in a file appears in the pedigree, that file is the problem. If the names are related but differ, a rename is needed.

**What to do.** Write a `--sample-names` file with one line per individual, as `IID name` or `FID IID name`. Use the form with the family ID when two families reuse the same IIDs. See [Matching pedigree individuals to VCF samples](wgs.md#matching-pedigree-individuals-to-vcf-samples). After the run, check that `pedigree.txt` says `Yes` for everyone you sequenced and that `samples` in `run.json` lists the right VCF samples.

!!! note "Changes coming"
    Issue #70 adds warnings for unmatched individuals and unused VCF samples, a `sample_matching` record in `run.json`, and a check of the affection codes. Issue #72 stops the run when a sample is in more than one VCF; today the files are merged silently. Update this entry when those issues close.

## One individual has many Mendel errors

**Symptom.** In `MendelErrorsPerSample.txt`, one individual has a much higher `ME_Rate` than the rest of the family. In good 30x WGS data a correctly placed individual has well under 1 error per 1,000 calls.

**Likely causes.**

- **A sample swap or mislabelled sample.** The individual's DNA is someone else's, so many of its calls conflict with its parents.
- **A wrong relationship in the pedigree**, such as non-paternity, a half-sibling entered as a full sibling, or the wrong parent.
- **The wrong sex in the pedigree.** For anyone not recorded as female, heterozygous X calls are counted as errors. A female recorded as male gets one error for every heterozygous X call.
- **A poor-quality sample**: low depth, contamination, or a DNA sample from a cell line.

**How to tell them apart.**

1. Look at `Checks_Conducted`. If it says `chromosome X only`, every counted error is a heterozygous X call, which points to the recorded sex. Check `chrX_HetRatePerSample.txt` (see the next entry).
2. Look at the individual's row in `genotypeCallRateHomHetMiss.txt`. A low `CalRate` or a `Het` far from its relatives' points to sample quality. A swapped sample usually has normal call rates.
3. Errors are counted in the child, not the parent. If every child of one father has a raised rate and the mother's other children do not, suspect the father.
4. Find out which relationship is wrong. Rerun with `--mendel keep`, so that no marker is removed, and load the PLINK files into PLINK 1.9:

    ```sh
    plink --file run_keep/plink/plink --mendel --out mendel
    plink --file run_keep/plink/plink --genome full --out ibd
    ```

    `mendel.imendel` gives errors per individual and `mendel.fmendel` per nuclear family. In `ibd.genome`, a parent and child should have `Z1` near 1 and `PI_HAT` near 0.5; full siblings `PI_HAT` near 0.5 with `Z0` near 0.25; unrelated pairs `PI_HAT` near 0. The PLINK files hold only the selected markers, which are enough for these estimates. With a single family PLINK estimates the allele frequencies from the family itself, so treat the IBD values as rough.

**What to do.** Fix the pedigree or the sample mapping and rerun. Do not lower `--min-dp` or `--min-gq`, and do not switch to `--mendel removeGPF`, to make the errors go away: a swapped or misplaced individual gives false recombinations in every region and can hide true linkage.

!!! note "Changes coming"
    Issue #68 adds a relatedness check that compares the observed kinship of every pair with the pedigree and writes `relatedness.txt`. Update this entry when it closes.

## An individual fails the sex check

**Symptom.** A warning such as `Individual FAM1 3 seems unlikely to have the recorded sex (X heterozygosity z-score -6.10)`, or the run stops with this message under `--sex-check fail`.

**Likely causes.**

- The sex in the pedigree is wrong.
- The sample belongs to someone else (a swap).
- A sex chromosome aneuploidy or mosaicism, such as XXY or 45,X.
- The caller did not know the sex. A male called as diploid on X has scattered heterozygous calls at artefacts; a female called as haploid has no heterozygous X calls at all.

**How to tell them apart.** Read `ProHetX` in `chrX_HetRatePerSample.txt`. Haploid calls count as homozygous, so a male should be at or very near 0. A female should be clearly above 0. The female value depends on the calling route: it is lower when every panel site is called (gVCFs, or calling at the panel sites), because most sites are then homozygous reference, and higher with a variant-only VCF.

- A recorded male with a `ProHetX` like the females': probably a female, or XXY. Check the coverage of chrY in the alignment, for example with `samtools idxstats`. A female has far fewer reads on chrY than a male.
- A recorded female with `ProHetX` of 0: probably a male, or the caller treated her as haploid. Check the X genotypes in her VCF record: haploid `GT` values (`0` or `1` rather than `0/1`) mean the caller was given the wrong sex.
- A male with a small but non-zero `ProHetX`: check whether his calls on X are diploid. If so, they are calling artefacts, and the heterozygous ones are set missing and counted as Mendel errors.

The z-score is relative to the other individuals of the same recorded sex in the run, so it has little power in a small family. With a single genotyped male his z-score is always 0, and a mislabelled individual pulls the mean of its group towards itself. Read `ProHetX` even when no warning is printed.

**What to do.** Correct the pedigree, or the caller's sex file, and rerun. With `--sex-check fail`, the run stops rather than warns, which suits pipelines. Use `--sex-check off` only when you know the reason, for example a confirmed aneuploidy.

!!! note "Changes coming"
    Issue #69 adds an absolute sex check from the ratio of X to autosomal heterozygosity, a table `chrX_HetRatioPerSample.txt` and a `sex` record in `run.json`. It catches the mislabelled individual that the z-score misses. Update this entry when it closes.

## Many REF mismatches

**Symptom.** `vcf.ref_mismatch` in `run.json` is more than a handful.

**Likely causes.**

- **The VCFs are on another build** from the annotation, for example GRCh37 VCFs with a GRCh38 annotation.
- **Lowercase REF bases.** Some pipelines keep the soft-masked (lowercase) bases of the reference. The run currently compares REF case-sensitively, so a lowercase base counts as a mismatch.
- **A different reference sequence on the same build**, which gives only a few mismatches.

**How to tell them apart.**

1. Work out the fraction: `vcf.ref_mismatch` divided by (`vcf.ref_mismatch` + `vcf.sites_called` + `vcf.other_allele_records`). A wrong build gives a large fraction, often above 10%, because most panel positions hold a different base. A fraction well below 0.1% is normal.
2. Read the contig lengths in the VCF header: `bcftools view -h file.vcf.gz | grep '^##contig'`. Chromosome 1 is 248,956,422 bp in GRCh38 and 249,250,621 bp in GRCh37. Compare with `annotation.build` in `run.json`.
3. Count lowercase REF bases: `bcftools view -H file.vcf.gz | cut -f4 | grep -c '[acgtn]'`.

A wrong build is more serious than the count suggests for gVCFs. A reference block gives homozygous reference calls at every site it covers without comparing a REF base, so a gVCF on the wrong build still gives many plausible but wrong calls.

**What to do.** For a wrong build, use an annotation for the VCFs' build, or realign or re-call on the annotation's build. Avoid lifting VCF calls over to another build, because gVCF reference blocks do not convert reliably. For lowercase bases, convert REF and ALT to uppercase:

```sh
bcftools view file.vcf.gz \
  | awk 'BEGIN {OFS = "\t"} /^#/ {print; next} {$4 = toupper($4); $5 = toupper($5); print}' \
  | bgzip > file.upper.vcf.gz
bcftools index -t file.upper.vcf.gz
```

!!! note "Changes coming"
    Issue #71 stops the run when a VCF's contig lengths belong to another build, records files of unknown build in `vcf.unknown_build_files`, stops when more than 1% of compared records have a REF mismatch (`--max-ref-mismatch`), and compares bases regardless of case. Update this entry when it closes.

## Few markers called with a variant-only VCF

**Symptom.** `markers.called` is far below the number of annotation sites on the chromosomes analysed. In `genotypeCallRateHomHetMiss.txt`, `Miss` is high and `Het` is higher than expected for every sample.

**Likely causes.**

- **The VCF has only variant sites.** Most joint-called and single-sample VCFs leave out sites where every sample matches the reference. Those sites have no call for anyone, and the run drops them.
- **The filters remove many calls.** `--min-dp` and `--min-gq` are tuned for 30x WGS.
- **Some chromosomes have no records**, for example an exome VCF or a VCF split by chromosome with a file left out.

**How to tell them apart.**

- `vcf.block_sites` is 0 and `markers.called` is close to `vcf.sites_called`: the VCF is variant-only.
- `vcf.failed_calls` is a large share of the calls (`vcf.sites_called` times the number of samples): the filters.
- `vcf.uncovered_chromosomes` is not empty, and the run printed a warning: missing chromosomes.

**What to do.** A variant-only VCF is the most common cause, and losing markers is the smaller problem. The markers left are those at which someone in the family carries the ALT allele, so the family's alleles look rarer than the population frequencies say, which can inflate LOD scores. Use per-sample gVCFs, or call at the panel sites, as [Linkage from WGS](wgs.md#getting-calls-at-every-panel-site) describes. If only a variant-only VCF called for the family alone is available, use `--absent-as-ref`, ideally with `--callable` BEDs. For low-coverage data, lower `--min-dp` rather than turning the filters off.

## Many imputed reference calls

**Symptom.** With `--absent-as-ref`, `vcf.imputed_ref` is a large share of all calls, or one sample in `vcf.imputed_ref_per_sample` has many more than its relatives.

**Likely causes.**

- **Expected filling.** In a variant-only VCF called for one family, most panel sites are absent because everyone is homozygous reference. Imputed calls can then be most of the calls.
- **A cohort VCF.** In a VCF of many samples, an absent panel site is almost always a coverage gap or a filtered record, not a reference call. The run warns, and `vcf.cohort_files` lists such files.
- **One sample in a separate VCF, or with different coverage.** A sample in its own variant-only file has fewer records nearby, and the window rule fills around them all the same. A sample sequenced deeper or with a different pipeline may also differ from its relatives.

**How to tell them apart.** Divide each sample's `vcf.imputed_ref_per_sample` by `markers.called` and compare across the family. Similar fractions in a family VCF are expected. If one sample stands out, check whether it is in a different file (`vcfs` in `run.json`) and whether its `MendelErrorsPerSample.txt` rate is also raised. Wrong reference calls in a child produce Mendel errors when a parent is homozygous for the ALT allele, but not when they agree with the rest of the family.

**What to do.** Do not use `--absent-as-ref` on cohort VCFs; re-genotype the family at the panel sites instead. For a family VCF, give `--callable` BEDs (for example from `mosdepth`) so that sites are filled only where the sample had coverage, or lower `--absent-window`. See [`--absent-as-ref`, when re-genotyping is not possible](wgs.md#-absent-as-ref-when-re-genotyping-is-not-possible).

## Gaps in `missingMarkers.txt`

**Symptom.** `missingMarkers.txt` shows empty bins (a chromosome number run into the next line, such as `1chr1 bin ...`) or bins with the note `There is no marker in this bin with distance from previous SNP greater than or equal to ...`. `SNP_SelectedCountPerChromosome.txt` shows fewer markers than the chromosome length in cM divided by `--binsize`.

**Likely causes.**

- **Regions without panel markers**: centromeres, the short arms of the acrocentric chromosomes (13, 14, 15, 21, 22), large heterochromatic blocks and segmental duplications. Some empty bins are normal.
- **Recombination hotspots.** A 0.3 cM bin across a hotspot can span only a few kilobases and hold no marker.
- **Markers removed by the run**: no call in any sample, a Mendel error under `--mendel removeSNPs`, or `--wfhbs` removal. `--wfhbs` removes many markers when calls are sparse.
- **A note about distance, not an empty bin.** The bin has candidates, but all of them are closer than `min_dist` to the marker selected in the previous bin.
- **Missing or decreasing genetic positions in a hand-made annotation.** A marker without a cM value is treated as being at 0 cM.

**How to tell them apart.** Remember that each bin label is one bin width ahead of the interval its candidates come from. Find the interval in `orderedSNPs.txt`, which lists every marker available for selection with its cM and bp. If the annotation has no sites there either, the gap is in the panel. If the annotation has sites but `orderedSNPs.txt` does not, the run removed them: compare `markers.called`, `markers.after_mendel` and `markers.after_wfhbs` in `run.json`, and look the region up in `MendelErrors.txt`. A cluster of Mendel errors in one region often marks a structural variant or a segmental duplication rather than a pedigree problem.

**What to do.** Gaps in the panel cannot be filled from these data. MERLIN treats the positions of the markers on either side as given, so a gap of a few cM costs some information but does not bias the result. If many bins are lost to the distance note, a smaller `--min-dist` lets the walk recover. If `--wfhbs` removed many markers, consider running without it.

!!! note "Changes coming"
    Issue #73 stops the run when a marker has no genetic position, or when positions decrease along a chromosome. Update this entry when it closes.

## MERLIN reports unlikely genotypes

**Symptom.** The error check in the `.in` scripts (`merlin --error` or `minx --error`) writes a `.err` file listing unlikely genotypes by family, individual and marker, and `pedwipe` removes them.

**Likely causes.**

- **Genotyping errors that are consistent with Mendelian inheritance**, which the Mendel check cannot see. A common one is a heterozygote called homozygous because one allele was missed at low depth, or a low-depth reference block called homozygous reference.
- **A wrong map**: markers out of order, or a genetic position that is wrong for its physical position. Both create apparent double recombinants.
- **A wrong individual**, such as a sample swap between siblings, which the Mendel check does not detect when parents are not genotyped.
- **A structural variant or segmental duplication** that gives wrong calls at a few neighbouring markers in every carrier.

**How to tell them apart.** Count the unlikely genotypes per individual and per marker in the `.err` file.

- A few per individual per chromosome, scattered: normal genotyping error. The scripts already remove them.
- Many in one individual, spread across chromosomes: that individual's calls or identity. Check its depth and call rate, and the relatedness checks in [One individual has many Mendel errors](#one-individual-has-many-mendel-errors).
- Many at neighbouring markers in several individuals: a local problem with the region or the map. Look the markers up in `orderedSNPs.txt` and check their cM and bp order.

**What to do.** Keep the error check and `pedwipe` step in the scripts. For an individual with many unlikely genotypes, find the cause before analysing the family. Raising `--min-gq` removes more uncertain calls. If the calls come from DeepVariant gVCFs, see the note below.

!!! note "Changes coming"
    Issue #55 applies `--min-dp` to gVCF reference blocks that carry `FORMAT/MIN_DP` but no `FORMAT/DP`, as DeepVariant writes them. Today such blocks are not filtered on depth, so low-depth reference calls can reach MERLIN. Issue #73 stops the run on missing or decreasing genetic positions. Update this entry when those issues close.

## MERLIN runs out of memory or is too slow on a large pedigree

**Symptom.** MERLIN stops with an out-of-memory message, says it is skipping a family because it is too complex, or runs for days.

**Likely cause.** MERLIN computes exact likelihoods over every pattern of gene flow in the pedigree. The work grows roughly as 2<sup>2*n* − *f*</sup>, where *n* is the number of non-founders and *f* the number of founders. 2*n* − *f* is called the bit complexity. Founder-couple symmetries reduce it slightly. Each extra non-founder adds two bits, so it multiplies the work and the memory by about four. Most computers handle pedigrees up to about 20 to 25 bits, and MERLIN skips families above the limit set by its `--bits` option.

**How to tell.** Count the founders and non-founders of each family in `pedigree.txt`, including ungenotyped individuals, and work out 2*n* − *f*.

**What to do.** Try these steps in order.

1. **Remove individuals who carry no information.** Ungenotyped individuals with no genotyped descendants add bits but no information. Remove them from the pedigree before the run, or use MERLIN's `--trim`.
2. **Trade memory for time.** The scripts already pass `--megabytes:9999` and `--smallswap`. `--megabytes` caps the memory MERLIN uses for its inheritance trees; `--smallswap` and `--swap` keep less in memory at the cost of speed. Set `--megabytes` to the memory you actually have, so that MERLIN reports the problem instead of being killed by the system.
3. **Use fewer markers.** A larger `--binsize`, such as 0.5 or 1 cM, reduces memory and time roughly in proportion and loses little information for a large pedigree.
4. **Run chromosomes separately.** The per-chromosome `.in` scripts can run in parallel, each with its own memory.
5. **Split the pedigree.** Break it into sub-pedigrees that each stay under the limit, for example one branch per group of affected relatives, keeping the genotyped individuals that connect them. Each sub-pedigree must remain a valid pedigree, with both parents of every non-founder present. Run each sub-pedigree as its own family and add up the LOD scores. Do not put the same genotyped individual in two sub-pedigrees, because the sum would then count their data twice.
6. **Use a sampling method.** For pedigrees that cannot be split, programs that sample inheritance patterns rather than enumerate them, such as MORGAN, handle much larger pedigrees. `linkdatagen run` does not yet write their inputs.

## MINX reports errors on X

**Symptom.** MINX, run on `merlin_23_<stem>.*` or on the genome script's X files, stops with an error or reports many unlikely genotypes, while MERLIN runs cleanly on the autosomes.

**Likely causes.**

- **Missing or wrong sex codes.** MINX models males as hemizygous, so it needs the sex of every individual. An individual with sex 0, or a wrong sex, breaks the model.
- **Running MERLIN instead of MINX on X.** MERLIN treats male X calls as diploid homozygotes, which gives wrong results without an error.
- **Errors that are specific to X**, such as a non-paternity seen only through the father and daughter on X, or calling problems in X regions with high error rates.

**How to tell them apart.** Check that every individual in `pedigree.txt` has a sex of 1 or 2, and that the sex check passes (see [An individual fails the sex check](#an-individual-fails-the-sex-check)). Check that the command uses `minx`. Look at chromosome 23 in `MendelErrorsPerChromosome.txt` and compare its rate with the autosomes'. A much higher rate concentrated in one or two individuals points to those individuals.

The run already sets heterozygous male X calls to missing and drops the pseudoautosomal regions, so neither should reach MINX. If MINX still reports heterozygous males, the pedigree it reads is not the one the run used.

**What to do.** Fix the sex codes and rerun `linkdatagen run`, so that the sex check and the male X wiping use the corrected sexes. Use the `.in` scripts, which call `minx` for X. Note that the X genetic positions in the default GRCh38 annotation come from the female map, because X recombines only in females.

!!! note "Changes coming"
    Issue #69 adds an absolute sex check and warns about ungenotyped individuals of unknown sex when the run has X markers. Update this entry when it closes.

## All LOD scores are near 0

**Symptom.** The parametric LOD scores in the `.out` files, or in the table written by `--tabulate`, stay close to 0 along the whole genome, neither positive nor clearly negative.

**Likely causes.**

- **MERLIN did not find the trait.** The first field of `param.tbl` must match the trait name in the `.dat` file: `disease` in the per-chromosome files and `Disease` in the genome files.
- **Affection status is missing or miscoded.** MERLIN reads 1 as unaffected, 2 as affected, and 0 as unknown. Codes such as -9, or affection given only in another column, can leave everyone unknown.
- **The affected individuals are not genotyped**, so they contribute nothing.
- **The pedigree has little power.** A small family has a low ceiling on the LOD score, often below 1, whatever the markers. A score near 0 can be all the family can give.
- **The model does not fit**, for example a recessive model for a dominant trait. Under a wrong model, LOD scores tend towards 0 or below in every region.

**How to tell them apart.**

1. Check the affection column of `pedigree.txt` and the `Genotyped?` column for the affected individuals.
2. Run `pedstats -d <file>.dat -p <file>.ped` on the files given to MERLIN. It reports the number of affected, unaffected and unknown individuals in each family.
3. Compare the first field of each line of `param.tbl` with the `A` line of the `.dat` file.
4. Estimate the maximum LOD the pedigree can reach, for example by simulating markers linked to the trait with a program such as SLINK and analysing them with the same model.

**What to do.** Fix the trait name or affection codes and rerun the script in a fresh copy of the output directory, because the scripts replace the `.ped` and `.dat` files with wiped versions. If the pedigree simply has little power, a LOD near 0 is a true result: it neither supports nor excludes linkage. Try both a dominant and a recessive model by putting both on separate lines of `param.tbl`.

!!! note "Changes coming"
    Issue #70 checks the affection codes (0, 1 or 2 only) and warns about families whose affected members are all ungenotyped. Update this entry when it closes.
