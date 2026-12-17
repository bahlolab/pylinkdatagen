# Troubleshooting

This page is organised by symptom. Each entry lists the likely causes, a check that tells them apart, and what to do. The files and fields it mentions are described in [Outputs of `linkdatagen run`](outputs.md).

## No pedigree individual matches a VCF sample

With `--finalreport` the same stop and warnings say `FinalReport` in place of `VCF`; see [The run stops on Illumina FinalReports](#the-run-stops-on-illumina-finalreports).

**Symptom.** The run stops with `no pedigree individual matches a VCF sample name`, or with `<file>: none of the requested samples are in this file`. A milder form: the run finishes with warnings such as `2 affected individuals have no VCF sample and are untyped` or `1 VCF sample is not in the pedigree and is not used`, and `pedigree.txt` shows `No` in the `Genotyped?` column for someone who was sequenced.

**Likely causes.**

- The VCF sample names are not the pedigree IIDs. Sequencing pipelines often use laboratory or DNA numbers, or join the family and individual IDs, such as `FAM1_3`.
- A small difference in spelling: case, a suffix such as `_S1` or `-DNA`, or leading zeros.
- The pedigree columns are not what the run expects. The file must have six columns in the order FID, IID, father, mother, sex, affection.
- One of the `--vcf` files belongs to another family.

**How to tell them apart.** Read `sample_matching` in `run.json`. `sample_matching.unmatched_individuals` gives each pedigree individual without a VCF sample, with the sample name that the run looked for. `sample_matching.unused_vcf_samples` gives the VCF samples that no individual uses. Put the two lists side by side. If the names are related but differ, a rename is needed. If the run stopped before it wrote `run.json`, list the sample names of each file with `bcftools query -l file.vcf.gz`, and list the IIDs with `awk '{print $2}' family.ped`. If no name in a file appears in the pedigree, that file is the problem.

**What to do.** Write a `--sample-names` file with one line per individual, as `IID name` or `FID IID name`. Use the form with the family ID when two families reuse the same IIDs. See [Matching pedigree individuals to VCF samples](wgs.md#matching-pedigree-individuals-to-vcf-samples). After the run, make sure that `sample_matching.unmatched_individuals` holds only the individuals who were not sequenced. Also make sure that `sample_matching.families` shows at least two typed members and one typed affected member in each family. The run warns about a family that has fewer.

## The run stops on a pedigree or VCF input

**Symptom.** The run stops before it reads the genotypes, or while it reads them, with one of these messages:

- `pedigree individual <FID> <IID> has affection code <code>; codes must be 0 (unknown), 1 (unaffected) or 2 (affected), and missing must be written as 0 (not -9)`
- `sample <name> has records at <chr>:<pos> in both <file 1> and <file 2>; give each sample's calls at a site in one VCF`
- `<N> of <M> annotation markers have no REF allele, so VCF genotypes cannot be matched to them`: the annotation was made for array data (for example by `annot convert-legacy`), or by hand, and some markers have no REF allele. Use an annotation with a REF allele at every marker for VCF input.
- `<annotation>: <marker> has no genetic position`, or `<marker> has a smaller genetic position than <marker>; cM values must not decrease along a chromosome`
- `--min-maf <x> and --max-maf <y> removed every annotation marker for the selected population; widen the range.` (with one option, only that option is named), or `Allele frequency out of 0 to 1 range: <value>` when `--min-maf` or `--max-maf` is given
- `the pedigree file name '<name>' cannot be used: ...`, when MERLIN output is on and the file name holds a space or another character outside unaccented (ASCII) letters, digits, `.`, `_` and `-`.

**Likely causes.**

- The pedigree uses PLINK's `-9` for a missing affection status, or another code.
- The same sample is in two VCFs that cover the same sites. This happens, for example, when a family VCF and a single-sample gVCF of one member are both given. A file given twice with `--vcf` does not cause this error: the run reads it once, prints a warning, and lists the repeat in `duplicate_vcfs`.
- A hand-made annotation has markers without a cM value, or cM values that are out of order along a chromosome.
- The minor allele frequency range given by `--min-maf` and `--max-maf` is too narrow for the `--pop` frequencies in the annotation, so no marker is left. Widen the range or check `--pop`.
- With `--min-maf` or `--max-maf`, a `--pop` frequency in the annotation is outside 0 to 1 or is not a number. Fix the annotation row.
- The pedigree file name is used in the names of the MERLIN files and in the generated MERLIN scripts, which remove and move files by name. A space, `*`, `;`, `$` or a non-ASCII letter in it would make those commands touch other files, so a run with MERLIN output stops before it writes anything. A run with `--prog plink` does not use the name and accepts any. The Perl LINKDATAGEN accepted such names (divergence 62).

**What to do.** Rename a pedigree file whose name holds anything but unaccented (ASCII) letters, digits, `.`, `_` and `-` (for example `study genome.ped` to `study_genome.ped`), and run again. Recode the affection column as 0, 1 or 2. Give each sample's calls at a site in one VCF. To combine a family VCF with a sample's gVCF, remove that sample from one of the files with `bcftools view -s ^<name>`. For the annotation, rebuild it with `linkdatagen annot build`, or fill in or correct the cM values.

## The run stops on Illumina FinalReports

**Symptom.** A run with `--finalreport` (see [Linkage from Illumina FinalReports](finalreport.md)) stops with one of these messages, or prints the warning at the end of the list:

- `give --vcf or --finalreport, not both`, or `give the genotypes: --vcf for VCFs or --finalreport for Illumina FinalReports`, or `--min-dp, ... only apply to --vcf`
- `no FinalReport files found at <path>; give a folder, a file or a file-name prefix, for files whose names contain 'FinalReport'`
- `no pedigree individual matches a FinalReport sample name; looked for <names>; the FinalReports have <names>`
- `<file 1> and <file 2> are all FinalReports of sample <name>`, or the warning `<n> FinalReports hold sample <name> ... none is used`
- `<n> FinalReports are not readable (<file>: <reason>; ...); fix or remove these files and run again`. The run stops on any unreadable file, because the file may hold individuals that matter. Move a stray file out of the folder, or fix it. Reasons include no `[Data]` section, no data rows, damaged compressed data, a `[Data]` section that is not tab-separated (export tab-separated text from GenomeStudio), a SNP name that appears twice for one sample (a project export without a `Sample ID` column, named after one sample), and missing columns (export the Top-strand alleles, `Allele1 - Top` and `Allele2 - Top`, with `SNP Name`; an export with only AB or Forward alleles is not read).
- `sample <name> in <file> has no SNP names like rs123 (the reader keeps only rs names)`. The sample has no rs-named SNPs, as with names like `GSA-rs123`.
- `no SNP is reported by every sample`. With `--common-snps`, the samples report disjoint sets of SNPs, so the files come from different chips or exports.
- The warning `<n> SNPs have an insertion or deletion call in some sample and were left out for every sample`
- `Samples have different sets of SNPs. Check before proceeding, or give --common-snps to keep the SNPs that every sample reports.`
- `no SNP in the FinalReports is in the annotation; check that the annotation is for the same chip`
- `no annotation site has a genotype call in the FinalReports`
- `--min-maf <x> and --max-maf <y> removed every annotation marker for the selected population; widen the range.` (with one option, only that option is named)
- The warning `<file> is probably not on the annotation's build (GRCh37): <p>% of <n> SNPs agree with the annotation's positions`, or `<k> FinalReports are probably not on the annotation's build`, which names the file with the lowest share. The run goes on.
- `<annotation> is a version-2 annotation of a sequenced panel (its markers have reference and alternate alleles), which --finalreport cannot use`, `<annotation> is not an array annotation for --finalreport`, `SNP <name> (<a>/<b>) does not have A as its first Top-strand allele`, `Allele frequency out of 0 to 1 range`, or `the annotation has no population frequencies`
- The warning `<annotation>: <n> markers have an rsid that differs from their id (for example id <id>, rsid <rsid>), and plink.map prints the rsid. If this file came from annot convert-legacy in v0.1.0, convert it again with this version.`
- The warning `<n> FinalReport calls have alleles other than the annotation SNP's two and were set missing`, and the warnings for individuals without a FinalReport or FinalReports of people who are not in the pedigree.

**Likely causes.**

- The minor allele frequency range given by `--min-maf` and `--max-maf` is too narrow for the `--pop` frequencies in the annotation, so no marker is left. Widen the range or check `--pop`.
- Both or neither of `--vcf` and `--finalreport` were given, or an option that only reads VCFs came with `--finalreport`.
- The path is not a folder, a FinalReport file or a prefix of file names that contain `FinalReport`, or the files have another extension than `.txt`, `.tsv`, `.gz` and `.bz2`.
- The `Sample ID` values are not the pedigree IIDs. GenomeStudio often writes a plate and well, or a laboratory number. If a file has no `Sample ID` column, the run uses its file name instead.
- Two files hold the same `Sample ID`: a file was copied, or one was exported under the wrong sample name. A file that holds several samples comes from a project-wide export.
- The files come from different chips or exports, so they report different SNPs. `--common-snps` keeps the SNPs that every sample reports and warns of the rest. If the samples share no SNP, it stops with `no SNP is reported by every sample`.
- A project export is truncated or damaged, for example a cut-off `.gz` file. The run stops and names the file, so that the individuals in it are not silently left untyped.
- The annotation is for another chip, or the calls are not on the Top strand. Calls that are not the SNP's two alleles then become missing, and the warning gives their count.
- A FinalReport was exported on another build than 37. This only warns, because calls are matched by SNP name and positions come from the annotation.
- The annotation is a version-2 file made for VCFs, such as one from `linkdatagen annot build`, or an Affymetrix or universal file. `--finalreport` reads the original Illumina annotation files and version-2 array annotations, which have no `ref` and `alt` alleles, such as the output of `linkdatagen annot convert-legacy`.
- A version-2 array annotation was converted by `linkdatagen annot convert-legacy` of v0.1.0, which kept the probe ID in `rsid`. `plink.map` prints `rsid`, so it names markers differently from the MERLIN files, which print `id`. The run goes on and warns once, naming one example, only for files that carry the converter's `##source_sha256` header line. Convert the original annotation again with this version.
- A version-2 array annotation was written by hand or by another tool, and a SNP does not have A as its first Top-strand allele (`G/A`, or `C/T`), a frequency is outside 0 to 1, or the file has no `##populations`. The run stops rather than swap frequencies or set calls missing. Write the file with `linkdatagen annot convert-legacy`, or fix the rows: the alleles are the Top-strand pair in alphabetical order, with A first, and the frequencies are those of allele B.

**How to tell them apart.** Read `sample_matching` and `finalreport` in `run.json`, after a run that gets as far as writing it. `sample_matching.unmatched_individuals` shows the names that the run looked for, and `sample_matching.unused_vcf_samples` shows the FinalReport samples that no individual used. For a build problem, `finalreport.position_agreement` is `null` when no file has `Chr` and `Position` columns, so the build was not compared, and a high `finalreport.absent_from_annotation` (which also counts SNPs that `--pop`, `--regions` or the filters left out of the annotation) or `finalreport.unrecoded_calls` points at the wrong annotation or strand. Open the first data lines of a file to see its `Sample ID` and alleles.

**What to do.** Give exactly one of `--vcf` and `--finalreport`, and drop the VCF-only options. Point `--finalreport` at the folder, or at a prefix that selects the right files, so that stray exports are left out. Write a `--sample-names` file with `IID name` lines when the sample IDs differ from the pedigree IIDs. Export the samples from the same project, in one file or several, with the same SNP content and Top-strand alleles. Use the annotation that matches the chip (`annot610.txt` for a 610 chip, or its conversion), not a panel annotation. Re-export the files on build 37 if the build is wrong.

## One individual has many Mendel errors

**Symptom.** In `MendelErrorsPerSample.txt`, one individual has a much higher `ME_Rate` than the rest of the family. In good 30x WGS data a correctly placed individual has well under 1 error per 1,000 calls.

**Likely causes.**

- **A sample swap or mislabelled sample.** The individual's DNA is someone else's, so many of its calls conflict with its parents.
- **A wrong relationship in the pedigree**, such as non-paternity, a half-sibling entered as a full sibling, or the wrong parent.
- **The wrong sex in the pedigree.** For anyone not recorded as female, heterozygous X calls are counted as errors. A female recorded as male gets one error for every heterozygous X call.
- **A poor-quality sample**: low depth, contamination, or a DNA sample from a cell line.

**How to tell them apart.**

1. Look at `Checks_Conducted`. If it says `chromosome X only`, every counted error is a heterozygous X call, which points to the recorded sex. Read `chrX_HetRatioPerSample.txt` (see the next entry).
2. Look at the individual's pairs in `relatedness.txt`, and at the relatedness warnings on the terminal. A pair with `Flagged` set to `Yes` names the relationship that is wrong. For example, a recorded parent and child with an `IBS0` well above 0.005 are not parent and child. An individual whose `Observed` value is `duplicate` with someone else is a sample in the wrong tube. The rule depends on the expected KING value, not the pedigree degree. Pairs recorded as parent and child or full siblings, pairs whose expected KING degree is duplicate, and pairs with pedigree kinship 0 (spouses, for example) get the strict rule, so a pair of spouses that shows a different degree and a kinship more than 0.03 from the expected value is flagged. Every other pair (distant relatives, and consanguineous pairs such as half-siblings who are also first cousins) is flagged when it looks like a duplicate or parent and child, or when its observed degree differs from the expected degree and its kinship is further from the expected KING value than the larger of 0.03 and a margin of 4 standard deviations of the spread of true relatives (0.063 at a pedigree kinship of 0.125, 0.050 at 0.0625, 0.032 at 0.0156). A grandparent and grandchild who look like third-degree relatives are therefore not flagged, because the genome share of distant relatives varies that much, but a swap with an unrelated sample is, for second-degree pairs and for first cousins with more than about 2,300 cM of coverage. The margin is widened when the pair's markers cover less than the whole genome, and the spread fit covers outbred relatives, so an inbred pair uses its pedigree kinship to size the margin. The price is that a recorded half-sibling or grandparent pair that is really a first-cousin or great-grandparent pair (0.0625 apart, inside the 0.063 margin) is not flagged. Pairs recorded as second cousins that are really first cousins are flagged only above an observed kinship of about 0.048 at whole-genome coverage and 0.062 at 1,750 cM, so about half are missed at low coverage. The 0.1% false-flag rate assumes dense data (WGS or a genome-wide array); a pair with few shared markers has more estimator noise and so more false flags. The check still catches sample swaps between close relatives, related spouses, hidden parent-offspring pairs (by IBS0), and pairs recorded as close but seen as unrelated.
3. Look at the individual's row in `genotypeCallRateHomHetMiss.txt`. A low `CalRate` or a `Het` far from its relatives' points to sample quality. A swapped sample usually has normal call rates.
4. Errors are counted in the child, not the parent. If every child of one father has a raised rate and the mother's other children do not, suspect the father.
5. If `relatedness.txt` gives `NA` for the pairs that matter, for example because the run used `--regions`, count errors per family with PLINK 1.9. Rerun with `--mendel keep`, so that no marker is removed, then run:

    ```sh
    plink --file run_keep/plink/plink --mendel --mendel-duos --out mendel
    ```

    `mendel.imendel` gives the errors that implicate each individual, counted within each trio or duo, so an individual can appear more than once, and `mendel.fmendel` gives the errors per nuclear family. Without `--mendel-duos`, PLINK does not consider children with only one parent in the data. `plink.ped` leaves out individuals without genotypes, so PLINK treats a parent who was not sequenced as absent.

**What to do.** Fix the pedigree or the sample mapping and rerun. Do not lower `--min-dp` or `--min-gq`, and do not switch to `--mendel removeGPF`, to make the errors go away. A swapped or misplaced individual gives false recombinations in every region and can hide true linkage. To stop the run on a flagged pair instead of warning, use `--relatedness-check fail`.

## An individual fails the sex check

**Symptom.** A warning from the absolute check, such as `Individual FAM1 3 fails the sex check: recorded as male but X heterozygosity suggests female (X heterozygosity 0.812 times autosomal). Please check your data.` Or a warning from the Perl-compatible check, such as `Individual FAM1 3 seems unlikely to have the recorded sex (X heterozygosity z-score -6.10). Please check your data.` Under `--sex-check fail` the run stops with the message.

**Likely causes.**

- The sex in the pedigree is wrong.
- The sample belongs to someone else (a swap).
- A sex chromosome aneuploidy or mosaicism, such as XXY or 45,X.
- The caller did not know the sex. A male called as diploid on X has scattered heterozygous calls at artefacts; a female called as haploid has no heterozygous X calls at all.

**How to tell them apart.** Read the individual's row in `chrX_HetRatioPerSample.txt`. `HetRatioX` is X heterozygosity divided by autosomal heterozygosity, so it depends little on the calling route. A male is near 0, and a female is usually between about 0.6 and 1.

- A recorded male with `InferredSex` `female`: probably a female, or XXY. Look at the coverage of chrY in the alignment, for example with `samtools idxstats`. A female has far fewer reads on chrY than a male.
- A recorded female with `InferredSex` `male`: probably a male, or the caller treated her as haploid. Look at the X genotypes in her VCF record. Haploid `GT` values (`0` or `1` instead of `0/1`) mean that the caller was given the wrong sex.
- `InferredSex` `ambiguous`, between 0.2 and 0.4: a contaminated or mixed sample, a sex chromosome aneuploidy or mosaic, or a male whose X calls are diploid. Look at the individual's call rate and Mendel errors as well.
- `Flag` starts with `recorded sex is unknown`: the pedigree has sex 0 for this individual. The message gives the inferred sex, if there is one.
- `Flag` starts with `not checked`: the individual has fewer than 500 X calls or fewer than 1,000 autosomal calls, for example because `--regions` kept only part of X.

The z-score in `chrX_HetRatePerSample.txt` is relative to the other individuals of the same recorded sex in the run, so it has little power in a small family. With a single genotyped male, his z-score is always 0. A mislabelled individual also pulls the mean of their group towards themself. The absolute check does not depend on the rest of the family.

**What to do.** Correct the pedigree, or the caller's sex file, and rerun. With `--sex-check fail`, the run stops instead of warning, which suits pipelines. Use `--sex-check off` only when you know the reason, for example a confirmed aneuploidy. Under `off` the run neither warns nor stops on either check, though it still writes the z-scores it can compute.

## An individual of unknown sex is in the run

**Symptom.** A warning such as `Individual FAM1 14 fails the sex check: recorded sex is unknown; X heterozygosity suggests male (X heterozygosity 0.000 times autosomal). Please check your data.` Under `--sex-check fail` the run stops with the same message. In `run.json`, `x_masked` lists the individual.

**Likely causes.** The pedigree has sex 0 for a genotyped individual, and the run has X markers.

**How to tell them apart.** The message gives the sex that the X heterozygosity suggests, if it can tell. A ratio near 0 suggests a male, and a ratio above 0.4 a female. The row in `chrX_HetRatioPerSample.txt` has the numbers behind it.

**What to do.** Set the sex in the pedigree and rerun. Under `warn`, the run sets that individual's X calls to missing before the Mendel check and in every output, so that a male is not checked as a female and no X marker is removed because of him. His X data are then not used. Under `off`, the individual is checked as a female. A female of unknown sex is treated the same way under `warn`. The run does not set the sex from the ratio.

Masking can leave nothing to analyse. If every call in the run was an X call of an individual of unknown sex, for example with `--regions X` and no other typed member, the run stops with `Every genotype call is on chromosome X and belongs to an individual of unknown sex, whose X calls are set missing:` followed by the family and individual IDs. If only some individuals lose all their calls this way, the run warns `No calls are left for` followed by their IDs. In both cases, set their sex in the PED file, or use `--sex-check off` to keep their X calls.

## The sex check cannot be computed

**Symptom.** Under `--sex-check warn`, a warning that `The X heterozygosity z-score check cannot be computed: Every genotyped female is heterozygous at every X SNP; the sex check cannot be computed. Please check your data.` Under `--sex-check fail`, the run stops with `Every genotyped female is heterozygous at every X SNP; the sex check cannot be computed. Please check your data.` The message can say `male` instead of `female`.

**Likely causes.** Every genotyped individual of that sex is heterozygous at every X marker the run uses. This happens with a very small number of X markers, or with a female-only call set that has only variant sites. It can also point to X calls that are wrong for the whole sex, such as males called as diploid.

**How to tell them apart.** Read `chrX_HetRatePerSample.txt` and look at `ProHetX` for that sex. If it is 1 for everyone, read `XCalls` in `chrX_HetRatioPerSample.txt` to see how many X calls each individual has.

**What to do.** Check the X calls and the sex codes. To carry on with the check skipped, use `--sex-check warn`, which only warns, or `--sex-check off`, which neither warns nor stops on them. Under `warn` and `off`, the other sex is still scored, and the cells of the sex that cannot be scored are `na`. The absolute sex check does not depend on the z-scores and still runs under `warn`.

## The VCFs and the annotation are on different builds

**Symptom.** The run stops with `<file>: its contig lengths match GRCh37, but the annotation is GRCh38; use VCFs and an annotation on the same build`. Or it stops with `<file>: <n> of <m> SNP and one-base reference records at annotation sites (<x>%) have a REF base differing from the annotation, more than 1.0%. If the VCF was exported from PLINK, its REF base is usually wrong, and raising --max-ref-mismatch would give wrong calls; see the PLINK data page in the documentation. Otherwise check that the VCFs and the annotation are on the same build, or raise --max-ref-mismatch`. A milder form: the same REF message as a warning, because fewer than 1,000 records were compared, or a `vcf.ref_mismatch` in `run.json` above a handful.

**Likely causes.**

- The VCFs are on another build from the annotation, for example GRCh37 VCFs with a GRCh38 annotation.
- The VCFs use a different reference sequence on the same build. This gives only a few mismatches, well below the 1% limit.
- The VCF was exported from PLINK, which does not store the reference allele. This gives a large fraction of mismatches on the correct build.

**How to tell them apart.** A header line `##source=PLINK...` (the version text differs between PLINK versions) shows only that the file came through PLINK. The `INFO/PR` flag on records marks a REF that is still provisional, which is the PLINK case (see [PLINK data](plink.md)). A PLINK export can also be on the wrong build, so check the build as well. The contig-length error is certain: the VCF header gives the lengths of another build. For the REF error, the message gives the fraction. A wrong build gives a large fraction, often above 10%, because most panel positions hold a different base. A fraction well below 0.1% is normal. The run compares bases without regard to case, so the lowercase bases of a soft-masked reference do not count as mismatches.

Files listed in `vcf.unknown_build_files` have no contig lengths, or lengths that match neither GRCh37 nor GRCh38, so the run cannot test their build from the header. Read their contig lines with `bcftools view -h file.vcf.gz | grep '^##contig'`. Chromosome 1 is 248,956,422 bp in GRCh38 and 249,250,621 bp in GRCh37.

A wrong build is more serious for gVCFs than the mismatch count suggests. A reference block gives homozygous reference calls at every site it covers without a REF base to compare, so a gVCF on the wrong build gives many plausible but wrong calls. This is why the run stops instead of warning.

**What to do.** Use an annotation for the VCFs' build, or realign or re-call on the annotation's build. Do not lift gVCFs or sequencing calls over to another build, because gVCF reference blocks do not convert reliably. Lifting array data over is not tested, so use the annotation of the data's own build (see [PLINK data](plink.md)). Raise `--max-ref-mismatch` only when you know the reason for the mismatches and the build is correct.

**VCFs exported from PLINK.** PLINK does not store the reference allele, so a VCF exported from PLINK usually has the wrong REF base, at a fraction of sites far above the 1% limit, even on the correct build. Do not raise `--max-ref-mismatch` for it, because that gives wrong calls with no message. Export it again with `plink2 --ref-from-fa force --fa <reference.fa>`, from the PLINK files. See [PLINK data](plink.md).

## An index does not belong to its VCF

**Symptom.** The run stops with one of these messages, each ending with `Index the file again (...) and rerun`.

- `<file>: its index does not give the file's first record (<contig>:<pos>), so it probably does not belong to the file`
- `<file>: its index lists <contig> but the file has no record there, so it probably does not belong to the file`
- `<file>: its index cannot be loaded`
- `<file>: reading <contig> through its index failed (<reason>)`

A different message, `<file>: reading <contig> failed (<reason>). A wrong index can be the cause, so try indexing the file again first`, means that the read failed after the first-record check passed. A wrong index can still be the cause, so index the file again first; if the same message comes back, the file itself may be damaged. Without these checks, a VCF with a wrong index gave no records, and the run ended with `no annotation site has a genotype call in the VCFs`. With one VCF per person, the calls of that person were lost with no message. A warning that `its index <file>.tbi is older than the file` may come first, before any file is read.

**What the checks cover.** For every indexed VCF or BCF, the run reads the first record of the file without the index and asks the index for it. It also stops when the index lists a contig that you asked for and the file gives no record on it; this second check needs the contig names, which a tabix index, and a CSI index of a bgzipped VCF, hold and a CSI index of a BCF does not. They do not catch every wrong index. For example, an index that returns the first record but is wrong later in the file, a BCF index of the right first record but the wrong later contigs, or the old index of a file with chr1 records only kept beside a new file with chr1 and chrX records and the same first record, can still lose calls with no message. In the last case the run does not fetch chrX, because the index does not list it, and only the older-index warning can show the problem. The sure fix after any change to a VCF or BCF is to index it again.

**Likely causes.**

- The file was rewritten, for example sorted, filtered or compressed again, and its `.tbi` or `.csi` index was kept from the old content, or the index of another file was copied beside it.
- The index file is damaged, for example cut short by a failed copy.
- For the warning alone: the file was downloaded or copied after its index, so a correct index has an earlier time.

**How to tell them apart.** The run reads the `.csi` index when both a `.csi` and a `.tbi` sit next to the file, so a fresh `.csi` beside an old `.tbi` gives no message. Compare the times with `ls -l file.vcf.gz*`. Run `bcftools index -s file.vcf.gz` to list the records the index holds on each contig, and compare it with `bcftools view -H file.vcf.gz | cut -f1 | uniq -c`. The times alone cannot settle it, because a stale index can be newer than its file.

**What to do.** For a bgzipped VCF, delete the old `.tbi` and `.csi` files and index again with `tabix -f -p vcf file.vcf.gz`, or `bcftools index -f -t file.vcf.gz` for a `.tbi` index. For a BCF, run `bcftools index -f file.bcf`. A warning alone can be ignored when you know the index is correct.

## `--absent-as-ref` is used with a gVCF

**Symptom.** The run stops with `<file>: this is a gVCF (a record has a <NON_REF> or <*> ALT, or is a reference block with INFO/END), so --absent-as-ref cannot be used with it. A gap between gVCF records means no coverage, so it cannot be filled as reference. Run without --absent-as-ref, which reads the reference blocks.`

**Likely causes.**

- A per-sample gVCF, such as GATK `-ERC GVCF`, DeepVariant `--output_gvcf`, DRAGEN output or a Strelka2 `genome.vcf`, was given with `--vcf` while `--absent-as-ref` was on.
- Several gVCFs were merged (GATK `CombineGVCFs` or `bcftools merge -g`) but not genotyped, so the merged file still has reference blocks.

**How to tell them apart.** The run recognises a gVCF from its records only: a record with a `<NON_REF>` or `<*>` ALT allele, or a reference-only record (ALT `.`) with an `INFO/END` past its position. Header lines such as `##GVCFBlock` or `##ALT=<ID=NON_REF>` do not count, because joint-genotyped VCFs and `bcftools call` output keep them. Find the first such record with `bcftools view -H -i 'ALT="<NON_REF>" || ALT="<*>" || (ALT="." && INFO/END>POS)' file.vcf.gz | head -n 1`. Only records on the annotation's chromosomes count.

The check does not catch an all-sites VCF without blocks, such as `bcftools call -m` output without `-v`, which writes ALT `.` at each covered site. A site without a record in such a file was not covered either, so do not use `--absent-as-ref` with it.

**What to do.** Rerun without `--absent-as-ref`. A gVCF has reference blocks over the covered regions, so a site without a record is left missing because it was not covered, which is the correct result. Use `--absent-as-ref` only for a variant-only VCF joint-called for the family.

## Few markers called with a variant-only VCF

**Symptom.** `markers.called` is far below the number of annotation sites on the chromosomes analysed. In `genotypeCallRateHomHetMiss.txt`, `Miss` is high and `Het` is higher than expected for every sample.

**Likely causes.**

- **The VCF has only variant sites.** Most joint-called and single-sample VCFs leave out sites where every sample matches the reference. Those sites have no call for anyone, and the run drops them.
- **The filters remove many calls.** `--min-dp` and `--min-gq` are tuned for 30x WGS.
- **Some chromosomes have no records**, for example an exome VCF or a VCF split by chromosome with a file left out.

**How to tell them apart.**

- `vcf.block_sites` is 0, and `population_fit.coverage` in `run.json` is low for every fitted individual: the VCFs are variant-only. The `status` column of `populationFit.txt` then says `not reliable: low call coverage`. With a single joint-called VCF, `markers.called` is also close to `vcf.sites_called`. With one VCF per sample this comparison does not work, because `vcf.sites_called` adds up the records of all files.
- `vcf.failed_calls` is a large share of the calls (`vcf.sites_called` times the number of samples): the filters.
- `vcf.uncovered_chromosomes` is not empty, and the run printed a warning: missing chromosomes.

**What to do.** A variant-only VCF is the most common cause, and losing markers is the smaller problem. The markers left are those at which someone in the family carries the ALT allele, so the family's alleles look rarer than the population frequencies say, which can inflate LOD scores. Use per-sample gVCFs, or call at the panel sites, as [Linkage from WGS](wgs.md#getting-calls-at-every-panel-site) describes. If only a variant-only VCF called for the family alone is available, use `--absent-as-ref`, ideally with `--callable` BEDs. For low-coverage data, lower `--min-dp` rather than turning the filters off.

## The population tests are not reliable

The run prints `Warning: the population tests are not reliable: low call coverage (...)`, and `population_test_note` in `run.json` has the same text.

**Cause.** `--pop-het-test` and `--best-pop-test` count only the markers where an individual has a call. On a variant-only VCF the calls are mostly at sites where someone carries the ALT allele, and almost none are homozygous for the reference, so the chi-squares are large and the `BEST` column can name any population. The warning names each genotyped individual called at fewer than 0.8 of the usable autosomal sites, measured on the calls the tests use. It uses the threshold behind `not reliable: low call coverage` in `populationFit.txt`, but covers every genotyped individual, not only the founders that the fit uses.

**What to do.** Use per-sample gVCFs, an all-sites VCF or `--absent-as-ref`, as [Linkage from WGS](wgs.md#getting-calls-at-every-panel-site) describes, and read the tables again. On array data this status is expected, because a chip covers a few percent of the panel sites, and `--absent-as-ref` is not a fix there, because it fills sites that the chip never typed (see [PLINK data](plink.md#what-to-expect-on-array-data)). When only one or two individuals are named, a poor sample is the likely cause, and those individuals' values are the ones to distrust.

## Many imputed reference calls

**Symptom.** With `--absent-as-ref`, `vcf.imputed_ref` is a large share of all calls, or one sample in `vcf.imputed_ref_per_sample` has many more than its relatives.

**Likely causes.**

- **Expected filling.** In a variant-only VCF called for one family, most panel sites are absent because everyone is homozygous reference. Imputed calls can then be most of the calls.
- **A cohort VCF.** In a VCF of many samples, an absent panel site is almost always a coverage gap or a filtered record, not a reference call. The run warns, and `vcf.cohort_files` lists such files.
- **One sample in a separate VCF, or with different coverage.** A sample in its own variant-only file has fewer records nearby, and the window rule fills around them all the same. A sample sequenced deeper or with a different pipeline may also differ from its relatives.

**How to tell them apart.** Divide each sample's `vcf.imputed_ref_per_sample` by `markers.called` and compare across the family. Similar fractions in a family VCF are expected. If one sample stands out, check whether it is in a different file (`vcfs` in `run.json`) and whether its `MendelErrorsPerSample.txt` rate is also raised. Wrong reference calls in a child produce Mendel errors when a parent is homozygous for the ALT allele, but not when they agree with the rest of the family.

**What to do.** Do not use `--absent-as-ref` on cohort VCFs; re-genotype the family at the panel sites instead. For a family VCF, give `--callable` BEDs (for example from `mosdepth`) so that sites are filled only where the sample had coverage, or lower `--absent-window`. See [`--absent-as-ref`, when re-genotyping is not possible](wgs.md#-absent-as-ref-when-re-genotyping-is-not-possible).

## The chosen population fits the family poorly

**Symptom.** A warning such as `--pop CEU fits the founders worse than TSI: its mean log-likelihood per genotype is 0.031 lower (standard error 0.002; warning above 0.02). The run still uses CEU's frequencies; see populationFit.txt.`

**Likely causes.**

- The family's ancestry differs from the `--pop` population, for example a Middle Eastern family with European frequencies.
- The family has mixed ancestry, so no single population fits well.

**How to tell them apart.** Read `populationFit.txt`. If one population has a `gap` near 0 and a high `correlation`, it matches the family. If every population has a large `gap`, none of them matches. The warning appears only when the fit's `status` is `ok`. A variant-only VCF or a small `--regions` selection gives another status and no warning, so read the table in those runs too.

**What to do.** Rerun with the best population. If no population fits, use frequencies from a reference panel that matches the family's ancestry. Wrong frequencies for untyped founders can inflate LOD scores. See [Population fit](wgs.md#population-fit).

## Gaps in `missingMarkers.txt`

**Symptom.** `missingMarkers.txt` shows empty bins (a chromosome number run into the next line, such as `1chr1 bin ...`) or bins with the note `There is no marker in this bin with distance from previous SNP greater than or equal to ...`. `SNP_SelectedCountPerChromosome.txt` shows fewer markers than the chromosome length in cM divided by `--binsize`.

**Likely causes.**

- **Regions without panel markers**: centromeres, the short arms of the acrocentric chromosomes (13, 14, 15, 21, 22), large heterochromatic blocks and segmental duplications. Some empty bins are normal.
- **Recombination hotspots.** A 0.3 cM bin across a hotspot can span only a few kilobases and hold no marker.
- **Markers removed by the run**: no call in any sample, a Mendel error under `--mendel removeSNPs`, or `--wfhbs` removal. `--wfhbs` removes many markers when calls are sparse.
- **A note about distance, not an empty bin.** The bin has candidates, but all of them are closer than `min_dist` to the marker selected in the previous bin.

**How to tell them apart.** Remember that each bin label is one bin width ahead of the interval its candidates come from. Find the interval in `orderedSNPs.txt`, which lists every marker available for selection with its cM and bp. If the annotation has no sites there either, the gap is in the panel. If the annotation has sites but `orderedSNPs.txt` does not, the run removed them: compare `markers.called`, `markers.after_mendel` and `markers.after_wfhbs` in `run.json`, and look the region up in `MendelErrors.txt`. A cluster of Mendel errors in one region often marks a structural variant or a segmental duplication rather than a pedigree problem.

**What to do.** Gaps in the panel cannot be filled from these data. MERLIN treats the positions of the markers on either side as given, so a gap of a few cM costs some information but does not bias the result. If many bins are lost to the distance note, a smaller `--min-dist` lets the walk recover. If `--wfhbs` removed many markers, consider running without it.

## MERLIN reports unlikely genotypes

**Symptom.** The error check in the `.in` scripts (`merlin --error` or `minx --error`) writes a `.err` file listing unlikely genotypes by family, individual and marker, and `pedwipe` removes them.

**Likely causes.**

- **Genotyping errors that are consistent with Mendelian inheritance**, which the Mendel check cannot see. A common one is a heterozygote called homozygous because one allele was missed at low depth.
- **A wrong map**: a genetic position that is wrong for its physical position, for example from a map on another build. This creates apparent double recombinants. The run stops on cM values that are missing or decrease along a chromosome, but it cannot detect positions that are in order and wrong.
- **A wrong individual that the relatedness check did not classify**, for example a pair with `NA` in `relatedness.txt` because they share too few markers.
- **A structural variant or segmental duplication** that gives wrong calls at a few neighbouring markers in every carrier.

**How to tell them apart.** Count the unlikely genotypes per individual and per marker in the `.err` file.

- A few per individual per chromosome, scattered: normal genotyping error. The scripts already remove them.
- Many in one individual, spread across chromosomes: that individual's calls or identity. Check its depth and call rate, and the relatedness checks in [One individual has many Mendel errors](#one-individual-has-many-mendel-errors).
- Many at neighbouring markers in several individuals: a local problem with the region or the map. Look the markers up in `orderedSNPs.txt` and check their cM and bp order.

**What to do.** Keep the error check and `pedwipe` step in the scripts. For an individual with many unlikely genotypes, find the cause before analysing the family. Raising `--min-gq` or `--min-dp` removes more uncertain calls. `--min-dp` also applies to gVCF reference blocks, through `FORMAT/MIN_DP` when a block has no `FORMAT/DP`.

## MERLIN runs out of memory or is too slow on a large pedigree

**Symptom.** MERLIN stops with an out-of-memory message, prints `SKIPPED: Maximum complexity set at 24 bits` under a family, or runs for days.

**Likely cause.** MERLIN computes exact likelihoods over every pattern of gene flow in the pedigree. The work grows roughly as 2<sup>2*n* − *f*</sup>, where *n* is the number of non-founders and *f* the number of founders. 2*n* − *f* is called the bit complexity. Founder-couple symmetries reduce it slightly. Each extra non-founder adds two bits, so it multiplies the work and the memory by about four. Most computers handle pedigrees up to about 20 to 25 bits. MERLIN skips families above 24 bits by default, and `--bits:<n>` sets another limit. MINX counts fewer bits for the same pedigree, because a father passes his only X to every daughter.

`linkdatagen run` always records the count of every family under `merlin_bits` in `run.json`, and prints `Warning: family <id> needs up to <n> bits` for each family above 24 bits when MERLIN output is requested. The count is 2*n* − *f* on the autosomal pedigree, where *f* counts only founders who have a child in the family, because MERLIN does not subtract a bit for a childless founder. It is an upper bound. In a family of more than two generations, MERLIN 1.1.2 reports one bit fewer for each founder couple, so a family a few bits above 24 by this count can still run. The warning is printed only when the run writes MERLIN files for an autosome, and it does not allow for MINX counting fewer bits on X.

**How to tell.** Look for the run's warning, or read `merlin_bits` in `run.json`. To count by hand, count the founders who have children and the non-founders of each family in `pedigree.txt`, including ungenotyped individuals, and work out 2*n* − *f*. For each family it skips, MERLIN prints a line such as `Family: T6 - Founders: 8 - Descendants: 18 - Bits: 27` with the bit count it used.

**What to do.** Try these steps in order.

1. **Remove individuals who carry no information.** Ungenotyped individuals with no genotyped descendants add bits but no information. Remove them from the pedigree before the run, or use MERLIN's `--trim`.
2. **Trade memory for time.** The scripts already pass `--megabytes:9999` and `--smallswap`. `--megabytes:<n>` tells MERLIN not to allocate more than *n* megabytes. `--swap` uses a swap file to reduce memory use. `--smallswap` manages the swap files in a way that saves disk space. The manual spells it `--smallSwap`, but MERLIN matches option names without regard to case. Set `--megabytes` to the memory you actually have, so that MERLIN reports the problem instead of being killed by the system.
3. **Use fewer markers.** A larger `--binsize`, such as 0.5 or 1 cM, reduces memory and time roughly in proportion and loses little information for a large pedigree.
4. **Run chromosomes separately.** The per-chromosome `.in` scripts can run in parallel in one folder, each with its own memory, because each runs its error check in a folder of its own and only reads `param.tbl`. Give each process enough memory for its chromosome.
5. **Split the pedigree.** Break it into sub-pedigrees that each stay under the limit, for example one branch per group of affected relatives, keeping the genotyped individuals that connect them. Each sub-pedigree must remain a valid pedigree, with both parents of every non-founder present. Run each sub-pedigree as its own family and add up the LOD scores. Do not put the same genotyped individual in two sub-pedigrees, because the sum would then count their data twice.
6. **Use a sampling method.** For pedigrees that cannot be split, programs that sample inheritance patterns rather than enumerate them, such as MORGAN, handle much larger pedigrees. `linkdatagen run` does not yet write their inputs.

## The error check of a MERLIN script stops with "command not found"

**Symptom.** A generated `.in` script stops at its error check with `merlin: command not found`, `minx: command not found` or `pedwipe: command not found`. In a chromosome script this is the fourth line (the first three are `ls`, `rm -rf` and `mkdir`). In the genome script it is the fourth line for the autosomes, and the X check comes later. Run without `-e`, the script goes on and both `mv` lines fail. A chromosome script then runs its analysis on the genotypes that were not wiped. The genome script runs its analysis on the `merlin_*_wiped_*` files, which are then missing, or are old ones left by an earlier run.

**Likely cause.** Each script runs the error check and pedwipe inside a subfolder of the run folder (`wipe_<prefix>`). A `PATH` entry that is relative, or is `.`, points to another folder from there. This happens, for example, with `PATH=../merlin/executables:$PATH`, or with the MERLIN programs copied into the run folder.

**What to do.** Put the folder with `merlin`, `minx` and `pedwipe` on the `PATH` by its full name, for example `export PATH="$HOME/merlin/executables:$PATH"`, and run the script again as `bash -e merlin_<chr>_<stem>.in`. A leftover `wipe_...` folder from the failed run is removed by the next run.

## MINX reports errors on X

**Symptom.** MINX, run on `merlin_23_<stem>.*` or on the genome script's X files, stops with an error or reports many unlikely genotypes, while MERLIN runs cleanly on the autosomes.

**Likely causes.**

- **Missing or wrong sex codes.** MINX models males as hemizygous, so it needs the sex of every individual, genotyped or not. MINX analyses an individual with sex 0 as a female. For a male of unknown sex this loses information. The run does not check his X calls as a female: under the default `--sex-check warn` it sets them to missing and warns (see [An individual of unknown sex is in the run](#an-individual-of-unknown-sex-is-in-the-run)). Under `--sex-check off` the Mendel check treats him as a female and removes markers because of him.
- **Running MERLIN instead of MINX on X.** MERLIN reads a male's X call, written as a homozygote such as `2/2`, as two copies of the allele. A son then needs an allele from his father, so MERLIN skips markers where father and son differ as `[BAD INHERITANCE]` and analyses the others with the wrong model, which gives wrong LOD scores.
- **Errors that are specific to X**, such as a non-paternity seen only through the father and daughter on X, or calling problems in X regions with high error rates.

**How to tell them apart.** Make sure that every individual in `pedigree.txt` has a sex of 1 or 2, and that the sex check passes (see [An individual fails the sex check](#an-individual-fails-the-sex-check)). The run warns about each individual of unknown sex when it has X markers, genotyped or not. Make sure that the command uses `minx`. Look at chromosome 23 in `MendelErrorsPerChromosome.txt` and compare its rate with the autosomes'. A much higher rate concentrated in one or two individuals points to those individuals.

The run already sets heterozygous male X calls to missing and drops the pseudoautosomal regions (a [known limitation](wgs.md#known-limitation-the-x-pseudoautosomal-regions-are-dropped) for analyses of the tips of X), so neither should reach MINX. If MINX still reports heterozygous males, the pedigree it reads is not the one the run used.

**What to do.** Fix the sex codes and rerun `linkdatagen run`, so that the sex check and the male X wiping use the corrected sexes. Use the `.in` scripts, which call `minx` for X. Note that the X genetic positions in the default GRCh38 annotation come from the female map, because X recombines only in females.

## All LOD scores are near 0

**Symptom.** The parametric LOD scores in the `.out` files, or in the table written by `--tabulate`, stay close to 0 along the whole genome, neither positive nor clearly negative.

**Likely causes.**

- **MERLIN did not find the trait.** The first field of `param.tbl` must be the trait name in the `.dat` file. MERLIN ignores case, so `Disease` matches both the per-chromosome files (`disease`) and the genome files (`Disease`). Another name, such as `trait`, matches neither.
- **Affection status is missing.** MERLIN reads 1 as unaffected, 2 as affected, and 0 as unknown. The run stops on any other code, but a pedigree with 0 for everyone, or with affection given only in another file, leaves everyone unknown.
- **The affected individuals are not genotyped**, so they contribute nothing. The run warns about each affected individual without a VCF sample, and about each family with no typed affected member.
- **The pedigree has little power.** A small family has a low ceiling on the LOD score, often below 1, whatever the markers. A score near 0 can be all the family can give.
- **The model does not fit**, for example a recessive model for a dominant trait. Under a wrong model, LOD scores tend towards 0 or below in every region.

**How to tell them apart.**

1. Check the affection column of `pedigree.txt` and the `Genotyped?` column for the affected individuals.
2. Run `pedstats -d <file>.dat -p <file>.ped` on the files given to MERLIN. It validates the pair of files and prints a summary of them, which shows how many individuals are affected. For the X files (`merlin_23_*`), add `--chromosomeX`. Without it, pedstats treats X as an autosome and reports each hemizygous male as an error.
3. Compare the first field of each line of `param.tbl` with the `A` line of the `.dat` file.
4. Estimate the maximum LOD the pedigree can reach, for example by simulating markers linked to the trait with a program such as SLINK and analysing them with the same model.

**What to do.** If you fix the trait name, rerun the genome script as it is. Rerun a per-chromosome script only in a fresh copy of the output directory, because it replaced its `.ped` and `.dat` files with wiped versions. If you fix the affection codes, rerun `linkdatagen run`. If the pedigree simply has little power, a LOD near 0 is a true result: it neither supports nor excludes linkage. To run more than one model, put each model on its own line of `param.tbl`.
