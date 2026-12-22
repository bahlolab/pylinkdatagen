# Troubleshooting

Find the message or the problem that you see. [Outputs of `linkdatagen run`](outputs.md) describes the files and fields that this page names.

## No pedigree individual matches a VCF sample

The run stops if no name matches. If some names do not match, it warns and treats those individuals as untyped.

1. List the sample names with `bcftools query -l file.vcf.gz`, and compare them with the second column of the pedigree. After a finished run, you can compare `sample_matching.unmatched_individuals` and `sample_matching.unused_vcf_samples` in `run.json`.
2. If the names differ, write a [`--sample-names`](wgs.md#matching-pedigree-individuals-to-vcf-samples) file.
3. If a file has no sample from the pedigree, remove it from the command.

## MORGAN stops with "Too many marker positions"

**Symptom.** The run prints `Warning: MORGAN 2.9 reads at most 500 markers on a chromosome, and more were selected on 5 (656)`, and `lm_markers` stops on that chromosome with `Too many marker positions`.

**Cause.** The limit is set when MORGAN is built. The default selection of one marker in each 0.3 cM gives more than 500 markers on the larger chromosomes.

**Fix.** Select fewer markers with a larger `--binsize`. Or set `MAX_MARK` and `MAX_LOC` in `Headers/limdefs.h` of the MORGAN source to a larger value and build MORGAN again.

## MERLIN files are missing for a chromosome

**Symptom.** The run prints `Warning: no marker was selected on chromosome X, so its MERLIN files were not written` (or `chromosomes 5, 7 and X`), and the `merlin` folder has no `merlin_<chr>_<stem>.*` files for them. With `--prog morgan` the warning says "MERLIN and MORGAN files" and the `morgan` folder has no `morgan_<chr>_<stem>.*` files for them.

**Likely cause.** The chromosome has no selected marker. With `--regions` the warning names every chromosome that the regions name and that has no selected marker, including one that the annotation or the VCF never had. Without `--regions` it names a chromosome that had markers before selection and has none selected. Selection picks a marker only when its genetic position is at least `--min-dist` cM past the previous selected marker, and the first one counts from position 0 (a missing position counts as 0). So the cause without `--regions` is that every marker on the chromosome has a missing position or lies within `--min-dist` cM of the start of the map. With `--regions` the other causes apply too: the annotation or the VCF holds no marker there, or the filters or the Mendel check removed them all. MERLIN stops on a data file with no marker, so the files would not run.

**What to do.** Look at the per-chromosome tables `SNP_TotalCountPerChromosome.txt`, `SNP_SelectedCountPerChromosome.txt` and `missingMarkers.txt` beside `orderedSNPs.txt` to see where the markers went. The `markers` fields in `run.json` are genome-wide totals. If the chromosome should have markers, fix that step and run again. Otherwise ignore the warning. The genome files still hold every chromosome that has markers.

## The run stops on a pedigree or VCF input

| Message | What to do |
| --- | --- |
| `has affection code <code>` | Use 0 (unknown), 1 (unaffected) or 2 (affected). PLINK writes -9 for unknown, so change it to 0. |
| `has records at <chr>:<pos> in both <file 1> and <file 2>` | Remove the sample from one of the files with `bcftools view -s ^<name>`. |
| `annotation markers have no REF allele` | The annotation is for array data. Use one for sequencing data. |
| `has no genetic position` or `has a smaller genetic position than` | Correct the `cm` column, or build the annotation again. |
| `--sex-specific-map needs the columns cm_male and cm_female` | The annotation has no male or no female map column. Use a version-2 annotation with both columns, such as the deCODE 2019 annotations, or run without `--sex-specific-map`. |
| `has no male genetic position (cm_male)` or `has no female genetic position (cm_female)` | A selected autosomal marker has `NA` in that column, so MERLIN has no position for it. The message names the first such marker. Build the annotation again with a map that covers it, or run without `--sex-specific-map`. |
| `has a smaller female genetic position` or `has a smaller male genetic position` | The `cm_male` or `cm_female` value of a selected marker is below that of the marker before it on its chromosome, and MERLIN stops on a decreasing map. Correct the column, or run without `--sex-specific-map`. |
| `removed every annotation marker for the selected population` | Use a wider range for `--min-maf` and `--max-maf`. |
| `min_maf must be a number from 0 to 0.5`, `max_maf must be a number from 0 to 0.5` or `min_maf must be at most max_maf` | Give `--min-maf` and `--max-maf` values from 0 to 0.5, with the minimum not above the maximum. The message comes from a caller that builds the run settings in code. The command line reports the same mistakes as an option error. |
| `--morgan-penetrances needs 3 numbers from 0 to 1` or `--morgan-disease-freqs needs 2 numbers from 0 to 1` | Give the penetrances as three numbers and the trait allele frequencies as two, each from 0 to 1, separated by commas, for example `--morgan-penetrances 0.05,0.9,0.9`. |
| `individual <IID> is in families <A> and <B>, and MORGAN files name individuals without a family` | MORGAN files hold no family ID. Rename the individual in one family in the pedigree file, or leave out `--prog morgan`. |
| `individual <IID> has the character <c> in its name, which MORGAN cannot read` | A MORGAN name cannot hold a single or double quote, a hash mark or a comma. Rename the individual in the pedigree file, or leave out `--prog morgan`. |
| `individuals <IID> and <IID> have the same first 15 characters` | MORGAN keeps only the first 15 characters of a name. Rename one of them so that the names differ within those 15 characters, or leave out `--prog morgan`. |
| `Allele frequency out of 0 to 1 range` | Correct the frequency in the annotation. |
| `<file> line <n> has <k> entries instead of 6` | Line `<n>` of the pedigree file does not have the six columns FID, IID, PID, MID, sex and affection. Separate the columns with white space. Blank lines are skipped, and the line number counts newlines only. |
| `<file> line <n>: the 5th column of your pedfile` | Line `<n>` has a sex code other than 0 (unknown), 1 (male) or 2 (female). |
| `holds no individual` | The pedigree file is empty, or it has only a header or blank lines. Give a file with one row of the six pedigree columns for each individual. |
| `is not a readable VCF or BCF file` | The file is not a VCF or BCF, or it is empty, cut short or not readable. Read its header with `bcftools view -h <file>`. If that fails, write the file again. |
| `line <n> has <k> columns, but <m> are expected` or `the file is cut short or damaged` | The annotation file is not complete. Download or copy it again, and compare its SHA-256 checksum with the published one. |
| `the pedigree file name '<name>' cannot be used` | Rename the pedigree file. Use only unaccented letters, digits, `.`, `_` and `-` in its name. |

## The run stops on Illumina FinalReports

| Message | What to do |
| --- | --- |
| `no FinalReport files found at <path>` | Make sure that the file names contain `FinalReport` and end in `.txt`, `.tsv`, `.gz` or `.bz2`. |
| `no pedigree individual matches a FinalReport sample name` | Compare the `Sample ID` column with the pedigree, and write a `--sample-names` file. |
| `are all FinalReports of sample <name>` | Keep one file for the sample. To select files, give a prefix. |
| `FinalReports are not readable` | The message gives the reason for each file. Export the file again as tab-separated text with `SNP Name`, `Allele1 - Top` and `Allele2 - Top`, or move it out of the folder. |
| `has no SNP names like rs123` | Use an annotation from [`annot from-manifest`](cli/annot/from-manifest.md), which accepts other names. |
| `Samples have different sets of SNPs` | Give `--common-snps`. |
| `no SNP is reported by every sample` | The samples come from different chips. Analyse them separately. |
| `no SNP in the FinalReports is in the annotation` | Use the annotation for your chip. |
| `no annotation site has a genotype call in the FinalReports` | Every sample is missing at every annotation SNP. Check that the FinalReports are for the chip of the annotation and that the SNP names match. |
| `contains no usable SNPs for the selected population` | The annotation has a header line and no rows, or no row that has a position and a frequency for the `--pop` population. Use the annotation for your chip. |
| `has lines that end with CR only` | The annotation file uses old Mac line endings. Save it with LF or CRLF line endings. |
| `Input annotation file not recognised as valid` | The annotation file is empty or does not start with a header line. Use a file from the LINKDATAGEN annotation set or from [`annot convert-legacy`](cli/annot/convert-legacy.md). |
| `is a version-2 annotation of a sequenced panel` | Use an array annotation (see [What you need](finalreport.md#what-you-need)). |
| `does not have A as its first Top-strand allele` | Write the annotation with `annot convert-legacy` or `annot from-manifest`. |
| `alias names are the ID of another row or are listed under more than one marker` | The `aliases` column of the annotation is wrong. Build the annotation again with [`annot from-manifest`](cli/annot/from-manifest.md), or remove the column. |
| `has a topbot value of B` | A version-2 annotation must give Top-strand alleles. Complement the alleles of those rows and remove the `topbot` column. |
| `has fewer fields on line` | A legacy annotation row is short. Repair or remove that line of the file. |

Two warnings also need attention:

- `calls have alleles other than the annotation SNP's two`: if the count is high, the annotation is for another chip, or the calls are not on the Top strand.
- `is probably not on the annotation's build`: the results are still correct if the SNP names match, because the positions come from the annotation.

## One individual has many Mendel errors

In good 30x data, an individual has fewer than 1 error per 1,000 calls. A much higher `ME_Rate` in `MendelErrorsPerSample.txt` has one of these causes:

| What you see | Likely cause |
| --- | --- |
| A pair with this individual is flagged in `relatedness.txt` | A sample swap, or a wrong relationship in the pedigree |
| All children of one father have many errors, but their half-siblings do not | The wrong father |
| `Checks_Conducted` is `chromosome X only`, or the sex check fails | The wrong sex in the pedigree |
| A low `CalRate`, or a `Het` different from the relatives, in `genotypeCallRateHomHetMiss.txt` | A poor or contaminated sample |

Correct the pedigree or the sample names, and run again. Do not hide the errors with other filters or with `--mendel removeGPF`, because a wrong individual can hide true linkage.

The relatedness check allows for natural variation between distant relatives. It can therefore miss a wrong distant relationship, such as a first cousin recorded as a half-sibling.

If `relatedness.txt` gives `NA`, count the errors for each family with PLINK 1.9. First run with `--mendel keep`, and then run:

```sh
plink --file run_keep/plink/plink --mendel --mendel-duos --out mendel
```

## An individual fails the sex check

Look at the row in `chrX_HetRatioPerSample.txt`:

| What you see | Likely cause |
| --- | --- |
| Recorded male, inferred female | The wrong sex, a sample swap, or XXY |
| Recorded female, inferred male | The wrong sex, a sample swap, or a caller that used the wrong sex. In the last case, her X genotypes in the VCF are `0` or `1`, not `0/1`. |
| `ambiguous` | A contaminated sample, an unusual number of sex chromosomes, or a male with diploid calls on X |
| `not checked` | Too few calls |

To find the true sex, look at the number of reads on Y with `samtools idxstats`. Then correct the pedigree or the calls, and run again. Use `--sex-check off` only if you know the reason for the result.

## An individual of unknown sex is in the run

The pedigree has sex 0 for a genotyped individual. By default, the run sets the X calls of this individual to missing, and lists the individual in `x_masked` in `run.json`. The warning gives the sex that the genotypes suggest. Set the sex in the pedigree, and run again.

If only X calls were given, the run can stop because no calls are left. The solution is the same.

## The sex check cannot be computed

Every genotyped individual of one sex is heterozygous at every X marker. This usually means that there are very few X markers, or that the VCF has only variant sites. Look at `XCalls` in `chrX_HetRatioPerSample.txt`. If `--sex-check fail` stops the run and you know the reason, use `--sex-check warn`.

## The VCFs and the annotation are on different builds

The run stops if the contig lengths in the VCF header belong to another build, or if more than 1% of the REF bases differ from the annotation.

| What you see | Cause and solution |
| --- | --- |
| The message names two builds, or more than about 10% of the REF bases differ | The VCF is on another build. Use the annotation for that build. |
| The VCF comes from PLINK | PLINK does not record the reference allele. Export the data again, as [PLINK data](plink.md) describes. |
| The VCF comes from PLINK, and the plink2 log shows few "changed" or "validated" variants, or many records have `INFO/PR` | The PLINK alleles are on the wrong strand, for example the Illumina TOP strand, so `--ref-from-fa force` cannot repair them. Flip the alleles to the forward strand of the build before the export. |
| The VCF comes from a plink2 export made with `--fa` | The contig lengths in the header come from the FASTA file, so the build check does not test the `.bim` positions. Check that nearly all placed variants are "changed" or "validated" in the plink2 log. |
| Far fewer than 1% differ | This is normal. |

Do not lift calls over to another build. Raise `--max-ref-mismatch` only if you know the reason for the differences and the build is correct. A higher limit does not repair a wrong REF allele: the run never calls such a record, so those sites are lost. The calls that remain can still be wrong when the alleles are on the other strand or the build differs.

If `run.json` lists a file in `vcf.unknown_build_files`, look at its contig lengths with `bcftools view -h file.vcf.gz | grep '^##contig'`. Chromosome 1 has 248,956,422 bases in GRCh38 and 249,250,621 in GRCh37.

## `annot fetch` stops

| What you see | Cause and solution |
| --- | --- |
| "is not of the form 1.2.3" | The installed version is not a plain release number. Give a published tag with `--release`, for example `--release v0.3.0`. |
| "of the installed version is not published" | The installed version names a release that does not exist yet, for example between the release preparation and the release. Give the tag of a published release with `--release`, for example the one before. |
| "Cannot write to the cache folder" | The cache folder is not writable or the disk is full. `$PYLINKDATAGEN_CACHE` sets the folder, so point it at a folder that you can write to. |
| "Unknown annotation" | The name is not one of the release annotations. Run `linkdatagen annot fetch --list`. |
| "is not a release tag" | The `--release` value must look like `v0.3.0`. |
| "the server answered 404" | The release does not hold this file or does not exist. Check the tag with `--release`, and the names on the release page. |
| "Cannot download" with a network error | The computer cannot reach `github.com`, or the connection broke during the download. Run the command again first. Download the file and its `.sha256` file in a browser, check it with `shasum -a 256 -c`, and give the path to `--annot`. |
| "The SHA-256 ... is ..., but the release lists ..." | The download is damaged. The command removed it. Run the command again. |

## An index does not belong to its VCF

**Symptom.** The run stops with one of these messages, each ending with `Index the file again (...) and rerun`.

- `<file>: its index does not give the file's first record (<contig>:<pos>), so it probably does not belong to the file`
- `<file>: its index lists <contig> but the file has no record there, so it probably does not belong to the file`
- `<file>: its index counts <n> records on <contig> but <m> were read through it, so it probably does not belong to the file`
- `<file>: its index cannot be loaded`
- `<file>: reading <contig> through its index failed (<reason>)`

A different message, `<file>: reading <contig> failed (<reason>). A wrong index can be the cause, so try indexing the file again first`, means that the read failed after the first-record check passed. A wrong index can still be the cause, so index the file again first; if the same message comes back, the file itself may be damaged. Without these checks, a VCF with a wrong index gave no records, and the run ended with `no annotation site has a genotype call in the VCFs`. With one VCF per person, the calls of that person were lost with no message. A warning that `its index <file>.tbi is older than the file` may come first, before any file is read.

**What the checks cover.** For every indexed VCF or BCF, the run reads the first record of the file without the index and asks the index for it. It stops when the index lists a contig that you asked for and the file gives no record on it. For each contig that it reads, it also compares the number of records with the count that the index holds. A tabix index and a CSI index hold these counts, for a bgzipped VCF and for a BCF. A BCF index holds no names, so the run takes the contig of each count from the `IDX` values of the BCF header. An index that is wrong later in the file, or that gives the right first record but other contigs, therefore stops the run. The checks miss an index whose counts match by chance. They also miss the old index of a file with chr1 records only, kept beside a new file with the same chr1 records and new chrX records. The run then reads no chrX record, and only the older-index warning can show the problem. The sure fix after any change to a VCF or BCF is to index it again.

**Likely causes.**

- The file was rewritten, for example sorted, filtered or compressed again, and its `.tbi` or `.csi` index was kept from the old content, or the index of another file was copied beside it.
- The index file is damaged, for example cut short by a failed copy.
- For the warning alone: the file was downloaded or copied after its index, so a correct index has an earlier time.

**How to tell them apart.** The run reads the `.csi` index when both a `.csi` and a `.tbi` sit next to the file, so a fresh `.csi` beside an old `.tbi` gives no message. Compare the times with `ls -l file.vcf.gz*`. Run `bcftools index -s file.vcf.gz` to list the records the index holds on each contig, and compare it with `bcftools view -H file.vcf.gz | cut -f1 | uniq -c`. The times alone cannot settle it, because a stale index can be newer than its file.

**What to do.** For a bgzipped VCF, delete the old `.tbi` and `.csi` files and index again with `tabix -f -p vcf file.vcf.gz`, or `bcftools index -f -t file.vcf.gz` for a `.tbi` index. For a BCF, run `bcftools index -f file.bcf`. A warning alone can be ignored when you know the index is correct.

## `--absent-as-ref` is used with a gVCF

Run again without `--absent-as-ref`. A gVCF already records where the sample matches the reference, so a gap means that there was no coverage. This also applies to merged gVCFs that were not genotyped.

The run does not detect an all-sites VCF without reference blocks, such as the output of `bcftools call -m` without `-v`. Do not use `--absent-as-ref` with such a file.

## Few markers called with a variant-only VCF

| What you see in `run.json` | Cause |
| --- | --- |
| `vcf.block_sites` is 0, and `population_fit.coverage` is low | The VCF has only variant sites. |
| `vcf.failed_calls` is high | The filters remove many calls. For low-coverage data, use a lower `--min-dp`. |
| `vcf.uncovered_chromosomes` is not empty | A file is missing, or the VCF does not cover the whole genome. |

A variant-only VCF can increase LOD scores. [Getting calls at every panel site](wgs.md#getting-calls-at-every-panel-site) gives the solutions.

## The population tests are not reliable

`--pop-het-test` and `--best-pop-test` need calls where the individual matches the reference. The warning names the individuals with too few calls. If it names everyone, the VCF probably has only variant sites (see the entry above). If it names one or two individuals, their samples are probably poor. For array data, this warning is normal.

## Many imputed reference calls

In a variant-only VCF of one family, most of the calls can be imputed, and this is normal. It is a problem in two cases:

- `vcf.cohort_files` is not empty. The VCF has more than 100 samples, so most absent sites are gaps in coverage. Genotype the family again at the panel sites.
- One sample has many more imputed calls than its relatives in `vcf.imputed_ref_per_sample`. Look at its Mendel errors. Give a `--callable` BED file, or use a smaller `--absent-window`.

## The chosen population fits the family poorly

Read `populationFit.txt`. If one population has a `gap` near 0, run again with that population. If no population is close to the ancestry of the family, build an annotation with frequencies from a better panel. Wrong frequencies can increase LOD scores if founders are untyped.

## Gaps in `missingMarkers.txt`

Some gaps are normal, for example at centromeres and on the short arms of chromosomes 13, 14, 15, 21 and 22. A gap of a few cM loses some information but does not bias the result.

Each bin label is one bin width ahead of the markers that it describes. Look for the true interval in `orderedSNPs.txt`:

- If the annotation has no markers there, you cannot fill the gap.
- If the annotation has markers but `orderedSNPs.txt` does not, the run removed them. The `markers` fields in `run.json` show at which step.
- If `orderedSNPs.txt` has markers, they are too close to the previous marker. Use a smaller `--min-dist`.

With `--random-snp` the file lists only bins with no markers at all, so a bin skipped because of `--min-dist` does not show. Compare `orderedSNPs.txt` with `selectedSNPs.txt` to find such gaps.

## MERLIN reports unlikely genotypes

A few unlikely genotypes in each individual are normal, and the `.in` scripts remove them. If there are many, count them in the `.err` file:

- Many in one individual: look for a poor sample or a wrong relationship (see [One individual has many Mendel errors](#one-individual-has-many-mendel-errors)).
- Many at neighbouring markers in several individuals: the region has a structural variant, or the genetic map is wrong there.

## MERLIN runs out of memory or is too slow on a large pedigree

The work depends on the size of the family in bits, 2*n* − *f*, where *n* is the number of non-founders and *f* the number of founders with children in the family. Each extra non-founder multiplies the time and memory by about four. MERLIN skips families above 24 bits by default. `merlin_bits` in `run.json` gives an upper limit for each family.

Try these steps in order:

1. Remove ungenotyped individuals who have no genotyped descendants. They add no information.
2. If the family is only a few bits above 24, set a higher limit with `--bits`.
3. Set `--megabytes` to the memory that you have.
4. Use fewer markers, with a `--binsize` of 0.5 or 1.
5. Run the chromosomes in parallel. The per-chromosome scripts can run at the same time in one folder.
6. Split the family into parts, and add the LOD scores. Do not put a genotyped individual in two parts, because their data then count twice.
7. Use a program that samples inheritance patterns, such as MORGAN. `--prog morgan` writes input files for MORGAN 2.9 (see [MORGAN files](outputs.md#morgan-files)).

## The error check of a MERLIN script stops with "command not found"

**Symptom.** A generated `.in` script stops at its error check with `merlin: command not found`, `minx: command not found` or `pedwipe: command not found`. In a chromosome script this is the fourth line (the first three are `ls`, `rm -rf` and `mkdir`). In the genome script it is the fourth line for the autosomes, and the X check comes later. Run without `-e`, the script goes on and both `mv` lines fail. A chromosome script then runs its analysis on the genotypes that were not wiped. The genome script runs its analysis on the `merlin_*_wiped_*` files, which are then missing, or are old ones left by an earlier run.

**Likely cause.** Each script runs the error check and pedwipe inside a subfolder of the run folder (`wipe_<prefix>`). A `PATH` entry that is relative, or is `.`, points to another folder from there. This happens, for example, with `PATH=../merlin/executables:$PATH`, or with the MERLIN programs copied into the run folder.

**What to do.** Put the folder with `merlin`, `minx` and `pedwipe` on the `PATH` by its full name, for example `export PATH="$HOME/merlin/executables:$PATH"`, and run the script again as `bash -e merlin_<chr>_<stem>.in`. A leftover `wipe_...` folder from the failed run is removed by the next run.

## MINX reports errors on X

- Make sure that every individual in the pedigree has sex 1 or 2, also the ungenotyped ones. MINX analyses an unknown sex as female.
- Make sure that the command is `minx`, not `merlin`. MERLIN uses the wrong model for males on X.
- Look at chromosome 23 in `MendelErrorsPerChromosome.txt`. If its rate is much higher than on the autosomes, look for a wrong sex or a wrong father.

After you correct the pedigree, run `linkdatagen run` again.

## All LOD scores are near 0

| Cause | How to find it |
| --- | --- |
| MERLIN did not find the trait | The first field in `param.tbl` must be `Disease`. |
| The affection status is missing | The `AffStat` column of `pedigree.txt` is 0 for everyone. |
| The affected individuals are not genotyped | `Genotyped?` is `No` in `pedigree.txt`. |
| The model is wrong | Try another model, on its own line in `param.tbl`. |
| The family is too small | Simulate linked markers to find the highest LOD score that the family can reach. |

For a small family, a LOD score near 0 can be the true result.

To summarise the MERLIN files, run `pedstats -d <file>.dat -p <file>.ped`. For the X files, add `--chromosomeX`.

Before you run a per-chromosome script again, make a fresh copy of the output folder, because the script replaces its input files.

## `check` stops

| Message | What to do |
| --- | --- |
| `give --vcf or --finalreport, not both` | Check one kind of genotype file at a time. |
| `give the genotypes: --vcf for VCFs or --finalreport for Illumina FinalReports` | `linkdatagen check geno` needs one of the two options. |
