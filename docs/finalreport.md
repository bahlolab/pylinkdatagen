# Linkage from Illumina FinalReports

This page describes how to prepare Illumina SNP array genotypes for `linkdatagen run`. The array data come as GenomeStudio FinalReports, one text file per sample or one file for several samples, and the run reads them in place of VCFs. It reads FinalReports as r997 does with `-data i`, and then runs the same checks, Mendel handling, marker selection and writers as a run on VCFs.

## What you need

- A pedigree file with six columns (family ID, individual ID, father, mother, sex, affection status).
- FinalReports of the genotyped individuals, exported from GenomeStudio with the `Sample ID`, `SNP Name`, `Allele1 - Top` and `Allele2 - Top` columns. A file may hold one sample or several, as a project export does. The calls must be on the Top strand, which is the strand that the original LINKDATAGEN annotations use.
- An Illumina annotation from the original LINKDATAGEN (`annotIllumina/annot610.txt` and its siblings) that matches the chip, or the same annotation converted to version 2 with [`linkdatagen annot convert-legacy`](cli/annot/convert-legacy.md). Both forms work, and give the same markers and calls, except for rows whose `SNP_type` cannot be parsed as two bases (for example `D/I` or text). The original annotation keeps such a row, and a FinalReport call at it is counted in `finalreport.unrecoded_calls`. The converter drops the row, so the converted annotation does not have that SNP, and the call is counted in `finalreport.absent_from_annotation` instead. A `SNP_type` of two equal bases such as `G/G` is different: it stops the run with the original annotation, so the original annotation cannot be used with such a row, and the converter drops it. The original files are on genome build 37 (hg19), and they carry HapMap II genetic positions and frequencies for eleven HapMap populations.

  A version-2 file is taken as an array annotation when none of its markers has a reference or alternate allele (`ref` and `alt` are empty), which is how the converter writes it. A version-2 annotation of a sequenced panel, such as one made by `linkdatagen annot build`, has those alleles and is refused: use it with `--vcf`.
- A population for the allele frequencies, such as `CEU`. The annotation must have frequencies for it.

## Running it

Give the folder that holds the FinalReports, or a file-name prefix, to `--finalreport`:

```sh
linkdatagen run \
  --ped family.ped \
  --finalreport finalreports/ \
  --annot annotIllumina/annot610.txt \
  --pop CEU \
  --out run
```

`--finalreport` takes the place of `--vcf`, and the command stops if you give both or neither. A folder gives every file in it whose name contains `FinalReport`. A prefix, such as `finalreports/batch2_`, gives the files in that folder whose names start with it and contain `FinalReport`, like r997's `-callDir`, which does not need the word in the name. Only files that end in `.txt`, `.tsv`, `.gz` or `.bz2` are used. A single file name works too. A path that ends in `/` must be a folder that exists, or the run stops with `folder <path> does not exist`.

The options that only read VCFs (`--min-dp`, `--min-gq`, `--keep-filtered`, `--max-ref-mismatch`, `--absent-as-ref`, `--callable` and `--absent-window`) stop the run when they are given with `--finalreport`, because they would do nothing.

## How samples are matched

The run reads every file once, in full, and takes the sample names from the `Sample ID` column, wherever it is. A file may hold several samples, one after the other. If a file has no such column, it is one sample, named from the file name without its extension and without the word `FinalReport` and the separators around it, so `P1.FinalReport.txt` and `FinalReport_P1.txt` both give `P1`, and `Proj_FinalReport_1.txt` gives `Proj_1` (the word becomes one separator, and separators at the ends are trimmed). A file needs the columns `SNP Name`, `Allele1 - Top` and `Allele2 - Top`; one without them, such as an export with only AB or Forward alleles, is unreadable (r997 reads such a file by fixed column positions). The run keeps the calls only of the samples that the pedigree names, so a project file with many other samples costs little memory. A pedigree individual is genotyped when its IID is one of these names. If the names differ, give `--sample-names` with lines of `IID name` or `FID IID name`, exactly as for VCF samples (see [Matching pedigree individuals to samples](troubleshooting.md#no-pedigree-individual-matches-a-vcf-sample)).

The run prints the same warnings as it does for VCFs, worded for FinalReports: pedigree individuals without a FinalReport, FinalReports of people who are not in the pedigree, affected individuals with no calls, and families with too few typed members. `run.json` records the matching in `sample_matching`.

Each sample that the pedigree uses must come from exactly one file. If two files hold the same sample and a pedigree individual uses it, the run stops. If no individual uses it, the run warns, leaves those files out and records them in `finalreport.repeated_samples`. This differs from r997, which takes one file per sample (divergence 46). The run stops when any file it picks up cannot be read, such as one without a `[Data]` section, one that is not tab-separated, one with damaged compressed data, one without the Top-strand allele columns, or one that repeats a SNP for a sample. The message names every such file and its reason, and says to fix or remove these files and run again. This is because a truncated project export may hold the individuals that matter. A sample whose rows have no rs-named SNPs also stops the run. The public Smith et al. (2011) set has a mislabelled file: `M-3.FinalReport.txt` holds the sample ID `A-7`. Give a prefix such as `A-7` there, so that only the files you mean are read.

## What is read

The reader keeps the rows whose SNP name looks like `rs` followed by digits. A SNP with an insertion or deletion call (`I` or `D`) in any sample is dropped for every sample. A `--` call is missing. Every file must report the same set of SNPs. Where r997 compares only the number of rows, the port compares the SNP names, and it stops when they differ. `--common-snps` (r997's `-removeAIS`) keeps the SNPs that every sample reports instead, and warns of how many it left out.

The reader joins the reported SNPs to the annotation by name. Reported SNPs that the annotation does not have, and annotation markers that the reports do not have, are left out and counted in `finalreport.absent_from_annotation` and `finalreport.absent_from_reports` in `run.json`. A call is recoded to 0, 1 or 2 copies of the annotation's second allele (alleles in alphabetical order). A call whose alleles are not the SNP's two alleles becomes missing, and the run warns with the count.

The annotation is filtered as r997 filters it for `-data i`: markers without a frequency for `--pop` are dropped, and so are insertions, deletions and strand-ambiguous SNPs (A/T and C/G). A version-2 file gets the same filters: the converter already leaves out these SNPs and rows whose name is not an rs name, and the run drops any that remain, as it does for the original file. Only the autosomes and X are used. The run drops the markers in the X pseudoautosomal regions, as it does for VCFs (see [the known limitation](wgs.md#known-limitation-the-x-pseudoautosomal-regions-are-dropped)).

## The genome build

The original Illumina annotations are on build 37, and `run.json` records `annotation.build` as `GRCh37`. A version-2 annotation names its own build in its header, and `run.json` records that. Calls join the annotation by SNP name, the Top alleles do not depend on the build, and every position in the outputs comes from the annotation. A FinalReport exported on build 36, 37 or 38 therefore works, as long as its SNP names match the chip annotation, as with r997. If a file has `Chr` and `Position` columns, the run compares each SNP's position with the annotation's. It warns once, naming the file with the lowest share, when fewer than half of at least 100 compared SNPs agree in one or more files, because those files are then on another build, and the run goes on. `finalreport.position_agreement` in `run.json` gives the lowest share over the files.

## Everything after the genotypes

After the genotypes are read, the run is the same as for VCFs. It checks the sex of each individual, the relatedness of each pair and the fit of the chosen population, removes Mendel errors, bins and selects markers, and writes the MERLIN and PLINK files and `run.json`. [Outputs of `linkdatagen run`](outputs.md) describes them. In `run.json`, `input_type` is `FinalReport`, `final_reports` lists the files, and `finalreport` holds the counts above. `vcf` is `null`.

Markers that no sample has a call at are dropped, and `genotypeCallRateHomHetMiss.txt` counts the called annotation markers. Both differ from r997 (divergences 44 and 45).

## Comparing with r997

`linkdatagen run --finalreport` is tested against `r997-tiebreak` on the public Smith et al. (2011) families A and T, on the Illumina 610 chip. The ordered markers, the Mendel tables and the pedigree table match exactly once the documented differences are removed, and the markers that both programs select have identical positions, frequencies and genotypes. The two programs select slightly different markers in total, because they bin different sets of markers (see [Testing against the Perl](testing.md#illumina-finalreports)).

## Original and converted annotations

The converted annotation gives a run with the same markers, genotype calls, Mendel errors and tables as the original, including the selected markers and the MERLIN and PLINK files, byte for byte. Two outputs differ, and the test on the Smith et al. families A and T checks both.

- `run.json` records the annotation's path and the header lines of a version-2 file in place of `format` and `build`. Every other key is the same.
- `orderedSNPs.txt` names each SNP's alleles and frequency as the annotation gives them. The original gives `T/G` and the frequency of its first allele. The converted file gives the Top-strand allele A, because it does not keep `SNP_type`. The frequency is the same number, and so is the cM, but the texts differ: the cM prints as stored (`70.0` where the original has `70`) and the frequency has no trailing zeros (`0.96` for `0.960`). The other columns are the same.

The converted file stores one minus the original frequency as decimal text. The run takes the original frequency back from that text exactly (as a decimal, not as `1 - p` on a float), so heterozygosity is the same to the last bit and marker selection breaks ties between a frequency and its mirror image as it does for the original file.

## Not yet supported

- The universal HapMap annotations (`annotHapMap2U.txt`) and the Affymetrix annotations with `--finalreport`.
