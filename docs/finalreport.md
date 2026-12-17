# Linkage from Illumina FinalReports

This page describes how to prepare Illumina SNP array genotypes for `linkdatagen run`. The array data come as GenomeStudio FinalReports, one text file per sample or one file for several samples, and the run reads them in place of VCFs. It reads FinalReports as r997 does with `-data i`, and then runs the same checks, Mendel handling, marker selection and writers as a run on VCFs.

## What you need

- A pedigree file with six columns (family ID, individual ID, father, mother, sex, affection status).
- FinalReports of the genotyped individuals, exported from GenomeStudio with the `Sample ID`, `SNP Name`, `Allele1 - Top` and `Allele2 - Top` columns. A file may hold one sample or several, as a project export does. The calls must be on the Top strand, which is the strand that the original LINKDATAGEN annotations use.
- An Illumina annotation from the original LINKDATAGEN (`annotIllumina/annot610.txt` and its siblings) that matches the chip, or the same annotation converted to version 2 with [`linkdatagen annot convert-legacy`](cli/annot/convert-legacy.md). Both forms work, and give the same markers and calls, except for rows whose `SNP_type` cannot be parsed as two bases (for example `D/I` or text). The original annotation keeps such a row, and a FinalReport call at it is counted in `finalreport.unrecoded_calls`. The converter drops the row, so the converted annotation does not have that SNP, and the call is counted in `finalreport.absent_from_annotation` instead. A `SNP_type` of two equal bases such as `G/G` is different: it stops the run with the original annotation, so the original annotation cannot be used with such a row, and the converter drops it. The original files are on genome build 37 (hg19), and they carry HapMap II genetic positions and frequencies for eleven HapMap populations.

  A version-2 file is taken as an array annotation when none of its markers has a reference or alternate allele (`ref` and `alt` are empty), which is how the converter writes it. A version-2 annotation of a sequenced panel, such as one made by `linkdatagen annot build`, has those alleles and is refused: use it with `--vcf`.
- A population for the allele frequencies, such as `CEU`. The annotation must have frequencies for it.

For a chip that the original annotations do not cover, such as the Global Screening Array, or for GRCh38, build the version-2 annotation from the chip's manifest with [`linkdatagen annot from-manifest`](cli/annot/from-manifest.md). It is described [below](#chips-without-an-original-annotation-the-global-screening-array). For Global Screening Array data on GRCh37, no build is needed: each release from v0.2.0 on holds `grch37_gsa_v1-v4_1kg_p3_decode2019.tsv.gz`. An annotation from `annot from-manifest` has no REF and ALT alleles, so it works only with `--finalreport` input. For PLINK data exported to a VCF, use a panel annotation instead (see [PLINK data](plink.md)).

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

The reader keeps the rows whose SNP name looks like `rs` followed by digits and the rows whose name is the ID of a marker in a version-2 annotation that `annot from-manifest` wrote (its header has `##manifest`), whatever it looks like. An original annotation, a version-2 file made by `annot convert-legacy` and any other version-2 file keep r997's rule: only `rs` and digits are read, so a row named `GSA-rs123` is skipped and counted. See [the Global Screening Array](#chips-without-an-original-annotation-the-global-screening-array). A row with any other name is skipped, and the run records the number of distinct skipped names in `finalreport.skipped_names` in `run.json`, without a warning (r997 skips them silently, and a chip has many such probes, such as the `cnvi` copy-number probes of the 610 and 1M arrays). A SNP with an insertion or deletion call (`I` or `D`) in any sample is dropped for every sample. A `--` call is missing. Every file must report the same set of SNPs. Where r997 compares only the number of rows, the port compares the SNP names, and it stops when they differ. `--common-snps` (r997's `-removeAIS`) keeps the SNPs that every sample reports instead, and warns of how many it left out.

The reader joins the reported SNPs to the annotation by name. Reported SNPs that the annotation does not have, and annotation markers that the reports do not have, are left out and counted in `finalreport.absent_from_annotation` and `finalreport.absent_from_reports` in `run.json`. A call is recoded to 0, 1 or 2 copies of the annotation's second allele (alleles in alphabetical order). A call whose alleles are not the SNP's two alleles becomes missing, and the run warns with the count.

The annotation is filtered as r997 filters it for `-data i`: markers without a frequency for `--pop` are dropped, and so are insertions, deletions and strand-ambiguous SNPs (A/T and C/G). A version-2 file gets the same filters, with one exception for names: the exemption applies only to an annotation written by `annot from-manifest` (its header has `##manifest`), whose markers may have any name. A file from `annot convert-legacy` and any other version-2 file keep r997's rs-only rule, so the run drops a marker of such a file whose name is not an rs name. The run drops any strand-ambiguous or indel SNPs that remain in any version-2 file. Only the autosomes and X are used. The run drops the markers in the X pseudoautosomal regions, as it does for VCFs (see [the known limitation](wgs.md#known-limitation-the-x-pseudoautosomal-regions-are-dropped)).

## The genome build

The original Illumina annotations are on build 37, and `run.json` records `annotation.build` as `GRCh37`. A version-2 annotation names its own build in its header, and `run.json` records that. Calls join the annotation by SNP name, the Top alleles do not depend on the build, and every position in the outputs comes from the annotation. A FinalReport exported on build 36, 37 or 38 therefore works, as long as its SNP names match the chip annotation, as with r997. If a file has `Chr` and `Position` columns, the run compares each SNP's position with the annotation's. It warns once, naming the file with the lowest share, when fewer than half of at least 100 compared SNPs agree in one or more files, because those files are then on another build, and the run goes on. `finalreport.position_agreement` in `run.json` gives the lowest share over the files.

## Chips without an original annotation: the Global Screening Array

Illumina publishes a manifest CSV for each chip version and build. The public Infinium Global Screening Array (GSA) files that need no login are v1.0 (`GSA-24v1-0_C1.csv` on GRCh37 and `_C2.csv` on GRCh38), v2.0 (`_A1.csv` and `_A2.csv`), v3.0 (`_A1.csv` and `_A2.csv`) and v4.0 (`GSA-48v4-0_20085471_D1.csv` and `_D2.csv`), from the chip's product files pages at support.illumina.com. The multi-disease (MD) manifests are not public. [`linkdatagen annot from-manifest`](cli/annot/from-manifest.md) turns one or more such manifests into a version-2 array annotation, and its page says how. Give it the full panel with `--panel-vcf`, as for `annot build`, so that markers at sites inside common deletions or at positions where the panel holds an indel get no frequency (the filter of the panel's multiallelic and structural variants). For a GRCh37 annotation built against the 1000 Genomes phase 3 panel, also give `--phase3-deletions`, so that markers inside `<CN0>` alleles of the panel's copy-number records are removed as well.

Each release from v0.2.0 on holds such an annotation for GRCh37, `grch37_gsa_v1-v4_1kg_p3_decode2019.tsv.gz`, so GSA data on GRCh37 need no build step. It is built from the four public GSA manifests against the 1000 Genomes phase 3 panel with the lifted deCODE map, and it has 390,453 markers. Step 4 of the [tutorial](tutorial.md#step-4-download-the-annotation) shows how to download a release file and check it.

### What the GSA manifests hold

The names are those a GenomeStudio FinalReport reports in `SNP Name`. Counts of probes by kind of name, the same on both builds:

| Names | v1.0 | v2.0 | v3.0 | v4.0 |
| --- | --- | --- | --- | --- |
| Probes | 618,540 | 665,608 | 654,027 | 650,321 |
| `rs123` | 295,713 | 333,131 | 333,563 | 305,419 |
| `GSA-rs123` | 310,895 | 310,168 | 293,772 | 288,439 |
| `rs123.1`, a second probe of an rs SNP | 0 | 717 | 1,600 | 0 |
| other names that hold an rs ID, such as `ilmnseq_rs123` and `GSA-rs123_ilmndup1` | 663 | 702 | 503 | 32,054 |
| `exm123` | 3,606 | 3,974 | 3,900 | 3,759 |
| `kgp123` and `1kg_6_30053363` | 1,460 | 1,487 | 1,479 | 1,414 |
| a chromosome and position, such as `1:103380393` | 1,368 | 9,175 | 13,157 | 8,231 |
| other | 4,835 | 6,254 | 6,053 | 11,005 |

In v3.0, 629,438 probes (96 percent) have an rs ID in the name, and 295,875 of them (45 percent of all probes) are not plain `rs123` names. The v3.0 manifest has 10,118 insertions and deletions and 12,774 strand-ambiguous A/T or C/G SNPs. No name repeats in any manifest. On GRCh38, v3.0 has 625,462 SNVs on chromosomes 1 to 22 and X that are not strand-ambiguous (the markers an annotation can hold), and 4,987 of them share a position with another probe (4,999 of 625,657 on GRCh37). The v4.0 manifest has 19,848 such markers, mostly `_ilmndup` second probes of one site. On GRCh38, v3.0 has 27,171 probes on chromosome X, 4,138 on Y, 1,138 on MT, 878 in the pseudoautosomal `XY` and 210 unplaced (chromosome 0). The Top alleles that `IlmnStrand` and `SNP` give agree with the bracket in `TopGenomicSeq` for every SNV of every manifest, and every unambiguous SNV has A as its first Top allele. Some v2.0 rows say build `37.2`, which is the same build with a patch number.

### Overlap between versions

Markers are the non-ambiguous SNVs on chromosomes 1 to 22 and X, as above. On GRCh37 the versions hold 605,021 (v1.0), 637,418 (v2.0), 625,657 (v3.0) and 623,115 (v4.0) markers. By name there are 681,007 markers in the union and 558,255 in all four versions (82 percent of the union). By rs ID (taken from `rs123` and `GSA-rs123` names) the union is 624,289 and 555,434 are in all four. By position the union is 643,698 and 573,149 are in all four. GRCh38 gives the same picture (by name, 680,487 in the union and 558,219 in all four). By name, each version holds 89 to 94 percent of the union, and the pairs share these markers: v1.0 and v2.0 599,970, v1.0 and v3.0 580,365, v1.0 and v4.0 568,056, v2.0 and v3.0 613,617, v2.0 and v4.0 590,428, v3.0 and v4.0 586,327. A name keeps its place: of the 558,256 names that all four versions hold, 1 has a different position and none has different Top alleles, and the union leaves that name out. In all, 77 names on GRCh37 and 124 on GRCh38 are left out as conflicting, which includes names that one manifest places off the autosomes. No name repeats in the four manifests, so none of the 77 and 124 is a repeated name. The pair counts above were taken before this rule. The union by position is smaller than by name, so part of the markers that one version alone has are other probes at a position that another version holds.

### One annotation for every version

Give every manifest to one `annot from-manifest` run, and it writes the union of the versions' markers. A marker's name, position and Top alleles are the same in every version that has it, so one file serves a FinalReport from any of them. A name that differs in place or alleles between manifests is left out and counted. A marker that a sample's chip version lacks is then absent from that sample's FinalReport, and the run stops on samples with different SNP sets unless `--common-snps` is given. With it the run keeps the markers that every typed sample reports, so a family typed on several versions is analysed on the markers that all of those versions share, which is the intersection of the versions that the family uses (about 558,000 markers for all four, before the frequency and map filters). A run on samples of one version needs no option, but the union file can still give it fewer markers than a file built from that version alone, as the next paragraph measures.

A site keeps one name in the annotation (see [Markers at one position](cli/annot/from-manifest.md#markers-at-one-position)), chosen by how many of the given manifests hold it, then a plain `rs123` name, then the first by name. A FinalReport that reports only a name that was left out loses that marker. A version loses nothing when it reports the kept name, and loses the marker when it reports a different name for the same SNP. On the four public GSA manifests, before the frequency and map filters, a file built from one version alone keeps 604,957 (v1.0), 634,092 (v2.0), 623,092 (v3.0) and 612,511 (v4.0) markers on GRCh38. The same families lose 481, 858, 7,481 and 18,270 of them (0.08, 0.14, 1.2 and 3.0 percent) when they use the file built from all four, which keeps 644,094. GRCh37 gives the same shares (0.07, 0.15, 1.2 and 3.0 percent). So a file built from only the manifest of the version that a family was typed on keeps every marker of that version, and the union file is the choice when families come from several versions. The stop on unequal SNP sets, and the option that overrides it, are r997's (`-removeAIS`, which is `--common-snps` here).

### How much the new annotation adds to the 1M annotation

The original `annot1m.txt` (build 37) has 1,125,707 rows, 1,110,510 of them non-ambiguous SNVs and 1,061,702 of those with a CEU frequency. Of the v3.0 markers, 166,644 of the 605,120 with an rs ID are in it by rs ID (27.5 percent; 165,106 of those have a CEU frequency), and 169,197 of 622,781 by position. For all four versions together, 169,323 of 624,289 rs IDs are in it (167,723 with a CEU frequency) and 172,283 of 643,698 positions. So the 1M annotation covers about a quarter of the GSA markers, and a GSA annotation adds roughly 455,000 rs-named markers that the shared markers of the 1M annotation did not give, plus about 20,000 markers whose names are not rs IDs. The 1M annotation has HapMap II genetic positions and HapMap frequencies, and the new one has deCODE 2019 positions and 1000 Genomes frequencies, so the two files also differ in map and frequency source.

### How the route treats names

r997 keeps only rs-named SNPs, and `linkdatagen run --finalreport` did the same until this route was added: it read a row only when the `SNP Name` was `rs` and digits. The 293,772 `GSA-rs123` probes of v3.0 and every other non-rs probe were skipped silently, so they could not be in a run. Now a row is read when its name is `rs` and digits, or, with an annotation that has `##manifest` (from `annot from-manifest`), the ID of one of its markers, and that annotation is no longer filtered by name. A GSA annotation from `annot from-manifest` has the manifest names as IDs, so the `GSA-rs123`, `rs123.1`, `exm123`, `kgp123` and position-named probes take part. A row whose name is neither is still skipped, and the run records the number of distinct skipped names in `finalreport.skipped_names`, and does not warn, because every chip holds probes that an annotation deliberately leaves out (insertions and deletions, Y, MT and XY probes, strand-ambiguous SNPs, copy-number probes). A high count is worth a look when you expect the annotation to cover the chip. A marker that the annotation file holds but the run filters out (a strand-ambiguous SNP, or one with no frequency for the population) is not a skipped name; it is counted in `finalreport.absent_from_annotation` like a filtered rs-named marker. So `finalreport.snps_in_reports` and `finalreport.absent_from_annotation` count only rs-like names and annotation markers. With an original annotation, a `convert-legacy` file or any other version-2 file (no `##manifest`), only `rs` names are read, as in r997, and a marker of that annotation that has another name is counted as a skipped name.

A marker whose name is not `rs` and digits and has no rs ID behind a prefix (`exm123`, `1:103380393`, `rs123.1`) has `NA` in the `rs` column of `orderedSNPs.txt`, and `plink.map` prints its `id`. A marker named `rs123` or `GSA-rs123` prints that same name in `plink.map` and in the `rs` column, and the MERLIN files print it too, so every output names a marker by its manifest name. This also keeps `plink.map` free of repeated IDs when a chip holds both `rs123` and `GSA-rs123`.

### What was and was not tested

The synthetic fixtures in `tests/data/gsa/` (a manifest in the public layout, sites, a map and a FinalReport of a trio with GenomeStudio's columns) check the route, including a Mendel error at a marker with a `kgp` name, a union of two manifests, and a family whose members lack different markers. The eight public manifests were read in full for the counts above.

The GRCh37 annotation of the release joins the four GRCh37 manifests with the 1000 Genomes phase 3 frequencies and the lifted deCODE map. `scripts/annotation/release_gsa_annotation.sbatch` builds it. Of the 681,007 names in the union, 390,453 markers are kept. The others are left out for these reasons:

- 249,649 have no site at their position in the sites tables, which hold the panel SNVs with a frequency of 0.05 or more.
- 36,669 are further names for a site that is already kept.
- 4,091 are at a site that fails the panel's conflict filter.
- 145 have alleles that differ from the site's alleles.

No public family has GSA FinalReports, so the released annotation has no run on real FinalReports of the full chip. The synthetic fixtures check the route, and the genome-wide GRCh37 annotation, which has the same frequencies and map, was checked on a 1000 Genomes trio.

An annotation for GRCh38, or for another chip, needs the sites tables and the maps of that build. They are not in the repository. [Building the annotations](annotations.md) describes how to make both for each build. A FinalReport that has `Chr` and `Position` columns is compared with the annotation's positions, as for any chip, so a GRCh37 export run with a GRCh38 annotation gives the build warning.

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
