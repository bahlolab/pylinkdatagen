# Linkage from Illumina FinalReports

This page describes how to prepare Illumina SNP array genotypes for `linkdatagen run`. The genotypes come from GenomeStudio as FinalReports, which are text files with the calls of one or more samples.

## What you need

- A pedigree file with six columns: family ID, individual ID, father, mother, sex and affection status.
- FinalReports, exported from GenomeStudio as tab-separated text. They must have the columns `SNP Name`, `Allele1 - Top` and `Allele2 - Top`. A file with several samples must also have `Sample ID`.
- An annotation for your chip (see the table).
- A population for the allele frequencies (`--pop`), such as `CEU`. The annotation must have frequencies for it.

| Your data | Annotation |
| --- | --- |
| A chip that the original LINKDATAGEN covers | The original file, such as `annotIllumina/annot610.txt`, or the same file after [`annot convert-legacy`](cli/annot/convert-legacy.md). Both are on GRCh37. |
| Global Screening Array (GSA), for results on GRCh37 | `grch37_gsa_v1-v4_1kg_p3_decode2019.tsv.gz` from the [releases page](https://github.com/bahlolab/pylinkdatagen/releases) |
| GSA, for results on GRCh38 | `grch38_gsa_v1-v4_1kg30x_decode2019.tsv.gz` from the releases page |
| Another chip | Build one with [`annot from-manifest`](cli/annot/from-manifest.md) |

`--finalreport` does not read the Affymetrix annotations, the universal annotation (`annotHapMap2U.txt`) or the annotations made for sequencing data. If your array data are PLINK files, see [PLINK data](plink.md).

## Running it

```sh
linkdatagen run \
  --ped family.ped \
  --finalreport finalreports/ \
  --annot annotIllumina/annot610.txt \
  --pop CEU \
  --out run
```

`--finalreport` takes one of these:

- A folder. The run reads every file with `FinalReport` in its name.
- A prefix, such as `finalreports/batch2_`. The run reads the files that start with the prefix and have `FinalReport` in the name.
- One file.

File names must end in `.txt`, `.tsv`, `.gz` or `.bz2`. You cannot use `--finalreport` together with `--vcf` or with the options that apply only to VCF files, such as `--min-dp` and `--absent-as-ref`.

## How samples are matched

The run matches each individual ID (IID) in the pedigree to a name in the `Sample ID` column. If a file has no such column, the run takes the name from the file name. For example, `P1.FinalReport.txt` gives `P1`. If the names differ, give a [`--sample-names`](wgs.md#matching-pedigree-individuals-to-vcf-samples) file.

The calls of each individual must come from one file. If two files hold the same individual, or if the run cannot read one of the files, the run stops and names the files. [Troubleshooting](troubleshooting.md#the-run-stops-on-illumina-finalreports) lists the messages.

## What is read

The run joins the calls to the annotation by SNP name. It leaves out these markers:

- SNPs that are not in both the FinalReports and the annotation.
- SNPs without a frequency for the `--pop` population.
- Insertions, deletions and strand-ambiguous SNPs (A/T and C/G).
- Markers outside chromosomes 1 to 22 and X, and markers in the [X pseudoautosomal regions](wgs.md#known-limitation-the-x-pseudoautosomal-regions-are-dropped).
- SNPs whose name is not `rs` and digits. An annotation from `annot from-manifest` does not have this limit, so names such as `GSA-rs123` work.

A `--` call is missing. A call with alleles that the annotation does not have for that SNP also becomes missing, and the run prints a warning.

Every sample must report the same SNPs. If the samples differ, the run stops. To keep only the SNPs that every sample reports, give `--common-snps`.

## The genome build

The positions in the outputs come from the annotation, not from the FinalReport. A FinalReport on another build therefore works, if its SNP names match the annotation. If the file has `Chr` and `Position` columns, the run compares them with the annotation and warns if fewer than half agree.

## Chips without an original annotation: the Global Screening Array

Each release holds two annotations that cover the public GSA versions 1.0 to 4.0. The GRCh37 file has 390,453 markers with 1000 Genomes phase 3 frequencies. The GRCh38 file has 384,921 markers with frequencies from the 1000 Genomes 30x panel. Both have deCODE 2019 genetic positions. [Step 4 of the tutorial](tutorial.md#step-4-download-the-annotation) shows how to download a release file.

For another chip, download the manifest CSV of the chip from the Illumina support site, and give it to [`annot from-manifest`](cli/annot/from-manifest.md). You also need the sites tables and genetic maps from [Building the annotations](annotations.md).

No public family has GSA FinalReports. We tested this route with synthetic FinalReports, not with real data from the full chip.

### One annotation for every version

One annotation can serve several versions of a chip. If the members of your families were typed on different versions, give `--common-snps`. The run then uses only the markers that all of those versions share. The four GSA versions share about 558,000 markers, before the frequency and map filters.

## Outputs

The run does the same checks and writes the same files as for VCF data. [Outputs of `linkdatagen run`](outputs.md) describes them. The `finalreport` field in `run.json` gives the counts for the FinalReports.

## Comparing with r997

We tested this route against the Perl program on the public Smith et al. (2011) families. [How linkdatagen is tested](testing.md#illumina-finalreports) describes the tests, and [Differences from the Perl](divergences.md) lists the differences.

## Original and converted annotations

An original annotation and its converted form give the same selected markers and the same MERLIN and PLINK files. Only `run.json` and `orderedSNPs.txt` differ. In `orderedSNPs.txt`, the alleles and the number format differ, but the values are the same.
