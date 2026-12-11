# linkdatagen annot convert-legacy

Converts an original LINKDATAGEN Illumina annotation to a version-2 annotation with `##build=GRCh37`, so that tools that read version 2 can use the Illumina chips' markers, HapMap II genetic positions and HapMap frequencies.

```sh
linkdatagen annot convert-legacy annot610.txt --out annot610.v2.tsv.gz
```

## Which chips are covered

The four files in the public `annotIllumina` download, `annot1m.txt`, `annot610.txt`, `annotCyto12.txt` and `annotOmniEx.txt`, and any other file in the same legacy Illumina layout (a header line, then name, rs name, chromosome, strand, cM, build 37 position, `SNP_type` and one frequency column for each HapMap population). The annotations are on GRCh37 only. A chip that is not in the download, or a FinalReport on hg38, needs an annotation built from the chip's manifest instead. The converter stops on Affymetrix and universal (MPS) files, which are a different layout.

## What the converted file holds

- `id` is the SNP name that a FinalReport reports in `SNP Name`, and `rsid` repeats it. The first column of the source file (`Probe_set_ID`) is not kept. It equals the rs name in every row of the four public files, and where the two differ, `linkdatagen run` prints the rs name in every output, as it does for the legacy file (divergence 48). Files converted with v0.1.0 kept the probe ID in `rsid`, so convert them again to get rs names in every output.
- `allele_a` and `allele_b` are the Top-strand alleles, in alphabetical order. They come from `SNP_type`, complemented when its two alleles are out of alphabetical order, the same rule r997 applies when it recodes Top-strand FinalReport calls. The legacy frequency is that of allele A, so the converted frequencies are `1 - p` (taken from the source text with decimal arithmetic), as version 2 gives the frequency of allele B.
- `ref` and `alt` are `NA`, because an array annotation has no reference allele.
- `cm` is the HapMap II position, `NA` where the source has none (all of chromosome Y in the public files). Frequencies are `NA` where the source has none. `cm` is written rounded to 6 decimals. Frequencies are written as the complement of the source text (`1 - p` in decimal arithmetic) with no rounding. They pass through a float, so they are exact to float precision (about 15 significant digits), which covers every frequency in the public files. Markers are sorted by chromosome (1 to 22, X, then others by name), position and ID, the order `linkdatagen run` uses.
- The 11 HapMap populations are all written to `##populations`, including those with few frequencies.

Four header lines are an extension of version 2, and readers that do not know them ignore them: `##source` names the legacy file, `##source_sha256` holds the SHA-256 of its bytes, `##ambiguous` says whether strand-ambiguous SNPs were dropped or kept, and `##non_rs_dropped` counts the rows left out because their ID is not an rs-like name. `linkdatagen run` copies all of them into `annotation` in `run.json`.

## Checks at conversion

A bad source file fails here and not in a later run. Below, "usable rows" means the rows `linkdatagen run` can use: chromosomes 1 to 22 and X, with the X pseudoautosomal regions left out (`run` drops them), and a frequency in at least one population.

- A marker ID that repeats stops the command. Every row that has a position and two alleles is compared, before strand-ambiguous SNPs are dropped, so the result does not depend on `--keep-ambiguous`.
- A frequency outside 0 to 1 stops the command, naming the marker and population, as r997 does. All rows are checked.
- An unambiguous SNP without A as its first Top-strand allele (for example `SNP_type` `G/A`, which is C/T on the Top strand) stops the command, naming the marker and its `SNP_type`. Illumina's Top strand puts A first for A/C and A/G SNPs, so a FinalReport call could not match such a row, and r997 stops on it too. Only usable rows are checked, and strand-ambiguous SNPs are never checked by this rule, so kept C/G rows pass it. None of the four public files has a row that breaks it.
- A HapMap cM position that is missing or decreases along a chromosome stops the command. Only usable rows are checked, so rows with no frequency at all, chromosome Y and other chromosomes are not.

The command also refuses an unreadable source file, and an `--out` that does not end in `.gz`, is in a folder that does not exist, is a folder, or is the source file.

## Markers that are left out

Rows without a chromosome or position (chromosome or position 0 counts as none), and rows whose `SNP_type` is not two different bases (insertion and deletion SNPs, or the same base twice), are left out and counted on the terminal. Rows whose ID is empty or not an rs-like name, such as `cnvi` copy-number probes, are left out too, by the same rule r997 uses to read a legacy file, and counted in `##non_rs_dropped`. The four public files have no such rows, so `##non_rs_dropped=0` in each.

Strand-ambiguous SNPs, those whose two alleles are each other's complement (A/T and C/G), are dropped by default, as r997 does. Their Top-strand alleles do not show which strand the HapMap frequency was counted on, so the frequency could belong to either allele. Use `--keep-ambiguous` to keep them, for example to compare the file with the source marker by marker. The header line `##ambiguous=dropped` or `##ambiguous=kept` records the choice. The legacy r997 recode cannot handle C/G SNPs at all.

## Input type

A converted file has no reference alleles, so it works with FinalReport input only. `linkdatagen run --vcf` with it stops when it reads genotypes, with an error that the annotation has no REF alleles, because a VCF's REF bases could not be checked against it.

Chromosome Y markers have no cM position. `linkdatagen run` ignores them.

The header date comes from `SOURCE_DATE_EPOCH` when it is set, and the gzip output has no time stamp, so converting the same file twice on the same day gives the same bytes.

::: linkdatagen annot convert-legacy
