# linkdatagen annot convert-legacy

Converts an original LINKDATAGEN Illumina annotation to a version-2 annotation with `##build=GRCh37`, so that tools that read version 2 can use the Illumina chips' markers, HapMap II genetic positions and HapMap frequencies.

```sh
linkdatagen annot convert-legacy annot610.txt --out annot610.v2.tsv.gz
```

## Which chips are covered

The four files in the public `annotIllumina` download, `annot1m.txt`, `annot610.txt`, `annotCyto12.txt` and `annotOmniEx.txt`, and any other file in the same legacy Illumina layout (a header line, then name, rs name, chromosome, strand, cM, build 37 position, `SNP_type` and one frequency column for each HapMap population). The annotations are on GRCh37 only. A chip that is not in the download, or a FinalReport on hg38, needs an annotation built from the chip's manifest instead. The converter stops on Affymetrix and universal (MPS) files, which are a different layout.

## What the converted file holds

- `id` is the SNP name that a FinalReport reports in `SNP Name`, and `rsid` is the first column of the source file. They are equal in the four public files.
- `allele_a` and `allele_b` are the Top-strand alleles, in alphabetical order. They come from `SNP_type`, complemented when its two alleles are out of alphabetical order, the same rule r997 applies when it recodes Top-strand FinalReport calls. The legacy frequency is that of allele A, so the converted frequencies are `1 - p`, as version 2 gives the frequency of allele B.
- `ref` and `alt` are `NA`, because an array annotation has no reference allele.
- `cm` is the HapMap II position as read, `NA` where the source has none (all of chromosome Y in the public files). Frequencies are `NA` where the source has none. Markers are sorted by chromosome and position.
- The 11 HapMap populations are all written to `##populations`, including those with few frequencies.

Two header lines are an extension of version 2, and readers that do not know them ignore them: `##source` names the legacy file and `##source_sha256` holds the SHA-256 of its bytes. `linkdatagen run` copies both into `annotation` in `run.json`.

## Markers that are left out

Rows without a chromosome or position, and rows whose `SNP_type` is not two bases (insertion and deletion SNPs), are left out and counted on the terminal. The four public files have no such rows.

A/T and C/G SNPs are kept by default so that the file has every marker of the source. Their Top-strand alleles do not show which strand the HapMap frequency was counted on, which is why r997 drops them unless told otherwise. Use `--drop-ambiguous` to leave them out, which is the safer choice for a linkage run. The legacy r997 recode cannot handle C/G SNPs at all.

Chromosome Y markers have no cM position. `linkdatagen run` ignores them.

The header date comes from `SOURCE_DATE_EPOCH` when it is set, and the gzip output has no time stamp, so converting the same file twice on the same day gives the same bytes.

::: linkdatagen annot convert-legacy
