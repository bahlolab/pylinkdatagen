# linkdatagen annot convert-legacy

This command converts an original LINKDATAGEN Illumina annotation to the version 2 format. The result keeps the chip's markers, the HapMap II genetic positions and the HapMap frequencies.

```sh
linkdatagen annot convert-legacy annot610.txt --out annot610.v2.tsv.gz
```

## Which chips are covered

The command reads the four files in the public `annotIllumina` download: `annot1m.txt`, `annot610.txt`, `annotCyto12.txt` and `annotOmniEx.txt`. It also reads any other file with the same layout. All of them are on GRCh37. If your chip is not in the download, or your FinalReport is on GRCh38, build an annotation with [`annot from-manifest`](from-manifest.md). The command does not read Affymetrix or universal (MPS) annotations.

## What the converted file holds

- `id` is the SNP name that a FinalReport gives in `SNP Name`, and `rsid` repeats it. If you converted a file with v0.1.0, convert it again, because that version wrote the probe ID in `rsid`.
- `allele_a` and `allele_b` are the alleles on Illumina's Top strand, in alphabetical order.
- `ref` and `alt` are `NA`, because an array annotation has no reference allele.
- `cm` is the HapMap II position, rounded to 6 decimals.
- The frequencies are those of allele B for all 11 HapMap populations. The source file gives the frequency *p* of allele A, so the command writes `1 - p`.

A missing position or frequency is `NA`. The header also records the source file (`##source`) and its SHA-256 (`##source_sha256`). `##ambiguous` records the choice for strand-ambiguous SNPs. `##non_rs_dropped` is the number of markers dropped because they have no rs name. `linkdatagen run` copies these lines to `run.json`.

## Checks at conversion

The command stops if it finds one of these problems in the source file:

- A marker ID repeats.
- A frequency is not between 0 and 1.
- The first Top-strand allele of an A/C or A/G SNP is not A. A FinalReport call cannot match such a marker.
- A genetic position is missing or decreases along a chromosome.

The last two checks apply only to markers that `linkdatagen run` can use. These are on chromosomes 1 to 22 and X, outside the pseudoautosomal regions, with a frequency in at least one population.

The `--out` name must end in `.gz`, and its folder must exist.

## Markers that are left out

The command leaves out these markers, and prints how many:

- Markers without a chromosome or a position.
- Insertions and deletions, and markers without two different alleles.
- Markers whose ID is not an rs name, such as `cnvi` probes.
- Strand-ambiguous SNPs (A/T and C/G). Their alleles do not show which strand the frequency refers to. To keep them, use `--keep-ambiguous`.

## Input type

Use a converted file with `--finalreport` only. With `--vcf`, the run stops, because the file has no REF alleles to compare with the VCF.

::: linkdatagen annot convert-legacy
