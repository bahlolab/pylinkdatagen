# PLINK data

Array data often reach you as PLINK files (`.bed`, `.bim` and `.fam`). `linkdatagen run` has no PLINK reader. Instead, export a VCF with plink2 and pass it to `linkdatagen run --vcf`. The step that needs care is the REF allele, because PLINK does not know the reference.

## Why the REF allele matters

A PLINK file stores two alleles per variant but not which one is the reference. PLINK 1.9 `--recode vcf` writes allele A2, usually the major allele, as REF. plink2 `--export vcf` does the same unless you give it a reference. The run compares REF with the annotation at each site, and it stops when more than 1% of the compared records differ. A plain PLINK export usually differs at a fraction of sites far above that limit, so it stops.

## Steps

1. Check the build. The build of the PLINK data must match the annotation. The release annotation is GRCh38, and a GRCh37 annotation is planned (issue #48). Many array manifests, such as GSA v3, are on GRCh37. For those, export the VCF as in step 2 and then lift it over to GRCh38, for example with `bcftools +liftover` or CrossMap, which work on a VCF and not on PLINK files. Run `bcftools +fixref` (step 3) after the liftover, and check the result, because strand and allele changes can occur at lifted variants. Liftover of array data is not tested in this project. This applies to array genotypes only; do not lift sequencing calls or gVCFs (see [Troubleshooting](troubleshooting.md#the-vcfs-and-the-annotation-are-on-different-builds)).

2. Export a VCF with the reference as REF. You need the reference FASTA of the annotation's build.

    ```sh
    plink2 --bfile data \
        --ref-from-fa force --fa reference.fa \
        --output-chr chrM \
        --export vcf bgz id-paste=iid \
        --out data
    ```

    `--ref-from-fa force` sets REF from the FASTA and changes the other allele to match. `--output-chr chrM` writes prefixed contig names such as `chr1` and `chrX`; use `--output-chr M` for bare names such as `1` and `X` (`chrMT` writes the mitochondrial contig as `chrMT` and `MT` writes it as `MT`). Do not use `chr26`, which writes X as `chr23`. plink2 matches contig names to the FASTA by chromosome code, so `chr1` and `1` both work with `--ref-from-fa`, but `bcftools +fixref` needs the VCF names to equal the FASTA names exactly. The run accepts names with or without the `chr` prefix.

    PLINK keeps the pseudoautosomal regions of X as a separate `XY` contig. They come out as `chrXY` or `XY` unless you merge them into X with `--merge-x` (see the plink2 manual for `--merge-x` and `--split-par`). The run drops pseudoautosomal markers anyway, so this affects only the markers that remain on X. Flags can differ between plink2 versions, so check the plink2 manual for yours.

3. If you already have an export with the wrong REF, or you lifted over a VCF, fix it with bcftools. First make the contig names match the FASTA. For an export with numeric or unprefixed names, rename them with `bcftools annotate --rename-chrs`, using a map file of old name and new name per line, for example:

    ```text
    1 chr1
    22 chr22
    23 chrX
    ```

    ```sh
    bcftools annotate --rename-chrs chr_map.txt data.vcf.gz -Oz -o data.renamed.vcf.gz
    ```

    Then run `+fixref` on the renamed file. `data.final.vcf.gz` is the file that steps 4 and 6 use. If you did not rename, read `data.vcf.gz` instead.

    ```sh
    bcftools +fixref data.renamed.vcf.gz -Oz -o data.final.vcf.gz -- -f reference.fa -m flip
    ```

    Variants that `+fixref` cannot resolve, mostly A/T and C/G SNPs on an unknown strand, stay unchanged. Read its summary, and drop or repair those variants.

4. Index the final file. This is `data.vcf.gz` from step 2, or `data.final.vcf.gz` if you used step 3.

    ```sh
    bcftools index data.final.vcf.gz
    ```

5. Match the sample names. With `id-paste=iid`, plink2 names each sample by its individual ID, which is what the second column of the pedigree holds, so no further step is needed, provided that individual IDs are unique across all families. Linkage `.fam` files often reuse IDs such as 1, 2 and 3 in every family. In that case, and when you leave out `id-paste=iid`, plink2 names samples `FID_IID`. Keep those names and give `--sample-names` a file with a `FID IID name` line for each individual (see [Matching pedigree individuals to VCF samples](wgs.md#matching-pedigree-individuals-to-vcf-samples)). List the names with `bcftools query -l data.vcf.gz`. Write missing affection as 0 in the pedigree, because PLINK writes -9.

6. Run the analysis.

    ```sh
    linkdatagen run --ped family.ped --vcf data.final.vcf.gz \
        --annot grch38_1kg30x_decode2019.tsv.gz --pop EUR --out run
    ```

## What a plink2 export looks like

The VCF has only the `GT` field, with no `DP` or `GQ`. The run applies the depth and quality filters only when the header declares those fields, so it keeps all calls. Males have haploid calls on X when the sex in the `.fam` file is set, which is what the run expects. An array gives a call, or a missing call, at every site on the chip, so you do not need `--absent-as-ref`. Only sites that are on the chip and in the annotation can be used.

If the run still stops with a REF mismatch, see [Troubleshooting](troubleshooting.md#the-vcfs-and-the-annotation-are-on-different-builds).
