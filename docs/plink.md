# PLINK data

If your array data are PLINK files (`.bed`, `.bim` and `.fam`), export them to a VCF with plink2, and give the VCF to `linkdatagen run --vcf`. PLINK files do not record which allele is the reference, so you must set it during the export.

## Why the REF allele matters

By default, PLINK 1.9 and plink2 write allele A2, usually the major allele, as REF in a VCF. This is often not the reference allele. The run compares REF with the annotation and stops if more than 1% of the records differ. With fewer than 1,000 records, it only warns.

Do not raise `--max-ref-mismatch` for a PLINK export. The run never calls a record whose REF differs from the annotation, so a higher limit does not repair the data. It lets the run go on after it has lost those sites. The calls that remain can still be wrong, because the run cannot detect an A/T or C/G SNP on the other strand. Fix the export instead.

## Steps

### Step 1. Choose the annotation

The annotation must be on the same build as the positions in the `.bim` file. Do not rely on the chip name. Download one of these from the [releases page](https://github.com/bahlolab/pylinkdatagen/releases), as [Step 4 of the tutorial](tutorial.md#step-4-download-the-annotation) shows:

- GRCh38: `grch38_1kg30x_decode2019.tsv.gz`
- GRCh37: `grch37_1kg_p3_decode2019.tsv.gz`

You can also build one with [`annot build`](cli/annot/build.md). Do not use an annotation from `annot from-manifest`, because it has no REF and ALT alleles.

### Step 2. Export a VCF

Make sure that the PLINK alleles are on the forward strand of the build. If you do not know the strand, remove the A/T and C/G SNPs first. The run cannot detect these SNPs on the wrong strand.

```sh
plink2 --bfile data \
    --ref-from-fa force --fa reference.fa \
    --output-chr chrM \
    --export vcf bgz id-paste=iid \
    --out data
```

- `--ref-from-fa force` sets REF from the FASTA file. It does not change the strand. plink2 prints how many variants it changed and validated. Nearly all placed variants must be "changed" or "validated" in the plink2 log. A low total means that the alleles are on another strand or another build.
- With `--fa`, plink2 takes the contig lengths in the VCF header from the FASTA file and not from your `.bim` file. The contig-length check of the run therefore tests the FASTA file, and it cannot show that the `.bim` positions are on another build. Use the plink2 log for that.
- `--output-chr chrM` writes names such as `chr1`, for a FASTA file with `chr` names. If your FASTA file has no `chr` prefix, use `--output-chr MT`. The run also reads the numeric codes `23` and `chr23` as X, but the named forms `X` and `chrX` are clearer.
- `id-paste=iid` names each sample by its individual ID. If an ID occurs in more than one family, remove this option. plink2 then names the samples `FID_IID`.

If you have only a VCF that PLINK wrote, ask for the original PLINK files. Do not repair REF with `bcftools +fixref`. With bcftools 1.25, `+fixref -m flip` writes wrong genotypes on X if all samples are male, and shows no error.

### Step 3. Remove sites without an ALT allele, and index the file

If every sample has the same allele at a site, plink2 can write ALT as `.`. The run cannot compare REF correctly at such a site, and the site has no linkage information.

```sh
bcftools view -e 'ALT="."' data.vcf.gz -Oz -o data.polymorphic.vcf.gz
mv data.polymorphic.vcf.gz data.vcf.gz
bcftools index -f data.vcf.gz
```

If `bcftools index` prints `Coordinate <= 0 detected`, you can ignore it. It refers to markers without a position, which the run does not use.

### Step 4. Prepare the pedigree

Write unknown affection status as 0, because PLINK uses -9. If the samples are named `FID_IID`, write a [`--sample-names`](wgs.md#matching-pedigree-individuals-to-vcf-samples) file with a line `FID IID name` for each individual.

### Step 5. Run linkdatagen

Set `--pop` to a population in the `##populations` line of the annotation header. If you wrote a `--sample-names` file, add that option.

```sh
linkdatagen run --ped family.ped --vcf data.vcf.gz \
    --annot annotation.tsv.gz --pop EUR --out run
```

The tutorial has a [Slurm script](tutorial.md#step-7-run-on-a-slurm-cluster-optional) for the run.

## What to expect

- The run uses only the sites that are both on the chip and in the annotation.
- The export has no depth or quality values, so the run does not apply those filters.
- The population fit reports `not reliable: low call coverage`, because a chip covers only a few percent of the sites in the annotation.
- Males have one allele on X, if the `.fam` file gives their sex.

Do not use `--absent-as-ref` with array data. It gives a homozygous reference genotype to sites that are not on the chip.

Do not lift the data over to another build. Use the annotation for the build that the data are on. If the run stops because of REF mismatches, see [Troubleshooting](troubleshooting.md#the-vcfs-and-the-annotation-are-on-different-builds).
