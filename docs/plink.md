# PLINK data

Array data often reach you as PLINK files (`.bed`, `.bim` and `.fam`). `linkdatagen run` has no PLINK reader. Instead, export a VCF with plink2 and pass it to `linkdatagen run --vcf`. The step that needs care is the REF allele, because PLINK does not know the reference.

## Why the REF allele matters

A PLINK file stores two alleles per variant but not which one is the reference. PLINK 1.9 `--recode vcf` writes allele A2, usually the major allele, as REF. plink2 `--export vcf` does the same unless you give it a reference. The run compares REF with the annotation at each site, and it stops when more than 1% of the compared records differ. Below 1,000 compared records it only warns. A plain PLINK export usually differs at a fraction of sites far above that limit, so it stops. Do not raise `--max-ref-mismatch` for a PLINK export: that lets the wrong REF through and gives wrong calls with no message.

## Steps

1. Choose the annotation. The build of the PLINK data must match the annotation. Go by the build of the positions in the `.bim` file, not by the chip name. The PLINK route needs a panel annotation, which is a release annotation file or one from `linkdatagen annot build`. It cannot use an array annotation from `linkdatagen annot from-manifest`, which has no REF and ALT alleles and is for `--finalreport` input only. Each release from v0.2.0 on holds a panel annotation for each build: `grch38_1kg30x_decode2019.tsv.gz` for GRCh38 and `grch37_1kg_p3_decode2019.tsv.gz` for GRCh37. Step 4 of the [tutorial](tutorial.md#step-4-download-the-annotation) shows how to download a release file and check it. Whatever build you choose, call the FASTA of that build `reference.fa` below.

2. Export a VCF with the reference as REF. First decide how the samples are named. When individual IDs are unique across all families, export with `id-paste=iid`, as below, so that each sample is named by its individual ID. When IDs repeat across families, as linkage `.fam` files often do with 1, 2 and 3, leave `id-paste=iid` out. plink2 then names samples `FID_IID`, and you give `--sample-names` a file at the run (step 5).

    ```sh
    plink2 --bfile data \
        --ref-from-fa force --fa reference.fa \
        --output-chr chrM \
        --export vcf bgz id-paste=iid \
        --out data
    ```

    `--output-chr chrM` writes prefixed contig names such as `chr1` and `chrX`, for a FASTA with `chr` names. For a FASTA with bare names, such as b37, use `--output-chr MT`, which writes 1 to 22, X, Y, XY and MT. Do not use `chr26`, which writes X as `chr23`. The run accepts names with or without the `chr` prefix.

    `--ref-from-fa force` sets REF from the FASTA. It swaps REF and ALT only when exactly one of the two alleles equals the FASTA base, and it does not flip strand. plink2 prints how many alleles it changed and how many it validated, so read those counts. An A/T or C/G SNP on the wrong strand still passes the REF check with its alleles swapped, so the run cannot detect it. Make sure that the PLINK file is on the forward strand of this build, or drop the A/T and C/G SNPs when the strand is unknown.

    plink2 writes unplaced markers (chromosome 0 in the `.bim` file) on contig `0` and the pseudoautosomal markers on `chrXY` or `XY`. The run ignores both, so no step is needed. Flags can differ between plink2 versions, so check the plink2 manual for yours.

    If you have only a VCF that PLINK wrote, go back to the PLINK files when they exist. When only the VCF exists, load it into PLINK, set the family ID, individual ID and sex of each sample in the `.fam` file (an import with chrX needs the sex), and then export as above. The project has no tested command for that import.

    Do not repair the REF of an exported VCF with `bcftools +fixref`. With bcftools 1.25, `+fixref -m flip` writes wrong genotypes on records where every sample is haploid, such as chrX in a male-only file, and it exits with status 0.

3. Drop the records that have no ALT allele. plink2 writes a variant with only one known allele with ALT `.`. The run treats such a record as a reference block and takes it as homozygous reference without comparing REF. The site is monomorphic in the family, so it carries no linkage information. This writes the result under the same name, so that later steps stay the same.

    ```sh
    bcftools view -e 'ALT="."' data.vcf.gz -Oz -o data.polymorphic.vcf.gz
    mv data.polymorphic.vcf.gz data.vcf.gz
    ```

4. Index the file, with `-f` so that it replaces any index left from an earlier step. If the file keeps an unplaced marker at position 0, `bcftools index` prints "Coordinate <= 0 detected". The warning is harmless, because the run ignores those records.

    ```sh
    bcftools index -f data.vcf.gz
    ```

5. Match the sample names. With `id-paste=iid`, the VCF samples carry the individual IDs that the second column of the pedigree holds, so no further step is needed. With `FID_IID` names, give `--sample-names` a file with a `FID IID name` line for each individual (see [Matching pedigree individuals to VCF samples](wgs.md#matching-pedigree-individuals-to-vcf-samples)). List the names with `bcftools query -l data.vcf.gz`. Write missing affection as 0 in the pedigree, because PLINK writes -9.


6. Run the analysis with the annotation that you chose in step 1, and `--pop` set to a population in its `##populations` header line.

    ```sh
    linkdatagen run --ped family.ped --vcf data.vcf.gz \
        --annot annotation.tsv.gz --pop EUR --out run
    ```

    The run reads the whole annotation of about 10.7 million sites before it reads any genotype, so its memory depends on the annotation more than on the chip data. The run keeps the frequencies of the chosen population as text and the other populations as numbers only. On synthetic data on a laptop (an annotation of 1 million rows with 32 population columns and a trio of 40,000 records) the peak fell from 3.9 GB to 1.8 GB, and the annotation read alone from 1.8 GB to 0.8 GB. These numbers do not come from real data, and the peak for the full annotation is not a multiple of them, so keep the 64 GB limit that the [tutorial](tutorial.md#step-7-run-on-a-slurm-cluster-optional) gives for a batch job, and do not run it on a login node.

## Other builds

Use the annotation of the data's own build. The project has not tested lifting array data over to another build, and this page gives no recipe for it. Do not lift sequencing calls or gVCFs either (see [Troubleshooting](troubleshooting.md#the-vcfs-and-the-annotation-are-on-different-builds)).

## What a plink2 export looks like

The VCF has only the `GT` field, with no `DP` or `GQ`. The run applies the depth and quality filters only when the header declares those fields, so it keeps all calls. Males have haploid calls on X when the sex in the `.fam` file is set, which is what the run expects. Only sites that are on the chip and in the annotation can be used.

## What to expect on array data

With a panel annotation, the population fit reports `not reliable: low call coverage`, because a chip covers a few percent of the panel sites. That status is expected on array data. Do not use `--absent-as-ref` on array data, because it fills sites that the chip never typed as homozygous reference.

If the run still stops with a REF mismatch, see [Troubleshooting](troubleshooting.md#the-vcfs-and-the-annotation-are-on-different-builds).
