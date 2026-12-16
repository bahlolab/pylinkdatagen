# PLINK data

Array data often reach you as PLINK files (`.bed`, `.bim` and `.fam`). `linkdatagen run` has no PLINK reader. Instead, export a VCF with plink2 and pass it to `linkdatagen run --vcf`. The step that needs care is the REF allele, because PLINK does not know the reference.

## Why the REF allele matters

A PLINK file stores two alleles per variant but not which one is the reference. PLINK 1.9 `--recode vcf` writes allele A2, usually the major allele, as REF. plink2 `--export vcf` does the same unless you give it a reference. The run compares REF with the annotation at each site, and it stops when more than 1% of the compared records differ. A plain PLINK export usually differs at a fraction of sites far above that limit, so it stops.

## Steps

1. Choose the annotation and check the build. The build of the PLINK data must match the annotation. Go by the build of the positions in the `.bim` file, not by the chip name. The PLINK route needs a panel annotation, which is a release annotation file or one from `linkdatagen annot build`. It cannot use an array annotation from `linkdatagen annot from-manifest`, which has no REF and ALT alleles and is for `--finalreport` input only. The GRCh38 annotation is in release v0.1.0. The GRCh37 annotation is planned for release v0.2.0. Until then, build it as [Building the annotations](annotations.md) describes. Lift the data over to another build only as a fallback, and see the note on liftover after step 6. Whatever build you choose, call its FASTA `reference.fa` below.

2. Export a VCF with the reference as REF. Use the FASTA of the data's own build.

    ```sh
    plink2 --bfile data \
        --ref-from-fa force --fa reference.fa \
        --output-chr chrM \
        --export vcf bgz id-paste=iid \
        --out data
    ```

    `--ref-from-fa force` sets REF from the FASTA. It swaps REF and ALT only when exactly one of the two alleles equals the FASTA base, and it knows nothing about strand. plink2 prints how many alleles it changed and how many it validated. Read those counts, and expect most variants to be validated or changed. An A/T or C/G SNP on the wrong strand still passes the REF check with its alleles swapped, so the run cannot detect it. Make sure that the PLINK file is on the forward strand of this build, or drop the A/T and C/G SNPs when the strand is unknown. This applies to every route in this page, including step 3.

    `--output-chr chrM` writes prefixed contig names such as `chr1` and `chrX`; use `--output-chr M` for bare names such as `1` and `X` (`chrMT` writes the mitochondrial contig as `chrMT` and `MT` writes it as `MT`). Do not use `chr26`, which writes X as `chr23`. plink2 matches contig names to the FASTA by chromosome code, so `chr1` and `1` both work with `--ref-from-fa`, but `bcftools +fixref` needs the VCF names to equal the FASTA names exactly. The run accepts names with or without the `chr` prefix.

    PLINK keeps the pseudoautosomal regions of X as a separate `XY` contig. It comes out as `chrXY` or `XY` unless you merge it into X with `--merge-x` (see the plink2 manual for `--merge-x` and `--split-par`). The run ignores the XY contig, so those markers are not used either way. If your exported VCF has an XY contig, drop its records before step 3, because no FASTA has an XY contig. Flags can differ between plink2 versions, so check the plink2 manual for yours.

    Repeated IIDs: if individual IDs repeat across families, remove `id-paste=iid` from this command and export again (see step 5).

3. Optional. If you already have an export with the wrong REF, or you lifted over a VCF, fix it with bcftools in three parts: rename and trim the contigs, test the build, and convert.

    First, the contig names in the VCF must equal the names in the FASTA. For each contig that the FASTA lacks, `+fixref` prints one line and then drops the contig's records with exit status 0, so a name mismatch can remove all of X without an error. Rename the contigs with `bcftools annotate --rename-chrs`, using a map file of old name and new name per line. For a FASTA with `chr` names, write the map with a shell loop. It covers numeric codes and bare names, so it works whichever your export uses:

    ```sh
    { for i in $(seq 1 22); do echo "$i chr$i"; done
      printf '23 chrX\n24 chrY\n25 chrXY\n26 chrM\n'
      printf 'X chrX\nY chrY\nXY chrXY\nMT chrM\nM chrM\n'; } > chr_map.txt
    ```

    For a FASTA with bare names, as on GRCh37 (b37), the map has only the numeric codes 23 to 26, with no `chr` lines:

    ```text
    23 X
    24 Y
    25 XY
    26 MT
    ```

    If your VCF has `chr` names and the FASTA has bare names, map `chr1` to `1` and so on, with `chrX X`, `chrY Y`, `chrXY XY` and `chrM MT`. With `--output-chr MT`, plink2 already writes 1 to 22, X, Y, XY and MT, which match the b37 names, so no rename is needed.

    Array `.bim` files often give chromosome 0 to unplaced markers. plink2 writes them on contig `0` (`chr0` with `--output-chr chrM`) at position 0. `+fixref` reports that the contig is missing, and `bcftools index` warns about a coordinate of 0. The run ignores these records. Drop them together with the XY records (`chrXY` with `--output-chr chrM`, or `XY` for bare names):

    ```sh
    bcftools annotate --rename-chrs chr_map.txt data.vcf.gz -Oz -o data.renamed.vcf.gz
    bcftools view -t ^0,chr0,chrXY data.renamed.vcf.gz -Oz -o data.noxy.vcf.gz
    ```

    For bare names use `-t ^0,XY`.

    Second, test the build before you convert. Run `+fixref` in stats mode, which prints counts and writes nothing:

    ```sh
    bcftools +fixref data.noxy.vcf.gz -- -f reference.fa
    ```

    Against any reference, every non-ambiguous SNP resolves by a match, a swap, a flip or a flip with a swap, so the converted file below always has a 100% REF match. A large share of flipped or flip-and-swapped sites therefore means a wrong build or a strand problem, not something to repair. After the conversion, the run's REF check no longer tests the build, because it cannot fail on the converted file.

    Third, convert. Each command writes to a new file, and the last one replaces the original, so that later steps stay the same.

    ```sh
    bcftools +fixref data.noxy.vcf.gz -Oz -o data.fixed.vcf.gz -- -d -f reference.fa -m flip
    mv data.fixed.vcf.gz data.vcf.gz
    ```

    `-m flip` skips every A/T and C/G SNP, because their strand cannot be told from the alleles. `-d` discards the sites that `+fixref` could not resolve, so that they cannot push the run over the 1% REF stop. The output therefore lacks every A/T and C/G SNP and every record that is not a biallelic SNP (indels, multiallelic sites and records with no ALT allele), so fewer markers are called than the chip has. Read the summary to see how many sites it dropped. Then make sure that X records remain: count the records per contig with `bcftools view -H data.vcf.gz | cut -f1 | uniq -c`.

4. Drop the records that have no ALT allele. plink2 writes a variant with only one known allele with ALT `.`. The run treats such a record as a reference block and takes it as homozygous reference without comparing REF. The site is monomorphic in the family, so it carries no linkage information.

    ```sh
    bcftools view -e 'ALT="."' data.vcf.gz -Oz -o data.polymorphic.vcf.gz
    mv data.polymorphic.vcf.gz data.vcf.gz
    ```

5. Index the file (with `-f`, which replaces any index left from an earlier step), and match the sample names. With `id-paste=iid`, plink2 names each sample by its individual ID, which is what the second column of the pedigree holds, so no further step is needed, provided that individual IDs are unique across all families. Linkage `.fam` files often reuse IDs such as 1, 2 and 3 in every family. In that case remove `id-paste=iid` from the step 2 command and export again. plink2 then names samples `FID_IID`. Keep those names and give `--sample-names` a file with a `FID IID name` line for each individual (see [Matching pedigree individuals to VCF samples](wgs.md#matching-pedigree-individuals-to-vcf-samples)). List the names with `bcftools query -l data.vcf.gz`. Write missing affection as 0 in the pedigree, because PLINK writes -9.

    ```sh
    bcftools index -f data.vcf.gz
    ```

6. Run the analysis with the annotation that you chose in step 1, and `--pop` set to a population in its `##populations` header line.

    ```sh
    linkdatagen run --ped family.ped --vcf data.vcf.gz \
        --annot annotation.tsv.gz --pop EUR --out run
    ```

### Lifting over

To use an annotation on another build, export in step 2 with the FASTA of the data's own build, lift the VCF over, for example with `bcftools +liftover` or CrossMap (they work on a VCF, not on PLINK files), and then run step 3 with the FASTA of the annotation's build. Check the result, because strand and allele changes can occur at lifted variants. Liftover of array data is not tested in this project. Do not lift sequencing calls or gVCFs (see [Troubleshooting](troubleshooting.md#the-vcfs-and-the-annotation-are-on-different-builds)).

## What a plink2 export looks like

The VCF has only the `GT` field, with no `DP` or `GQ`. The run applies the depth and quality filters only when the header declares those fields, so it keeps all calls. Males have haploid calls on X when the sex in the `.fam` file is set, which is what the run expects. An array gives a call, or a missing call, at every site on the chip, so you do not need `--absent-as-ref`. Only sites that are on the chip and in the annotation can be used.

If the run still stops with a REF mismatch, see [Troubleshooting](troubleshooting.md#the-vcfs-and-the-annotation-are-on-different-builds).
