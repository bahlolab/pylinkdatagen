#!/bin/bash
# Genotype calls for the 1000 Genomes CEU trio on hg19 (hs37d5), chromosomes 22 and X, at
# the HapMap II annotation sites, in the VCF form that r997 `vcf2linkdatagen.pl -vc ug`
# reads. Two submissions, in this order:
#
#   jid=$(sbatch --parsable --export=ALL,OUT=<out>,SRC=<checkout>,CASE=prep \
#     scripts/annotation/hg19_trio_calls.sbatch)
#   sbatch --dependency=afterok:$jid --array=0-2 --export=ALL,OUT=<out>,SRC=<checkout> \
#     scripts/annotation/hg19_trio_calls.sbatch
#
# CASE=prep downloads the hs37d5 reference (size checked; its SHA-256 is recorded because
# the server publishes none) and the legacy HapMap II annotation (SHA-256 checked by
# scripts/fetch_data.py), and writes the sorted target sites of chromosomes 22 and X.
# Array task 0, 1, 2 is NA12891 (father), NA12892 (mother), NA12878 (daughter). Each
# task (1) checks the BAM header and reads chromosomes 22 and X of the sample's public
# BAM over HTTP with the index, never the whole file; (2) calls every target site with
# bcftools mpileup | call -m, all sites emitted; (3) writes the VCFs r997 and the port
# read and a table of the fields that scripts/hg19_reader_compare.py explains calls with.
#
# What r997 reads (vcf2linkdatagen.pl r997, -vc ug): CHROM with a `chr` prefix, FORMAT
# GT (diploid: 0/0, 0/1, 1/1) and FORMAT DP, INFO MQ (a record without MQ reads as 0
# and is skipped), FORMAT GQ when present, ALT of one base or `.`, and no INFO INDEL
# flag. `-vc mpileup` needs INFO FQ, which bcftools 1.x does not write, so it cannot be
# used. bcftools mpileup writes FORMAT DP (-a DP), call writes GT and GQ (-a GQ); INFO MQ
# is derived from INFO I16 only if the call output has none.
#
# Outputs under $OUT/hg19_trio: ref/, annot/, bam/<S>.bam, vcf/<S>.vcf.gz (CHROM 22 and
# X, for the port), vcf/<S>.chr.vcf.gz (chr22 and chrX, for r997), fields/<S>.tsv.gz and
# logs/<S>.header.txt.
#SBATCH --job-name=hg19-trio-calls
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=%x_%A_%a.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
module load bcftools/1.23 htslib/1.23 samtools/1.23.1 uv
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
export PYLINKDATAGEN_CACHE="$OUT/hg19_trio/cache"
w="$OUT/hg19_trio"
mkdir -p "$w"/{ref,annot,bam,vcf,fields,logs}
cd "$w"

REFURL=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/phase2_reference_assembly_sequence
REFSIZE=892326179
BAMURL=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/data
SAMPLES=(NA12891 NA12892 NA12878)
CASE="${CASE:-calls}"

if [ "$CASE" = prep ]; then
    # hs37d5 is the reference the 1000 Genomes phase 3 BAMs are aligned to.
    for f in hs37d5.fa.gz hs37d5.fa.gz.fai hs37d5.fa.gz.gzi; do
        if [ ! -s "ref/$f" ]; then
            curl -fsSL --retry 5 -o "ref/$f.part" "$REFURL/$f"
            mv "ref/$f.part" "ref/$f"
        fi
    done
    [ "$(stat -c %s ref/hs37d5.fa.gz)" = "$REFSIZE" ] || {
        echo "hs37d5.fa.gz is not $REFSIZE bytes" >&2
        exit 1
    }
    sha256sum ref/hs37d5.fa.gz > ref/hs37d5.fa.gz.sha256
    cat ref/hs37d5.fa.gz.sha256
    samtools faidx ref/hs37d5.fa.gz 22:16050000-16050100 | head -2
    uv run "$SRC/scripts/fetch_data.py" annot_hapmap2u
    cp "$PYLINKDATAGEN_CACHE/data/annot/mps/annotHapMap2U.txt" annot/annotHapMap2U.txt
    # Sites on 22 and X with a CEU frequency (r997 keeps a row when the frequency has a digit).
    awk -F'\t' 'BEGIN{OFS="\t"} /^#/{next}
        !c{for(i=1;i<=NF;i++){if($i=="Chrom")ch=i; if($i=="physical_position_build37")p=i;
           if($i=="allele_frequencies_CEU")f=i} c=1; next}
        ($ch=="chr22"||$ch=="chrX") && $f ~ /[0-9]/ {sub(/^chr/,"",$ch); print $ch,$p}' \
        annot/annotHapMap2U.txt | sort -k1,1V -k2,2n -u > annot/targets.tsv
    bgzip -f annot/targets.tsv
    tabix -f -s1 -b2 -e2 annot/targets.tsv.gz
    printf '22\tchr22\nX\tchrX\n' > annot/rename_chr.txt
    printf '%s target sites on 22 and X\n' "$(zcat annot/targets.tsv.gz | wc -l)"
    exit 0
fi

# --- one sample ---------------------------------------------------------------------

s=${SAMPLES[${SLURM_ARRAY_TASK_ID:?run as an array 0-2}]}
bam="$BAMURL/$s/high_coverage_alignment/$s.mapped.ILLUMINA.bwa.CEU.high_coverage_pcr_free.20130906.bam"
ref=ref/hs37d5.fa.gz

# 1. Header check, then the two chromosomes. samtools fetches the index from $bam.bai.
samtools view -H "$bam" > "logs/$s.header.txt"
grep '^@SQ' "logs/$s.header.txt" | head -3
grep '^@SQ' "logs/$s.header.txt" | grep -q 'SN:hs37d5' || {
    echo "no hs37d5 contig: not the expected reference" >&2
    exit 1
}
if grep '^@SQ' "logs/$s.header.txt" | grep -q 'SN:chr'; then
    echo "contigs carry a chr prefix" >&2
    exit 1
fi
for c in 22 X; do
    want=$(awk -v c="$c" '$1==c{print $2}' ref/hs37d5.fa.gz.fai)
    got=$(grep -E "^@SQ.SN:$c.LN:" "logs/$s.header.txt" | sed -E 's/.*LN:([0-9]+).*/\1/')
    [ "$want" = "$got" ] || {
        echo "contig $c length differs: reference $want, BAM $got" >&2
        exit 1
    }
done
samtools view -b -@ 4 -o "bam/$s.bam" "$bam" 22 X
samtools index "bam/$s.bam"
samtools quickcheck "bam/$s.bam"

# 2. All target sites. -I skips indel calling, so no record carries INFO/INDEL. call has no
# -v, so homozygous reference sites stay. Ploidy stays diploid on X because r997 stops on
# a one-allele GT.
bcftools mpileup -f "$ref" -T annot/targets.tsv.gz -I -a FORMAT/DP -Ou "bam/$s.bam" \
    | bcftools call -m -a GQ -Ov -o "vcf/$s.raw.vcf"

# 3. INFO/MQ. samtools 0.1.x's MQ is the root mean square mapping quality. bcftools keeps
# the sum of squared mapping qualities in I16 (field 8, over the counts in fields 1 to 4).
# MQ is derived only when call wrote none, and a few records are printed to check it.
if ! grep -q '^##INFO=<ID=MQ,' "vcf/$s.raw.vcf"; then
    bcftools query -f '%CHROM\t%POS\t%INFO/I16\n' "vcf/$s.raw.vcf" \
        | awk -F'\t' 'BEGIN{OFS="\t"} $3!="."{split($3,a,","); n=a[1]+a[2]+a[3]+a[4];
            if(n>0) print $1,$2,int(sqrt(a[8]/n)+0.5)}' \
        | bgzip -c > "vcf/$s.mq.tsv.gz"
    tabix -f -s1 -b2 -e2 "vcf/$s.mq.tsv.gz"
    bcftools annotate -a "vcf/$s.mq.tsv.gz" -c CHROM,POS,INFO/MQ \
        -H '##INFO=<ID=MQ,Number=1,Type=Integer,Description="RMS mapping quality from I16">' \
        -Oz -o "vcf/$s.vcf.gz" "vcf/$s.raw.vcf"
else
    bcftools view -Oz -o "vcf/$s.vcf.gz" "vcf/$s.raw.vcf"
fi
tabix -f -p vcf "vcf/$s.vcf.gz"
bcftools view -H "vcf/$s.vcf.gz" | head -3 | cut -f1-10
bcftools annotate --rename-chrs annot/rename_chr.txt -Oz -o "vcf/$s.chr.vcf.gz" "vcf/$s.vcf.gz"
tabix -f -p vcf "vcf/$s.chr.vcf.gz"
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/MQ\t%INFO/INDEL\t[%GT\t%DP\t%GQ]\n' \
    "vcf/$s.vcf.gz" | gzip -c > "fields/$s.tsv.gz"
printf '%s: %s records, %s with an MQ\n' "$s" "$(bcftools view -H "vcf/$s.vcf.gz" | wc -l)" \
    "$(bcftools query -f '%INFO/MQ\n' "vcf/$s.vcf.gz" | grep -vc '^\.$' || true)"
rm -f "vcf/$s.raw.vcf"
