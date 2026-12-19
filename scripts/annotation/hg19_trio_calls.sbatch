#!/bin/bash
# Genotype calls for the 1000 Genomes CEU trio on hg19 (hs37d5), chromosomes 22 and X, at
# the sites of the GRCh37 release annotation, in the VCF form that r997
# `vcf2linkdatagen.pl -vc ug` reads. Two submissions, in this order:
#
#   jid=$(sbatch --parsable --export=ALL,OUT=<out>,SRC=<checkout>,\
#   ANNOT37=<grch37_1kg_p3_decode2019.tsv.gz>,CASE=prep scripts/annotation/hg19_trio_calls.sbatch)
#   sbatch --dependency=afterok:$jid --array=0-2 --export=ALL,OUT=<out>,SRC=<checkout> \
#     scripts/annotation/hg19_trio_calls.sbatch
#
# CASE=prep downloads the hs37d5 reference (size checked; its SHA-256 is recorded because
# the server publishes none), and runs `oracle_vcf.py annot` on ANNOT37 for chromosomes
# 22 and X. That writes two r997 annotations from the same markers: annot/annotHapMap2U.txt
# (A and B swapped, for linkdatagen.pl) and annot/reader/annotHapMap2U.txt (A before B, for
# vcf2linkdatagen.pl), plus names.tsv, flipped.txt and the call targets (targets.tsv.gz,
# contigs named as in the BAM).
# Array task 0, 1, 2 is NA12891 (father), NA12892 (mother), NA12878 (daughter). Each task
# (1) checks the BAM header and reads chromosomes 22 and X of the sample's public BAM over
# HTTPS with the index, in windows of 5 Mb with retries, never the whole file; (2) calls every target site with bcftools
# mpileup | call -m, all sites emitted; (3) stops if the records carry no INFO/MQ or no
# FORMAT/DP; (4) writes one VCF, with chr-prefixed contigs, for both programs (the port
# accepts either naming), and a table of the fields that scripts/hg19_reader_compare.py
# explains calls with. Males are called diploid on X, because r997 stops on a one-allele GT.
#
# What r997 reads (vcf2linkdatagen.pl r997, -vc ug): CHROM with a `chr` prefix, FORMAT GT
# (diploid) and FORMAT DP, INFO MQ (a record without MQ reads as 0 and is skipped), FORMAT
# GQ when present, ALT of one base or `.`, and no INFO INDEL flag. `-vc mpileup` needs INFO
# FQ, which bcftools 1.x does not write, so it cannot be used. bcftools mpileup writes
# FORMAT DP (-a DP), call writes GT, GQ (-a GQ) and INFO MQ and DP4. No value is derived.
#
# Outputs under $OUT/hg19_trio: ref/, annot/, bam/<S>.bam, vcf/<S>.vcf.gz, fields/<S>.tsv.gz
# and logs/<S>.header.txt.
#SBATCH --job-name=hg19-trio-calls
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=%x_%A_%a.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
module load bcftools/1.23 htslib/1.23 samtools/1.23.1 uv
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
w="$OUT/hg19_trio"
mkdir -p "$w"/{ref,annot,bam,vcf,fields,logs}
cd "$w"

REFURL=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/phase2_reference_assembly_sequence
REFSIZE=892326179
REFSUMS="e9157e19a95e01dfc47080b5b6aa559c861de90b9934c2ea7c49cd5ec49e0285  hs37d5.fa.gz
1eab7540d4b62ef0b43b50581d027be37c1ee57da9e9cb75957e750641c8630c  hs37d5.fa.gz.fai
4542808776e9376b2593cf461987d567f4b08d05babb6373a716591297cc9805  hs37d5.fa.gz.gzi"
# The public S3 copy of the 1000 Genomes FTP tree; the EBI server holds the same files at
# http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/data but drops long reads.
BAMURL="${BAMURL:-https://1000genomes.s3.amazonaws.com/phase3/data}"
SAMPLES=(NA12891 NA12892 NA12878)
CASE="${CASE:-calls}"

if [ "$CASE" = prep ]; then
    : "${ANNOT37:?set ANNOT37 to the GRCh37 version-2 annotation}"
    # hs37d5 is the reference the 1000 Genomes phase 3 BAMs are aligned to.
    for f in hs37d5.fa.gz hs37d5.fa.gz.fai hs37d5.fa.gz.gzi; do
        if [ ! -s "ref/$f" ]; then
            curl -fsSL --retry 5 -o "ref/$f.part" "$REFURL/$f"
            mv "ref/$f.part" "ref/$f"
        fi
    done
    [ "$(stat -c %s ref/hs37d5.fa.gz)" = "$REFSIZE" ] || {
        echo "hs37d5.fa.gz is not $REFSIZE bytes; removing it so that the next run downloads it again" >&2
        rm -f ref/hs37d5.fa.gz
        exit 1
    }
    (cd ref && echo "$REFSUMS" | sha256sum -c -) || {
        echo "a reference file has a wrong SHA-256; removing all three so that the next run downloads them again" >&2
        rm -f ref/hs37d5.fa.gz ref/hs37d5.fa.gz.fai ref/hs37d5.fa.gz.gzi
        exit 1
    }
    samtools faidx ref/hs37d5.fa.gz 22:16050000-16050100 | awk 'NR <= 2'
    uv run "$SRC/scripts/oracle_vcf.py" annot --annot "$ANNOT37" --pop CEU --regions 22,X \
        --out annot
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

# 1. Header check, then the two chromosomes.
samtools view -H "$bam" > "logs/$s.header.txt"
grep '^@SQ' "logs/$s.header.txt" | awk 'NR <= 3'
grep '^@SQ' "logs/$s.header.txt" | awk '/SN:hs37d5/ {found = 1} END {exit !found}' || {
    echo "no hs37d5 contig: not the expected reference" >&2
    exit 1
}
if grep '^@SQ' "logs/$s.header.txt" | awk '/SN:chr/ {found = 1} END {exit !found}'; then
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
# The reads come in windows of STEP bases, four at a time, each tried up to five times. One
# read of a whole chromosome takes hours and fails when the connection drops. A window
# keeps the reads that start inside it, so each read is in one window only, and the
# windows joined in order give a sorted BAM. A rerun keeps the windows already written.
STEP=5000000
mkdir -p "bam/$s.parts"
curl -fsSL --retry 5 -o "bam/$s.source.bai" "$bam.bai"
fetch_window() { # contig, start, end, output file
    local try
    for try in 1 2 3 4 5; do
        if samtools view -b -e "pos >= $2 && pos <= $3" -o "$4.part" \
            -X "$bam" "bam/$s.source.bai" "$1:$2-$3" && samtools quickcheck "$4.part"; then
            mv "$4.part" "$4"
            return 0
        fi
        echo "window $1:$2-$3: try $try failed" >&2
        sleep $((try * 30))
    done
    return 1
}
parts=()
for c in 22 X; do
    len=$(awk -v c="$c" '$1==c{print $2}' ref/hs37d5.fa.gz.fai)
    for ((a = 1; a <= len; a += STEP)); do
        b=$((a + STEP - 1))
        [ "$b" -gt "$len" ] && b=$len
        part=$(printf 'bam/%s.parts/%s_%09d.bam' "$s" "$c" "$a")
        parts+=("$part")
        [ -s "$part" ] || fetch_window "$c" "$a" "$b" "$part" &
        [ $((${#parts[@]} % 4)) -eq 0 ] && wait
    done
done
wait
for part in "${parts[@]}"; do
    [ -s "$part" ] || {
        echo "window $part is missing after five tries" >&2
        exit 1
    }
done
samtools cat -o "bam/$s.bam" "${parts[@]}"
samtools index "bam/$s.bam"
samtools quickcheck "bam/$s.bam"

# 2. All target sites. -I skips indel calling, so no record carries INFO/INDEL. call has no
# -v, so homozygous reference sites stay. Ploidy stays diploid on X.
bcftools mpileup -f "$ref" -T annot/targets.tsv.gz -I -a FORMAT/DP -Ou "bam/$s.bam" \
    | bcftools call -m -a GQ -Ov -o "vcf/$s.raw.vcf"

# 3. r997 needs INFO/MQ and FORMAT/DP. Stop if the first records carry none.
# awk reads its input to the end. `head` closes the pipe early, bcftools then ends on
# SIGPIPE, and pipefail stops the script with status 141.
bcftools view -H "vcf/$s.raw.vcf" | awk 'NR <= 3' | cut -f1-10
bcftools query -f '%INFO/MQ\t[%DP]\n' "vcf/$s.raw.vcf" \
    | awk -F'\t' 'NR > 1000 {next} {n++} $1!="."{m++} $2!="."{d++} END{
        printf "first %d records: %d with MQ, %d with DP\n", n, m, d
        if (n == 0 || m == 0 || d == 0) {
            print "the calls carry no INFO/MQ or no FORMAT/DP; r997 would skip every record" > "/dev/stderr"
            exit 1 } }'

# 4. One VCF for both programs, with the contig names r997 needs.
bcftools annotate --rename-chrs annot/rename_chr.txt -Oz -o "vcf/$s.vcf.gz" "vcf/$s.raw.vcf"
tabix -f -p vcf "vcf/$s.vcf.gz"
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/MQ\t%INFO/INDEL\t[%GT\t%DP\t%GQ]\n' \
    "vcf/$s.vcf.gz" | gzip -c > "fields/$s.tsv.gz"
printf '%s: %s records\n' "$s" "$(bcftools view -H "vcf/$s.vcf.gz" | wc -l)"
rm -f "vcf/$s.raw.vcf"
