#!/bin/bash
# Extract GRCh38 marker sites and allele frequencies from the 1000 Genomes 30x
# (NYGC) phased panel, one chromosome per array task.
#
#   sbatch --export=ALL,OUT=/vast/scratch/users/$USER/pylinkdatagen/grch38 \
#     scripts/annotation/grch38_1kg_sites.sbatch
#
# Writes $OUT/sites/chr<N>.tsv.gz: chrom, pos, id, ref, alt, then AF of the ALT
# allele for ALL, each superpopulation and each population. Only biallelic SNVs
# with MAF >= $MIN_MAF in at least one superpopulation are kept. Also writes
# $OUT/panel/chr<N>.sites.bcf, the whole panel without genotypes. The build step
# (`linkdatagen annot build --panel-vcf`) uses it to drop sites that share their
# position with, or lie inside, another panel record, including records that fail
# the MAF filter here.
#SBATCH --job-name=grch38-1kg-sites
#SBATCH --array=1-23
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=6:00:00
#SBATCH --output=%x_%A_%a.log

set -euo pipefail

: "${OUT:?set OUT to the output directory}"
MIN_MAF="${MIN_MAF:-0.05}"
BASE=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
PANEL="$BASE/working/20220422_3202_phased_SNV_INDEL_SV"
SAMPLES_URL="$BASE/20130606_g1k_3202_samples_ped_population.txt"

module load bcftools/1.23

chrom=$([ "$SLURM_ARRAY_TASK_ID" -eq 23 ] && echo X || echo "$SLURM_ARRAY_TASK_ID")
vcf_name="1kGP_high_coverage_Illumina.chr${chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
[ "$chrom" = X ] && vcf_name="1kGP_high_coverage_Illumina.chrX.filtered.SNV_INDEL_SV_phased_panel.v2.vcf.gz"

mkdir -p "$OUT/vcf" "$OUT/sites" "$OUT/panel" "$OUT/meta"
cd "$OUT"

# Sample groups: "sample<TAB>superpop,pop", shared by all tasks.
groups=meta/groups.txt
if [ ! -s "$groups" ]; then
    curl -sSfL --retry 5 -o "meta/samples.$SLURM_ARRAY_TASK_ID.txt" "$SAMPLES_URL"
    awk 'NR > 1 { print $2 "\t" $7 "," $6 }' "meta/samples.$SLURM_ARRAY_TASK_ID.txt" \
        > "$groups.$SLURM_ARRAY_TASK_ID"
    mv -f "meta/samples.$SLURM_ARRAY_TASK_ID.txt" meta/samples.txt
    mv -f "$groups.$SLURM_ARRAY_TASK_ID" "$groups"
fi

# EBI publishes no checksums for this release, so a file counts as good when its
# size matches the server's Content-Length and it decompresses cleanly (VCFs and
# .tbi indexes are both BGZF). Bad files are deleted and fetched again from scratch;
# resuming with -C - can leave a full-size but corrupt file.
valid() { # file expected_bytes
    [ -s "$1" ] && [ "$(stat -c %s "$1")" -eq "$2" ] && gzip -t "$1" 2>/dev/null
}
fetch() { # url dest
    local expected attempt
    expected=$(curl -sSfIL --retry 5 "$1" \
        | awk 'tolower($1) == "content-length:" { n = $2 } END { print n + 0 }')
    for attempt in 1 2 3; do
        valid "$2" "$expected" && return 0
        rm -f "$2" "$2.part"
        curl -sSfL --retry 5 --retry-all-errors -o "$2.part" "$1" && mv "$2.part" "$2"
    done
    valid "$2" "$expected" || { echo "no valid download of $1" >&2; return 1; }
}
for f in "$vcf_name" "$vcf_name.tbi"; do
    fetch "$PANEL/$f" "vcf/$f"
done

# Genotype-free copy of the whole panel, for the build step's conflict check.
panel="panel/chr${chrom}.sites.bcf"
if [ ! -s "$panel.csi" ]; then
    bcftools view --threads 3 -G -Ob -o "$panel.part" "vcf/$vcf_name"
    mv "$panel.part" "$panel"
    bcftools index -f "$panel"
fi

superpops=$(cut -f2 "$groups" | cut -d, -f1 | sort -u)
pops=$(cut -f2 "$groups" | cut -d, -f2 | sort -u)
keep=$(for p in $superpops; do printf 'INFO/MAF_%s>=%s || ' "$p" "$MIN_MAF"; done | sed 's/ || $//')
fields=$(for p in $superpops $pops; do printf '\t%%INFO/AF_%s' "$p"; done)
header=$(for p in $superpops $pops; do printf '\t%s' "$p"; done)

tmp="sites/chr${chrom}.tsv.gz.part"
{
    printf 'chrom\tpos\tid\tref\talt\tALL%s\n' "$header"
    bcftools view --threads 3 -v snps -m2 -M2 -f PASS,. "vcf/$vcf_name" -Ou \
        | bcftools +fill-tags -Ou -- -S "$groups" -t AF,MAF \
        | bcftools view -i "$keep" -Ou \
        | bcftools query -f "%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/AF${fields}\n"
} | gzip -c > "$tmp"
mv "$tmp" "sites/chr${chrom}.tsv.gz"
echo "chr${chrom}: $(($(zcat "sites/chr${chrom}.tsv.gz" | wc -l) - 1)) sites"
