#!/bin/bash
# Write genotype-free copies of the 1000 Genomes 30x (NYGC) phased panel, one
# chromosome per array task, for `linkdatagen annot build --panel-vcf`.
#
#   sbatch --export=ALL,OUT=/vast/scratch/users/$USER/pylinkdatagen/grch38 \
#     scripts/annotation/grch38_1kg_panel.sbatch
#
# Reads $OUT/vcf/ (downloaded by grch38_1kg_sites.sbatch) and writes
# $OUT/panel/chr<N>.sites.bcf with an index. Chromosomes whose index already exists
# are skipped. The copies live in panel/, not sites/, which holds only sites tables.
#SBATCH --job-name=grch38-1kg-panel
#SBATCH --array=1-23
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=4:00:00
#SBATCH --output=%x_%A_%a.log

set -euo pipefail

: "${OUT:?set OUT to the output directory}"
module load bcftools/1.23

chrom=$([ "$SLURM_ARRAY_TASK_ID" -eq 23 ] && echo X || echo "$SLURM_ARRAY_TASK_ID")
vcf_name="1kGP_high_coverage_Illumina.chr${chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
[ "$chrom" = X ] && vcf_name="1kGP_high_coverage_Illumina.chrX.filtered.SNV_INDEL_SV_phased_panel.v2.vcf.gz"

mkdir -p "$OUT/panel"
cd "$OUT"

out="panel/chr${chrom}.sites.bcf"
if [ -s "$out.csi" ]; then
    echo "chr${chrom}: $out exists, skipped"
    exit 0
fi
bcftools view --threads 3 -G -Ob -o "$out.part" "vcf/$vcf_name"
mv "$out.part" "$out"
bcftools index -f "$out"
echo "chr${chrom}: $(bcftools index -n "$out") panel records"
