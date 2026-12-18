#!/bin/bash
# Linkage disequilibrium between adjacent markers that `linkdatagen run` selects, on
# the 1000 Genomes 30x (NYGC) phased panel (scripts/marker_ld.py). One script, four
# steps chosen with MODE, each submitted after the one before:
#
#   select   one job: downloads the list of the 2,504 unrelated samples, reads the genome-wide version-2 GRCh38 annotation, selects markers
#            for every population and setting ($OUT/selected/<setting>/<pop>.tsv),
#            writes the union of all selected sites ($OUT/selected/sites.tsv), the
#            populations the annotation holds ($OUT/selected/populations.txt) and the
#            unrelated sample IDs ($OUT/selected/samples.txt).
#   extract  array 1-23 (23 is X): one BCF per chromosome with only the union sites and
#            only the unrelated samples ($OUT/geno/chr<N>.bcf). Reads the panel over
#            HTTPS by region, or from PANEL_DIR when set.
#   r2       array 1-13: one task per population in populations.txt (a task without a
#            line exits). Writes pairs and coverage under $OUT/r2, each population in its
#            own samples and, for CEU, GBR, TSI, IBS, FIN, CHS, YRI and MXL, also in the
#            samples of the larger population that holds it.
#   report   one job: $OUT/report/{summary,verdict,worst_pairs,worst_runs,coverage}.tsv
#            and $OUT/report/report.md; exits 1 if any population fails the criterion
#            in the default setting.
#
# Variables, passed with --export=ALL,NAME=value,...:
#   OUT        work folder (required).
#   SRC        pylinkdatagen checkout (required).
#   MODE       select, samples, extract, r2 or report (required). samples redoes only the
#              sample lists from an earlier select.
#   ANNOT      select: the genome-wide GRCh38 annotation, grch38_1kg30x_decode2019.tsv.gz.
#   PANEL_DIR  extract: a folder holding the panel files under their EBI names, such as
#              the vcf/ folder that grch38_1kg_sites.sbatch downloads. Without it the job
#              reads the EBI FTP files over HTTPS with the .tbi index.
#
# Submit, with `jid=$(sbatch --parsable ...)`:
#
#   E=ALL,OUT=<out>,SRC=<checkout>
#   s=$(sbatch --parsable --mem=32G --time=2:00:00 \
#     --export=$E,MODE=select,ANNOT=<annotation> scripts/annotation/marker_ld.sbatch)
#   x=$(sbatch --parsable --dependency=afterok:$s --array=1-23 --cpus-per-task=2 \
#     --mem=8G --time=12:00:00 --export=$E,MODE=extract scripts/annotation/marker_ld.sbatch)
#   r=$(sbatch --parsable --dependency=afterok:$x --array=1-13 --cpus-per-task=1 \
#     --mem=8G --time=3:00:00 --export=$E,MODE=r2 scripts/annotation/marker_ld.sbatch)
#   sbatch --dependency=afterok:$r --mem=4G --time=0:30:00 \
#     --export=$E,MODE=report scripts/annotation/marker_ld.sbatch
#
# Resources. select holds the whole annotation (10.7 million rows, numbers only) and
# one copy of each population's candidates, so it asks for 32 GB; it is single-threaded.
# extract streams one chromosome and is limited by the network and bcftools, so 2 CPUs
# and 8 GB; the time is generous for region reads over HTTPS (set PANEL_DIR to avoid
# them). r2 holds the dosages of the selected sites of one chromosome for one
# population (a few thousand sites by fewer than 700 samples), so 8 GB is ample.
#SBATCH --job-name=marker-ld
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=1:00:00
#SBATCH --output=%x_%A_%a.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
: "${MODE:?set MODE to select, samples, extract, r2 or report}"
BASE=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
PANEL="$BASE/working/20220422_3202_phased_SNV_INDEL_SV"
SAMPLES_URL="$BASE/20130606_g1k_3202_samples_ped_population.txt"
UNRELATED_URL="$BASE/1000G_2504_high_coverage.sequence.index"

module load uv bcftools/1.23
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
mkdir -p "$OUT"
cd "$OUT"
mld() { uv run "$SRC/scripts/marker_ld.py" "$@"; }

case "$MODE" in
select|samples)
    mkdir -p meta selected
    [ -s meta/samples.txt ] || {
        curl -sSfL --retry 5 -o meta/samples.txt.part "$SAMPLES_URL"
        mv meta/samples.txt.part meta/samples.txt
    }
    [ -s meta/unrelated.index ] || {
        curl -sSfL --retry 5 -o meta/unrelated.index.part "$UNRELATED_URL"
        mv meta/unrelated.index.part meta/unrelated.index
    }
    if [ "$MODE" = select ]; then
        : "${ANNOT:?set ANNOT}"
        mld select --annotation "$ANNOT" --out selected
    fi
    # Unrelated samples of every population that the annotation holds.
    pops=$(paste -sd, selected/populations.txt)
    mld samples --table meta/samples.txt --unrelated meta/unrelated.index \
        --pops "$pops" --out selected/samples.txt
    ;;
extract)
    chrom=${SLURM_ARRAY_TASK_ID:?run as an array 1-23}
    [ "$chrom" = 23 ] && chrom=X
    name="1kGP_high_coverage_Illumina.chr${chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    [ "$chrom" = X ] && name="1kGP_high_coverage_Illumina.chrX.filtered.SNV_INDEL_SV_phased_panel.v2.vcf.gz"
    src="$PANEL/$name"
    [ -n "${PANEL_DIR:-}" ] && src="$PANEL_DIR/$name"
    mkdir -p geno
    # Regions file: tab-separated contig and position, as the panel names contigs.
    awk -v c="$chrom" 'NR > 1 && $1 == c { print "chr" $1 "\t" $2 }' selected/sites.tsv \
        > "geno/chr${chrom}.regions.tsv"
    bcftools view -S selected/samples.txt -R "geno/chr${chrom}.regions.tsv" \
        -v snps -m2 -M2 -Ob -o "geno/chr${chrom}.bcf.part" "$src"
    mv "geno/chr${chrom}.bcf.part" "geno/chr${chrom}.bcf"
    echo "chr${chrom}: $(bcftools view -H "geno/chr${chrom}.bcf" | wc -l) records"
    ;;
r2)
    pop=$(sed -n "${SLURM_ARRAY_TASK_ID:?run as an array 1-13}p" selected/populations.txt)
    [ -n "$pop" ] || { echo "no population for task $SLURM_ARRAY_TASK_ID"; exit 0; }
    mld r2 --selected-dir selected --pop "$pop" --genotypes "$OUT/geno/chr{chrom}.bcf" \
        --samples meta/samples.txt --unrelated meta/unrelated.index --out r2
    ;;
report)
    mld summarise --pairs-dir r2 --out report
    mld report --summary-dir report --out report/report.md
    ;;
*)
    echo "unknown MODE $MODE" >&2
    exit 2
    ;;
esac
