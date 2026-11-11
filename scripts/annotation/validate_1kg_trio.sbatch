#!/bin/bash
# Build the GRCh38 annotation from the available sites tables and run
# `linkdatagen run` on the 1000 Genomes CEU trio (NA12878 and parents), taken from
# the 30x phased panel that grch38_1kg_sites.sbatch downloaded.
#
#   sbatch --export=ALL,OUT=/vast/scratch/users/$USER/pylinkdatagen/grch38,SRC=<checkout> \
#     scripts/annotation/validate_1kg_trio.sbatch
#
# CHROMS (default: every finished sites table) limits the chromosomes used. Each
# chromosome also needs panel/chr<N>.sites.bcf from grch38_1kg_panel.sbatch.
#SBATCH --job-name=grch38-trio
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=2:00:00
#SBATCH --output=%x_%j.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
module load bcftools/1.23 uv
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
cd "$OUT"

if [ -z "${CHROMS:-}" ]; then
    CHROMS=$(ls sites/*.tsv.gz | sed 's|sites/chr||; s|\.tsv\.gz||' | sort -V | tr '\n' ' ')
fi
tag=$(echo $CHROMS | tr ' ' '_')
sites=$(for c in $CHROMS; do printf 'sites/chr%s.tsv.gz ' "$c"; done)
panel=$(for c in $CHROMS; do printf -- '--panel-vcf panel/chr%s.sites.bcf ' "$c"; done)

# deCODE 2019 maps from scripts/annotation/decode_map.py, copied into meta/.
annot="annot/grch38_1kg30x_decode2019_chr${tag}.tsv.gz"
mkdir -p annot trio
uv run --project "$SRC" linkdatagen annot build $sites \
    --map meta/decode2019_avg_hg38.txt.gz \
    --male-map meta/decode2019_pat_hg38.txt.gz \
    --female-map meta/decode2019_mat_hg38.txt.gz $panel --out "$annot"

trio=trio/ceu_trio_chr${tag}.vcf.gz
vcfs=$(for c in $CHROMS; do ls vcf/*.chr${c}.filtered.*.vcf.gz; done)
parts=()
for v in $vcfs; do
    p="trio/$(basename "$v" .vcf.gz).ceu.bcf"
    bcftools view --threads 3 -s NA12878,NA12891,NA12892 -v snps -m2 -M2 -Ob -o "$p" "$v"
    parts+=("$p")
done
bcftools concat -Oz -o "$trio" "${parts[@]}"
bcftools index -f "$trio"

printf '1463 NA12891 0 0 1 1\n1463 NA12892 0 0 2 1\n1463 NA12878 NA12891 NA12892 2 2\n' > trio/ceu.ped

# The panel has no DP or GQ, so the depth and quality filters do nothing here.
uv run --project "$SRC" linkdatagen run --ped trio/ceu.ped --vcf "$trio" \
    --annot "$annot" --pop CEU --out "trio/run_chr${tag}"

# MERLIN checks (MINX for X), when the binaries are on PATH or in ~/bin.
export PATH="$HOME/bin:$PATH"
if command -v merlin >/dev/null; then
    cd "trio/run_chr${tag}/merlin"
    for dat in merlin_*_ceu.dat; do
        f=${dat%.dat}
        prog=merlin
        [ "$f" = merlin_23_ceu ] && prog=minx
        pedstats -d "$f.dat" -p "$f.ped" > "$f.pedstats.out" 2>&1
        $prog -d "$f.dat" -p "$f.ped" -f "$f.freq" -m "$f.map" --error \
            --prefix "$f.check" > "$f.check.out" 2>&1
        echo "$f: $(($(wc -l < "$f.check.err") - 1)) unlikely genotypes"
    done
fi
