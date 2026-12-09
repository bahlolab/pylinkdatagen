#!/bin/bash
# Compare `linkdatagen run` with the Perl r997 on the 1000 Genomes CEU trio, using the
# annotation and trio VCF that validate_1kg_trio.sbatch wrote. Both programs start
# from the port's called markers (scripts/oracle_vcf.py inputs), then
# scripts/oracle_vcf.py compare checks every r997 output against the port's.
#
#   sbatch --export=ALL,OUT=/vast/scratch/users/$USER/pylinkdatagen/grch38,SRC=<checkout>,\
#   SIF=<oracle .sif>,ANNOT=annot/<file>.tsv.gz,VCF=trio/<file>.vcf.gz \
#     scripts/annotation/compare_r997_trio.sbatch
#
# SIF is the oracle image (tests/oracle/Containerfile) as an apptainer image. Build
# it for linux/amd64 (`podman build --platform linux/amd64`), save it with
# `podman save --format docker-archive`, then `apptainer build oracle.sif
# docker-archive://oracle.tar` on a compute node. REGIONS (default 22,X) limits the
# comparison; r997 holds every marker in memory, so keep it to a few chromosomes.
# Results go to $OUT/r997_cmp/<regions>/; compare.txt is the report.
#SBATCH --job-name=r997-cmp
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=%x_%j.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
: "${SIF:?set SIF to the oracle apptainer image}"
: "${ANNOT:?set ANNOT to the version-2 annotation}" "${VCF:?set VCF to the trio VCF}"
REGIONS="${REGIONS:-22,X}"
module load apptainer uv
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
cd "$OUT"

dir="r997_cmp/$(echo "$REGIONS" | tr ',' '_')"
rm -rf "$dir" && mkdir -p "$dir"
ped=trio/ceu.ped

uv run "$SRC/scripts/oracle_vcf.py" inputs --ped "$ped" --vcf "$VCF" --annot "$ANNOT" \
    --pop CEU --regions "$REGIONS" --out "$dir/in"

mkdir "$dir/perl"
cp "$dir/in/ceu.ped" "$dir/in/ceu.ws" "$dir/perl/"
(cd "$dir/perl" && apptainer exec --bind ../in:/in "$SIF" \
    perl /opt/ldg/r997-tiebreak/linkdatagen.pl -data m -pedfile ceu.ped \
    -whichSamplesFile ceu.ws -callFile /in/calls.brlmm -chip 1 -annotDir /in -pop CEU \
    -prog me,pl -binsize 0.3 -MendelErrors removeSNPs -outputDir out > perl.log 2>&1)

uv run --project "$SRC" linkdatagen run --ped "$ped" --vcf "$VCF" --annot "$ANNOT" \
# --sex-check off keeps the X calls of unknown-sex individuals, as r997 does (divergence 37).
    --pop CEU --regions "$REGIONS" --binsize 0.3 --mendel removeSNPs \
    --sex-check off --out "$dir/port"

status=0
uv run "$SRC/scripts/oracle_vcf.py" compare --perl "$dir/perl" --port "$dir/port" \
    --names "$dir/in/names.tsv" > "$dir/compare.txt" || status=$?
cat "$dir/compare.txt"
exit $status
