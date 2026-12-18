#!/bin/bash
# Time `linkdatagen run`'s VCF reader on genome-wide single-sample gVCFs (issue #11):
# the DeepTrio WGS gVCFs of the GIAB HG002 trio that Google publishes with DeepVariant
# 1.10.0 (GRCh38, about 1 GB each), read against a genome-wide version-2 annotation.
#
#   sbatch --export=ALL,OUT=<out>,SRC=<checkout>,ANNOT=<genome-wide v2 annotation> \
#     scripts/annotation/time_gvcf.sbatch
#
# With ROUTES=<OUT of validate_routes.sbatch>, also times one member's chromosome 22
# HaplotypeCaller and DeepVariant gVCFs and the joint DRAGEN VCF there, to compare the
# cost per record of each kind of file. Each timing runs REPEATS times (default 2):
#
#   hg002_direct     HG002's gVCF as published
#   hg002_sites      the same after `bcftools view -T sites --targets-overlap record`,
#                    which keeps every record overlapping an annotation site, so
#                    reference blocks and deletions that span a site stay; it must
#                    return the same calls as hg002_direct
#   trio             the three gVCFs together, as a family run reads them
#
# then a full `linkdatagen run` on the trio under /usr/bin/time. Everything goes to
# $OUT/gvcf_timing/; report.md has the table. The node type is pinned so timings from
# different runs compare; the job does not take a whole node, so other jobs can share it.
#SBATCH --job-name=time-gvcf
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --constraint=Icelake
#SBATCH --output=%x_%j.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}" "${ANNOT:?set ANNOT}"
REPEATS="${REPEATS:-2}"
POP="${POP:-EUR}"
module load bcftools/1.23 htslib/1.23 uv
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
cd "$OUT"
dir=gvcf_timing gvcf=gvcf
mkdir -p "$dir" "$gvcf"
results=$dir/results.jsonl
timeread() { uv run "$SRC/scripts/time_read_vcf.py" time --annot "$ANNOT" --out "$results" "$@"; }

GCS=https://storage.googleapis.com
PREFIX=case-study-outputs/1.10.0/deeptrio/wgs
md5b64() { openssl dgst -md5 -binary "$1" | base64; }

# Download a deepvariant bucket object to FILE unless FILE already has its MD5.
fetch_gcs() {
    local name=$1 file=$2 want
    want=$(curl -fsSL "$GCS/storage/v1/b/deepvariant/o/${name//\//%2F}?fields=md5Hash" \
        | sed -n 's/.*"md5Hash": *"\([^"]*\)".*/\1/p')
    [ -n "$want" ] || { echo "no md5 for $name" >&2; exit 1; }
    if [ -s "$file" ] && [ "$(md5b64 "$file")" = "$want" ]; then
        return
    fi
    curl -fsSL --retry 5 -o "$file.part" "$GCS/deepvariant/$name"
    [ "$(md5b64 "$file.part")" = "$want" ] || { echo "md5 mismatch: $name" >&2; exit 1; }
    mv "$file.part" "$file"
}

for f in HG002.child HG003.parent1 HG004.parent2; do
    for ext in g.vcf.gz g.vcf.gz.tbi; do
        fetch_gcs "$PREFIX/$f.$ext" "$gvcf/${f%%.*}.$ext"
    done
done
# HG002 is the son of HG003 and HG004; sample names as in the files.
child=$(bcftools query -l $gvcf/HG002.g.vcf.gz)
father=$(bcftools query -l $gvcf/HG003.g.vcf.gz)
mother=$(bcftools query -l $gvcf/HG004.g.vcf.gz)
printf 'GIAB %s 0 0 1 0\nGIAB %s 0 0 2 0\nGIAB %s %s %s 1 0\n' \
    "$father" "$mother" "$child" "$father" "$mother" > "$dir/giab_trio.ped"
ped=$dir/giab_trio.ped

# The prefilter: annotation positions, then HG002's records overlapping them.
sites=$dir/sites.tsv.gz
if [ ! -s "$sites.tbi" ]; then
    /usr/bin/time -v -o "$dir/sites.time" bash -c \
        "zcat '$ANNOT' | grep -v '^#' | awk -v OFS='\t' '{print \"chr\"\$1, \$2}' \
        | bgzip > '$sites' && tabix -f -s1 -b2 -e2 '$sites'"
fi
pre=$gvcf/HG002.sites.g.vcf.gz
/usr/bin/time -v -o "$dir/prefilter.time" bcftools view --threads 3 -T "$sites" \
    --targets-overlap record -Oz -o "$pre" "$gvcf/HG002.g.vcf.gz"
bcftools index -f -t "$pre"

for rep in $(seq 1 "$REPEATS"); do
    timeread --ped "$ped" --pop "$POP" --vcf "$gvcf/HG002.g.vcf.gz" --label "hg002_direct_$rep"
    timeread --ped "$ped" --pop "$POP" --vcf "$pre" --label "hg002_sites_$rep"
    timeread --ped "$ped" --pop "$POP" --vcf "$gvcf/HG002.g.vcf.gz" --vcf "$gvcf/HG003.g.vcf.gz" \
        --vcf "$gvcf/HG004.g.vcf.gz" --label "trio_$rep"
done

# The chromosome 22 gVCFs and joint VCF of the validate_routes run, for one member.
if [ -n "${ROUTES:-}" ]; then
    rped=$ROUTES/families/peds/pp_dragen.ped
    names=$ROUTES/routes/pp_illumina.names
    for rep in $(seq 1 "$REPEATS"); do
        for kind in hc dv; do
            f=$ROUTES/routes/$kind/2188.g.vcf.gz
            if [ -s "$f" ]; then
                timeread --ped "$rped" --pop CEU --regions 22 --sample-names "$names" \
                    --vcf "$f" --label "chr22_${kind}_gvcf_$rep"
            fi
        done
        timeread --ped "$rped" --pop CEU --regions 22 --label "chr22_dragen_joint_$rep" \
            --vcf "$ROUTES/families/data/CEPH1463.GRCh38.illumina-dragen.oa.vcf.gz"
    done
fi

# A whole family run on the trio, for end-to-end time and memory.
rm -rf "$dir/trio_run"
/usr/bin/time -v -o "$dir/trio_run.time" uv run --project "$SRC" linkdatagen run \
    --ped "$ped" --vcf "$gvcf/HG002.g.vcf.gz" --vcf "$gvcf/HG003.g.vcf.gz" \
    --vcf "$gvcf/HG004.g.vcf.gz" --annot "$ANNOT" --pop "$POP" --out "$dir/trio_run"

report=$dir/report.md
status=0
{
    printf '# read_vcf on genome-wide gVCFs\n\nAnnotation %s, --pop %s, node %s.\n\n' \
        "$(basename "$ANNOT")" "$POP" "$(hostname)"
    same=()
    for rep in $(seq 1 "$REPEATS"); do same+=(--same "hg002_direct_$rep,hg002_sites_$rep"); done
    uv run "$SRC/scripts/time_read_vcf.py" report "$results" "${same[@]}" || status=1
    printf '\n## Prefilter and full run\n\n'
    uv run "$SRC/scripts/family_check.py" usage --time "site list=$dir/sites.time" \
        --time "bcftools view -T (HG002)=$dir/prefilter.time" \
        --time "linkdatagen run (trio)=$dir/trio_run.time"
    printf '\nPrefiltered HG002: %s of %s records.\n\n' \
        "$(bcftools index -n "$pre")" "$(bcftools index -n "$gvcf/HG002.g.vcf.gz")"
    uv run "$SRC/scripts/family_check.py" counts --run "trio=$dir/trio_run/run.json" \
        --time "trio=$dir/trio_run.time"
} > "$report"
cat "$report"
exit $status
