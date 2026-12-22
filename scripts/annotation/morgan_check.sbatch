#!/bin/bash
# Check that lm_markers of MORGAN 2.9 reads the files of `linkdatagen run --prog morgan`
# and finds the planted traits of the CEPH 1463 Platinum Pedigree.
#
# The inputs are those of validate_families.sbatch, prepared by families_prep.sbatch
# under $OUT/families: the open-access DeepVariant VCF, the pedigree files and the
# planted dominant and recessive traits of `family_check.py plant`. For each trait the
# job runs two pedigrees on the chromosome of the planted locus:
#
#   core   generations 1 to 3 (11 members), the pedigree that MERLIN also reads
#   whole  the whole family (22 members), with unknown affection in generation 4
#
# Each run (1) writes the pedigree file with the planted affection status; (2) runs
# `linkdatagen run --prog merlin,morgan` on that chromosome; (3) runs lm_markers on the
# MORGAN files as runmorgan.sh does; (4) reads the LOD at each marker with
# morgan_check.py, which takes the marker names from the MERLIN map of the same run;
# and (5) checks with `family_check.py lodcheck` that the planted locus is in a peak
# and that the peaks match the expected intervals on that chromosome. The maximum LOD
# must also be above 0. Results go to $OUT/morgan/<trait>_<pedigree>/ and
# $OUT/morgan/summary.md. The job exits 1 if a step or a check failed, after it
# finished every run.
#
#   sbatch --export=ALL,OUT=<out>,SRC=<checkout>,ANNOT=<genome-wide v2 annotation> \
#     scripts/annotation/morgan_check.sbatch
#
# lm_markers is built once into $OUT/morgan/bin by scripts/build_morgan.sh, which needs
# gcc, make and curl. The trait models are those of lod_check.py, with a small
# penetrance in place of 0 and 0.999 in place of 1, because a Monte Carlo sampler
# cannot leave a state of probability 0. The disease allele frequency is 0.0001. The
# penetrance without the trait genotype (the phenocopy rate) is 0.001 for the
# dominant trait and 0.0000001 for the recessive trait. With 0.001, two phenocopies
# are more likely than two carrier parents at this allele frequency, and the
# recessive LOD is then about 0 at every position. ITERATIONS and
# BURN_IN set the Monte Carlo iterations (default: r997's 30000 and 1000). FAMILIES,
# VCF, POP, ABSENT and MODELS name other inputs, for a trial on a small family.
#
# MORGAN 2.9 reads at most 500 markers on a chromosome. The default bin of 0.3 cM
# selects more than that on chromosomes 5 and 9, so the job selects one marker in
# each BINSIZE cM (default 0.6) and runs the MORGAN build as it is downloaded.
#SBATCH --job-name=morgan-check
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=8:00:00
#SBATCH --output=%x_%j.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}" "${ANNOT:?set ANNOT}"
FAMILIES="${FAMILIES:-families}"
VCF="${VCF:-$FAMILIES/data/CEPH1463.GRCh38.deepvariant.glnexus.oa.vcf.gz}"
POP="${POP:-CEU}"
ABSENT="${ABSENT-"--absent-as-ref"}"
MODELS="${MODELS:-dominant recessive}"
BINSIZE="${BINSIZE:-0.6}"
if command -v module >/dev/null; then module load uv; fi
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
cd "$OUT"

work=morgan
mkdir -p "$work"
if [ ! -x "$work/bin/lm_markers" ]; then
    bash "$SRC/scripts/build_morgan.sh" "$work/bin"
fi
PATH="$PWD/$work/bin:$PATH"

penetrances() {
    case "$1" in
    dominant)  echo 0.001,0.999,0.999 ;;
    recessive) echo 0.0000001,0.0000001,0.999 ;;
    *) echo "unknown model $1" >&2; exit 2 ;;
    esac
}
mc() { uv run "$SRC/scripts/morgan_check.py" "$@"; }
fc() { uv run "$SRC/scripts/family_check.py" "$@"; }

summary=$work/summary.md
failed=0
printf '## MORGAN lm_markers on the planted traits\n\n' > "$summary"

# One trait on one pedigree. It runs in a subshell with `set -e` and outside an `if`,
# because bash ignores `set -e` inside a condition. A failed step is recorded, and
# the other runs go on.
run_case() {
    local model=$1 pedigree=$2 source=$3 chrom=$4
    local dir=$work/${model}_$pedigree stem=${model}_$pedigree
    rm -rf "$dir" && mkdir -p "$dir"
    mc pedigree --ped "$source" --trait "$FAMILIES/trait/$model.ped" --out "$dir/$stem.ped"
    # ABSENT is unquoted, so that an empty value adds no argument.
    # shellcheck disable=SC2086
    uv run --project "$SRC" linkdatagen run --ped "$dir/$stem.ped" --vcf "$VCF" \
        --annot "$ANNOT" --pop "$POP" $ABSENT --regions "$chrom" --prog merlin,morgan \
        --binsize "$BINSIZE" \
        --morgan-penetrances "$(penetrances "$model")" \
        --morgan-disease-freqs 0.9999,0.0001 \
        ${ITERATIONS:+--morgan-iterations "$ITERATIONS"} \
        ${BURN_IN:+--morgan-burn-in "$BURN_IN"} --out "$dir/run"
    (cd "$dir/run/morgan" && bash runmorgan.sh > lm_markers.out 2>&1)
    mc lods --output "$dir/run/morgan/lm_markers.out" \
        --map "$dir/run/merlin/merlin_${chrom}_$stem.map" --out "$dir/lods.tsv"
    fc lodcheck --lods "$dir/lods.tsv" --expected "$work/expected_$model.tsv" \
        --loci "$FAMILIES/trait/loci.tsv" --model "$model" >> "$summary"
    awk -F'\t' 'NR > 1 && (NR == 2 || $4 + 0 > max) { max = $4 + 0 } END { exit !(max > 0) }' \
        "$dir/lods.tsv"
}

for model in $MODELS; do
    chrom=$(awk -F'\t' -v m="$model" '$1 == m { print $2 }' "$FAMILIES/trait/loci.tsv")
    awk -F'\t' -v c="$chrom" 'NR == 1 || $1 == c' "$FAMILIES/trait/$model.tsv" \
        > "$work/expected_$model.tsv"
    for pedigree in core whole; do
        if [ "$pedigree" = core ]; then
            source=$FAMILIES/trait/$model.ped
        else
            source=$FAMILIES/peds/pp_dv.ped
        fi
        printf '%s, %s pedigree, chromosome %s:\n\n' "$model" "$pedigree" "$chrom" >> "$summary"
        set +e
        (set -e; run_case "$model" "$pedigree" "$source" "$chrom")
        status=$?
        set -e
        if [ "$status" -ne 0 ]; then
            printf -- '- FAIL: a step stopped or the maximum LOD is not above 0\n' >> "$summary"
            failed=1
        fi
        printf '\n' >> "$summary"
    done
done

cat "$summary"
exit $failed
