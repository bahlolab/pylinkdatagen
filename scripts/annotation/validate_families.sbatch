#!/bin/bash
# End-to-end validation of `linkdatagen run` on public multi-generation WGS families
# prepared by families_prep.sbatch. One array task per case:
#
#   0 pp_dv_absent      Platinum Pedigree, HiFi DeepVariant, 22 members, --absent-as-ref
#   1 pp_dv             the same without --absent-as-ref
#   2 pp_dragen_absent  Platinum Pedigree, Illumina DRAGEN, 11 members, --absent-as-ref
#   3 pp_dragen         the same without --absent-as-ref
#   4 kg_chs            1000 Genomes CHS three-generation family (--pop CHS)
#   5 kg_mxl1           1000 Genomes MXL family m004/m009 (--pop MXL)
#   6 kg_mxl2           1000 Genomes MXL family m008/m011 (--pop MXL)
#
# r997 accepts only CEU, CHB, JPT and YRI for sequencing data, so the MXL frequencies
# are given to it in the CEU column; the column's name does not change the result.
#
# Each task (1) runs the port genome-wide; (2) compares it with r997-tiebreak on
# REGIONS (default 22,X), both starting from the port's called markers, as
# compare_r997_trio.sbatch does; (3) runs pedstats and MERLIN/MINX error checks on
# each sub-pedigree small enough for MERLIN; and (4) for the Platinum Pedigree, scores
# the planted dominant and recessive traits (families/trait, from family_check.py
# plant) with MERLIN and checks the peaks against the inheritance table; and (5) loads
# the port's PLINK files into PLINK 1.9 and plink2 with plink_check.py, which also
# expects PLINK 1.9 --mendel to find no errors. Results go to
# $OUT/families/<case>/summary.md; a task exits 1 if the r997 comparison, a LOD check
# or the PLINK check fails, after finishing every step.
#
#   jid=$(sbatch --parsable --array=0-6 --export=ALL,OUT=<out>,SRC=<checkout>,\
#   SIF=<oracle .sif>,ANNOT=<genome-wide v2 annotation> \
#     scripts/annotation/validate_families.sbatch)
#   sbatch --dependency=afterany:$jid --export=ALL,OUT=<out>,SRC=<checkout>,CASE=report \
#     scripts/annotation/validate_families.sbatch
#
# The report step (CASE=report) collects the summaries, a marker-count table and the
# DeepVariant vs DRAGEN genotype concordance into families/report.md; it runs after any
# outcome so that failures are reported too. MERLIN, MINX and pedstats must be on PATH
# or in ~/bin. SIF is the amd64 oracle image (see compare_r997_trio.sbatch).
#
# MENDEL (default removeSNPs) and BINSIZE (default 0.3) set the options of the r997
# comparison in step 2. COMPARE_ONLY=1 runs step 2 only, so that other settings can be
# compared cheaply; use a separate OUT for each setting. For example:
#
#   sbatch --parsable --array=1,4 --export=ALL,OUT=<out>,SRC=<checkout>,SIF=<sif>,\
#   ANNOT=<annotation>,MENDEL=removeGPF,COMPARE_ONLY=1 \
#     scripts/annotation/validate_families.sbatch
#SBATCH --job-name=families
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=%x_%A_%a.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
REGIONS="${REGIONS:-22,X}"
MENDEL="${MENDEL:-removeSNPs}"
BINSIZE="${BINSIZE:-0.3}"
COMPARE_ONLY="${COMPARE_ONLY:-0}"
module load apptainer uv plink plink2
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
export PATH="$HOME/bin:$PATH"
cd "$OUT"
peds=families/peds
data=families/data
fc() { uv run "$SRC/scripts/family_check.py" "$@"; }

CASES=(pp_dv_absent pp_dv pp_dragen_absent pp_dragen kg_chs kg_mxl1 kg_mxl2)
CASE="${CASE:-${CASES[${SLURM_ARRAY_TASK_ID:?set CASE or run as an array}]}}"

# --- report -------------------------------------------------------------------------

if [ "$CASE" = report ]; then
    report=families/report.md
    {
        printf '# Family validation\n\nCode %s, annotation %s.\n\n' \
            "$(git -C "$SRC" rev-parse --short HEAD)" "${ANNOT:-see run.json}"
        runs=()
        for c in "${CASES[@]}"; do
            [ -s "families/$c/port/run.json" ] && runs+=(--run "$c=families/$c/port/run.json")
        done
        if [ ${#runs[@]} -gt 0 ]; then
            fc counts "${runs[@]}"
            printf '\n'
        fi
        for c in "${CASES[@]}"; do
            [ -s "families/$c/summary.md" ] && cat "families/$c/summary.md" && printf '\n'
        done
        for mode in _absent ""; do
            a=families/pp_dv$mode/cmp/in b=families/pp_dragen$mode/cmp/in
            if [ -d "$a" ] && [ -d "$b" ]; then
                printf '## DeepVariant vs DRAGEN calls on %s%s\n\n' "$REGIONS" \
                    "${mode:+ (--absent-as-ref)}"
                fc concordance --a "$a" --b "$b" --ped-a "$a/pp_dv.ped" \
                    --ped-b "$b/pp_dragen.ped" --label-a DeepVariant --label-b DRAGEN
                printf '\n'
            fi
        done
    } > "$report"
    cat "$report"
    exit 0
fi

# --- one case -----------------------------------------------------------------------

: "${SIF:?set SIF to the oracle apptainer image}" "${ANNOT:?set ANNOT}"
absent=()
case "$CASE" in
pp_dv*)     ped=pp_dv;     vcf=$data/CEPH1463.GRCh38.deepvariant.glnexus.oa.vcf.gz
            pop=CEU; perl_pop=CEU; subpeds="pp_core pp_g4a pp_g4b"; lod=yes ;;
pp_dragen*) ped=pp_dragen; vcf=$data/CEPH1463.GRCh38.illumina-dragen.oa.vcf.gz
            pop=CEU; perl_pop=CEU; subpeds="pp_core"; lod=yes ;;
kg_chs)     ped=kg_chs;  vcf=families/kg/kg_chs.bcf;  pop=CHS; perl_pop=CHB
            subpeds="kg_chs"; lod=no ;;
kg_mxl*)    ped=$CASE;   vcf=families/kg/$CASE.bcf;   pop=MXL; perl_pop=CEU
            subpeds="$CASE"; lod=no ;;
*) echo "unknown case $CASE" >&2; exit 2 ;;
esac
[[ "$CASE" == *_absent ]] && absent=(--absent-as-ref)

dir=families/$CASE
rm -rf "$dir" && mkdir -p "$dir"
summary=$dir/summary.md
failed=0
printf '## %s\n\nPedigree %s, VCF %s, --pop %s%s. Comparison with --mendel %s --binsize %s.\n\n' \
    "$CASE" "$ped" "$(basename "$vcf")" "$pop" "${absent:+, ${absent[*]}}" "$MENDEL" \
    "$BINSIZE" > "$summary"

# 1. The port, genome-wide.
if [ "$COMPARE_ONLY" != 1 ]; then
    uv run --project "$SRC" linkdatagen run --ped "$peds/$ped.ped" --vcf "$vcf" \
        --annot "$ANNOT" --pop "$pop" "${absent[@]}" --out "$dir/port"
fi

# 2. r997-tiebreak against the port on REGIONS, from the port's called markers.
cmp=$dir/cmp
uv run "$SRC/scripts/oracle_vcf.py" inputs --ped "$peds/$ped.ped" --vcf "$vcf" \
    --annot "$ANNOT" --pop "$pop" --perl-pop "$perl_pop" --regions "$REGIONS" \
    "${absent[@]}" --out "$cmp/in"
mkdir "$cmp/perl"
cp "$cmp/in/$ped.ped" "$cmp/in/$ped.ws" "$cmp/perl/"
(cd "$cmp/perl" && apptainer exec --bind ../in:/in "$SIF" \
    perl /opt/ldg/r997-tiebreak/linkdatagen.pl -data m -pedfile "$ped.ped" \
    -whichSamplesFile "$ped.ws" -callFile /in/calls.brlmm -chip 1 -annotDir /in \
    -pop "$perl_pop" -prog me,pl -binsize "$BINSIZE" -MendelErrors "$MENDEL" \
    -outputDir out > perl.log 2>&1)
# --sex-check off keeps the X calls of unknown-sex individuals, as r997 does (divergence 37).
uv run --project "$SRC" linkdatagen run --ped "$peds/$ped.ped" --vcf "$vcf" \
    --annot "$ANNOT" --pop "$pop" "${absent[@]}" --regions "$REGIONS" --binsize "$BINSIZE" \
    --mendel "$MENDEL" --sex-check off --out "$cmp/port"
if uv run "$SRC/scripts/oracle_vcf.py" compare --perl "$cmp/perl" --port "$cmp/port" \
    --names "$cmp/in/names.tsv" > "$cmp/compare.txt"; then
    printf -- '- r997-tiebreak on %s: PASS (`cmp/compare.txt`).\n' "$REGIONS" >> "$summary"
else
    printf -- '- r997-tiebreak on %s: FAIL, see `cmp/compare.txt`.\n' "$REGIONS" >> "$summary"
    failed=1
fi

if [ "$COMPARE_ONLY" = 1 ]; then
    cat "$summary"
    exit $failed
fi

# 3. pedstats and MERLIN (MINX on X) error checks on each sub-pedigree.
for sub in $subpeds; do
    m=$dir/merlin_$sub
    fc subped --merlin "$dir/port/merlin" --keep "$peds/$sub.ped" --out "$m"
    total=0
    for dat in "$m"/merlin_*.dat; do
        f=${dat%.dat}
        prog=merlin xflag=()
        [[ "$(basename "$f")" == merlin_23_* ]] && prog=minx xflag=(--chromosomeX)
        pedstats -d "$f.dat" -p "$f.ped" "${xflag[@]}" > "$f.pedstats.out" 2>&1
        $prog -d "$f.dat" -p "$f.ped" -f "$f.freq" -m "$f.map" --error \
            --prefix "$f.check" > "$f.check.out" 2>&1
        total=$((total + $(wc -l < "$f.check.err") - 1))
    done
    printf -- '- MERLIN/MINX on %s (%s individuals): %s unlikely genotypes.\n' \
        "$sub" "$(wc -l < "$peds/$sub.ped")" "$total" >> "$summary"
done

# 4. Planted traits (Platinum Pedigree only), on the G1 to G3 pedigree.
if [ "$lod" = yes ]; then
    for model in dominant recessive; do
        uv run "$SRC/scripts/lod_check.py" lods --merlin "$dir/merlin_pp_core" \
            --ped families/trait/$model.ped --model "$model" --out "$dir/lod_$model.tsv"
        fc lodcheck --lods "$dir/lod_$model.tsv" --expected families/trait/$model.tsv \
            --loci families/trait/loci.tsv --model "$model" >> "$summary" || failed=1
    done
fi

# 5. PLINK 1.9 and plink2 read the genome-wide PLINK files as written. The port ran
# with its default --mendel removeSNPs, so PLINK must find no Mendel errors either.
uv run "$SRC/scripts/plink_check.py" --plink "$dir/port/plink" --mendel \
    --work "$dir/plink_check" >> "$summary" || failed=1

cat "$summary"
exit $failed
