#!/bin/bash
# Gene-drop simulation of false exclusion, false positives and fault detection
# (scripts/gene_drop.py; docs/testing.md, "Gene-drop simulation"). One script, four
# steps chosen with MODE, each submitted separately:
#
#   prepare  array 1-23 (23 is X): founder haplotypes and an annotation subset for one
#            chromosome, written to $OUT/data. Needs PANEL, SAMPLES and ANNOT.
#   plan     one job: writes $OUT/plan.tsv, one row per unit of work (a replicate on
#            one chromosome) and prints the row count.
#   run      array: task i does plan rows i*BUNDLE to (i+1)*BUNDLE - 1 and writes
#            results under $OUT/results. Finished units are skipped, so a failed or
#            cancelled array can be submitted again unchanged.
#   report   one job: aggregates $OUT/results into $OUT/report/report.md and
#            summary.tsv; exits 1 if a pass criterion fails.
#
# Variables, passed with --export=ALL,NAME=value,...:
#   OUT         work folder (required). Holds data/, plan.tsv, results/, work/, report/.
#   SRC         pylinkdatagen checkout (required).
#   MODE        prepare, plan, run or report (required).
#   PANEL       prepare: phased panel path with {chrom} for the chromosome name, e.g.
#               /path/1kGP_high_coverage_Illumina.chr{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
#               (chrom is 1 to 22; the file's own `chr` prefix goes in the template).
#   PANEL_X     prepare: the chromosome X panel file, whose name differs (the real file
#               is ...chrX.filtered.SNV_INDEL_SV_phased_panel.v2.vcf.gz). Required.
#   SAMPLES     prepare: sample table with population labels (1000 Genomes style).
#   ANNOT       prepare: the genome-wide version-2 GRCh38 annotation (.tsv.gz).
#   POPULATION  prepare: sample population for the founders (default CEU).
#   MAP_MAT, MAP_PAT  prepare: optional deCODE maternal and paternal maps
#               (decode2019_mat_hg38.txt.gz, decode2019_pat_hg38.txt.gz). Without them
#               the annotation's cm_male and cm_female columns are used if it has them,
#               and its average cm otherwise. Give both or neither. The paternal map has
#               no X, so X reads the maternal map only.
#   POP         run: the annotation population for allele frequencies (default EUR).
#   BUNDLE      run: plan rows per array task (default 14).
#   RERUNS      run: merlin --simulate reruns per alternative replicate (default 25).
#   THIN        run: fault runs keep every THIN-th annotation site (default 10).
#   KEEP_WORK   run: set to 1 to keep each unit's folder under $OUT/work.
#   ALT_REPS, NULL_REPS, FAULT_REPS   plan: replicates per alternative scenario, per
#               null family and per fault design (defaults 200, 100 and 30).
#   REPS        plan: space-separated SCENARIO=N overrides, e.g. null_dom4g=40.
#
# MERLIN 1.1.2 (merlin, minx and pedwipe) must be on PATH or in ~/bin
# (scripts/build_merlin.sh). Submit, with `jid=$(sbatch --parsable ...)`:
#
#   E=ALL,OUT=<out>,SRC=<checkout>
#   p=$(sbatch --parsable --array=1-23 --mem=24G --time=04:00:00 \
#     --export=$E,MODE=prepare,PANEL=<panel template>,PANEL_X=<chrX panel>,SAMPLES=<table>,ANNOT=<annotation> \
#     scripts/annotation/gene_drop.sbatch)
#   q=$(sbatch --parsable --dependency=afterok:$p --export=$E,MODE=plan \
#     scripts/annotation/gene_drop.sbatch)
#   # rows = the plan's row count; with the defaults it is 12,230, so 874 tasks of 14
#   sbatch --dependency=afterok:$q --array=0-873%100 --export=$E,MODE=run,POP=EUR \
#     scripts/annotation/gene_drop.sbatch
#   sbatch --dependency=afterany:<run job id> --export=$E,MODE=report \
#     scripts/annotation/gene_drop.sbatch
#SBATCH --job-name=gene_drop
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=%x_%A_%a.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
: "${MODE:?set MODE to prepare, plan, run or report}"
module load uv
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
export PATH="$HOME/bin:$PATH"
mkdir -p "$OUT"
cd "$OUT"
gd() { uv run "$SRC/scripts/gene_drop.py" "$@"; }

case "$MODE" in
prepare)
    : "${PANEL:?set PANEL}" "${PANEL_X:?set PANEL_X}" "${SAMPLES:?set SAMPLES}" "${ANNOT:?set ANNOT}"
    chrom=${SLURM_ARRAY_TASK_ID:?run as an array 1-23}
    [ "$chrom" = 23 ] && chrom=X
    maps=()
    if [ -n "${MAP_MAT:-}" ] || [ -n "${MAP_PAT:-}" ]; then
        maps=(--map-mat "${MAP_MAT:?set MAP_MAT too}" --map-pat "${MAP_PAT:?set MAP_PAT too}")
    fi
    gd prepare --chrom "$chrom" --panel-template "$PANEL" --panel-x "$PANEL_X" \
        --samples "$SAMPLES" \
        --population "${POPULATION:-CEU}" --annotation "$ANNOT" "${maps[@]}" \
        --out "$OUT/data"
    ;;
plan)
    reps=()
    [ -n "${ALT_REPS:-}" ] && reps+=(--alt-reps "$ALT_REPS")
    [ -n "${NULL_REPS:-}" ] && reps+=(--null-reps "$NULL_REPS")
    [ -n "${FAULT_REPS:-}" ] && reps+=(--fault-reps "$FAULT_REPS")
    for r in ${REPS:-}; do reps+=(--reps "$r"); done
    gd plan --out "$OUT/plan.tsv" "${reps[@]}"
    rows=$(($(wc -l < "$OUT/plan.tsv") - 1))
    bundle=${BUNDLE:-14}
    echo "$rows rows; use --array=0-$(((rows + bundle - 1) / bundle - 1)) with BUNDLE=$bundle"
    ;;
run)
    command -v merlin minx pedwipe > /dev/null
    bundle=${BUNDLE:-14}
    first=$((${SLURM_ARRAY_TASK_ID:?run as an array} * bundle))
    keep=()
    [ "${KEEP_WORK:-0}" = 1 ] && keep+=(--keep-work)
    gd run --data "$OUT/data" --plan "$OUT/plan.tsv" --first "$first" --count "$bundle" \
        --pop "${POP:-EUR}" --reruns "${RERUNS:-25}" --thin "${THIN:-10}" "${keep[@]}" \
        --out "$OUT"
    ;;
report)
    gd report --results "$OUT/results" --plan "$OUT/plan.tsv" --out "$OUT/report"
    ;;
*)
    echo "unknown MODE $MODE" >&2
    exit 2
    ;;
esac
