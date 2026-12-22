#!/bin/bash
# Run a suite of scripts/benchmark.py as a batch job: the `genome` suite by default, the
# 1000 Genomes CEU trio on hg19, chromosomes 1 to 22 and X, through r997 and
# `linkdatagen`. The job only sets variables and runs the two commands of
# docs/benchmarks.md, `prepare` and `run`:
#
#   sbatch --export=ALL,OUT=<out>,SRC=<checkout>,PYLINKDATAGEN_ORACLE_SIF=<oracle.sif> \
#     scripts/annotation/benchmark_genome.sbatch
#
# Variables:
#   OUT                       work and results folder (required)
#   SRC                       the pylinkdatagen checkout (required)
#   PYLINKDATAGEN_CACHE       cache of the prepared inputs (default $OUT/cache)
#   PYLINKDATAGEN_ORACLE_SIF  apptainer image of the oracle; when it is set, r997 runs
#                             with apptainer, else with podman (docs/benchmarks.md says
#                             how to make the image)
#   SUITE                     suite to prepare and run (default genome)
#   MODE                      prepare, run or all (default all)
#   JOBS                      BAM windows read at a time (default the CPUs of the job)
#   REPEAT                    runs of each program (default 3)
#   R997_LIMIT                seconds after which one r997 run is stopped (default 14400,
#                             4 hours: four r997 runs, three timed and one untimed, of
#                             at most 4 hours each leave 8 hours of the 24 for `prepare`
#                             and `linkdatagen`)
#   TEST_REGIONS              optional, space separated CONTIG:START-END regions, for a
#                             small trial; use a cache folder of its own
#   ANNOT_RELEASE             optional release tag of the annotation
#
# The report is $OUT/results/report.md. The compute nodes need access to the internet,
# because `prepare` reads the public BAM files over HTTPS. The #SBATCH values below are
# a starting point.
#SBATCH --job-name=benchmark-genome
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=%x_%j.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
# The job changes to SRC below, so every path is made absolute first.
mkdir -p "$OUT"
OUT="$(realpath "$OUT")"
SRC="$(realpath "$SRC")"
if [ -n "${PYLINKDATAGEN_ORACLE_SIF:-}" ]; then
    if [ ! -f "$PYLINKDATAGEN_ORACLE_SIF" ]; then
        echo "PYLINKDATAGEN_ORACLE_SIF does not name a file: $PYLINKDATAGEN_ORACLE_SIF" >&2
        exit 1
    fi
    PYLINKDATAGEN_ORACLE_SIF="$(realpath "$PYLINKDATAGEN_ORACLE_SIF")"
    export PYLINKDATAGEN_ORACLE_SIF
fi
if command -v module > /dev/null 2>&1; then
    module load uv samtools bcftools htslib apptainer
fi
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
PYLINKDATAGEN_CACHE="${PYLINKDATAGEN_CACHE:-$OUT/cache}"
mkdir -p "$PYLINKDATAGEN_CACHE"
PYLINKDATAGEN_CACHE="$(realpath "$PYLINKDATAGEN_CACHE")"
export PYLINKDATAGEN_CACHE
SUITE="${SUITE:-genome}"
MODE="${MODE:-all}"
JOBS="${JOBS:-${SLURM_CPUS_PER_TASK:-4}}"
REPEAT="${REPEAT:-3}"
R997_LIMIT="${R997_LIMIT:-14400}"
TEST_REGIONS="${TEST_REGIONS:-}"
ANNOT_RELEASE="${ANNOT_RELEASE:-}"

case "$MODE" in
    prepare | run | all) ;;
    *) echo "MODE must be prepare, run or all, not $MODE" >&2; exit 1 ;;
esac
cd "$SRC"

prepare_args=(--suite "$SUITE" --jobs "$JOBS")
for region in $TEST_REGIONS; do
    prepare_args+=(--test-region "$region")
done
if [ -n "$ANNOT_RELEASE" ]; then
    prepare_args+=(--annot-release "$ANNOT_RELEASE")
fi

if [ "$MODE" != run ]; then
    uv run scripts/benchmark.py prepare "${prepare_args[@]}"
fi
if [ "$MODE" != prepare ]; then
    uv run scripts/benchmark.py run --suite "$SUITE" --repeat "$REPEAT" \
        --r997-limit "$R997_LIMIT" --out "$OUT/results"
fi
