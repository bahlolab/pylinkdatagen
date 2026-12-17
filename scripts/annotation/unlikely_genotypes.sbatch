#!/bin/bash
# Explain the MERLIN `--error` unlikely genotypes of the family validation runs
# (validate_families.sbatch). Light work: it reads text tables and small VCF regions.
#
#   sbatch --export=ALL,OUT=<out>,SRC=<checkout>,FAMILIES=<families folder> \
#     scripts/annotation/unlikely_genotypes.sbatch
#
# FAMILIES is the `families/` folder of validate_families.sbatch (the cases' `merlin_*`
# folders must hold the `.check.err` files). The job writes tables and `report.md` to
# $OUT/unlikely. Optional variables:
#   CASES    cases to read (default: all seven)
#   N, SEED  sample size (default 60) and seed (default 79)
#   SEGDUP   BED or UCSC genomicSuperDups table; by default the public GRCh38 table is
#            downloaded to $OUT, and SEGDUP=none skips the check
#   ANNOT    the annotation file of the runs, to look for positions the build removed
#   RAW_URL  template of the public raw 1000 Genomes call set (with {chrom}), read by
#            region over HTTPS for DP, GQ and AD; empty skips it
#SBATCH --job-name=unlikely-genotypes
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=4:00:00
#SBATCH --output=%x_%j.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
: "${FAMILIES:?set FAMILIES to the families folder}"
CASES="${CASES:-kg_chs kg_mxl1 kg_mxl2 pp_dv pp_dv_absent pp_dragen pp_dragen_absent}"
N="${N:-60}"
SEED="${SEED:-79}"
SEGDUP="${SEGDUP:-}"
RAW_URL="${RAW_URL:-}"
module load bcftools uv
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
mkdir -p "$OUT/unlikely"
cd "$OUT"
ug() { uv run "$SRC/scripts/unlikely_genotypes.py" "$@"; }

if [ -z "$SEGDUP" ]; then
    SEGDUP="$OUT/genomicSuperDups.hg38.txt.gz"
    [ -s "$SEGDUP" ] || curl -sSfL --retry 5 -o "$SEGDUP" \
        https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/genomicSuperDups.txt.gz
fi

evidence=(--families "$FAMILIES" --out unlikely)
[ "$SEGDUP" != none ] && evidence+=(--segdup "$SEGDUP")
[ -n "${ANNOT:-}" ] && evidence+=(--annot "$ANNOT")
[ -n "$RAW_URL" ] && evidence+=(--raw-url "$RAW_URL")

# shellcheck disable=SC2086
ug list --families "$FAMILIES" --out unlikely --cases $CASES
ug sample --out unlikely --n "$N" --seed "$SEED"
ug evidence "${evidence[@]}"
ug classify --out unlikely
ug report --out unlikely
grep -c . unlikely/unlikely.tsv unlikely/sample.tsv unlikely/classified.tsv
