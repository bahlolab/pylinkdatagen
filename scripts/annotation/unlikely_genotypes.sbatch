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
#   MODE     full (default), or classify to run only `classify` and `report` on the
#            existing unlikely/evidence.tsv, with no network; the evidence must come from
#            the same version of the script, because the rules read what `evidence` stored
#   CASES    cases to read (default: all seven)
#   N, SEED  sample size (default 60) and seed (default 79)
#   SEGDUP   BED or UCSC genomicSuperDups table; by default the public GRCh38 table is
#            downloaded to $OUT, and SEGDUP=none skips the check
#   ANNOT    the annotation file of the runs, to look for positions the build removed
#   RAW_URL  template of the public raw 1000 Genomes call set (with {chrom}), read by
#            region over HTTPS for DP, GQ and AD; defaults to the public NYGC call set, none skips it
#SBATCH --job-name=unlikely-genotypes
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=%x_%j.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
: "${FAMILIES:?set FAMILIES to the families folder}"
CASES="${CASES:-kg_chs kg_mxl1 kg_mxl2 pp_dv pp_dv_absent pp_dragen pp_dragen_absent}"
N="${N:-60}"
SEED="${SEED:-79}"
SEGDUP="${SEGDUP:-}"
RAW_DEFAULT=http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_{chrom}.recalibrated_variants.vcf.gz
RAW_URL="${RAW_URL:-$RAW_DEFAULT}"
module load bcftools/1.23 uv
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
mkdir -p "$OUT/unlikely"
cd "$OUT"
ug() { uv run "$SRC/scripts/unlikely_genotypes.py" "$@"; }

if [ "${MODE:-full}" = classify ]; then
    ug classify --out unlikely
    ug report --out unlikely
    exit 0
fi

if [ -z "$SEGDUP" ]; then
    SEGDUP="$OUT/genomicSuperDups.hg38.txt.gz"
    [ -s "$SEGDUP" ] || curl -sSfL --retry 5 -o "$SEGDUP" \
        https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/genomicSuperDups.txt.gz
fi

evidence=(--families "$FAMILIES" --out unlikely)
[ "$SEGDUP" != none ] && evidence+=(--segdup "$SEGDUP")
[ -n "${ANNOT:-}" ] && evidence+=(--annot "$ANNOT")
[ "$RAW_URL" != none ] && evidence+=(--raw-url "$RAW_URL")

# shellcheck disable=SC2086
ug list --families "$FAMILIES" --out unlikely --cases $CASES
ug sample --out unlikely --n "$N" --seed "$SEED"
ug evidence "${evidence[@]}"
ug classify --out unlikely
ug report --out unlikely
grep -c . unlikely/unlikely.tsv unlikely/sample.tsv unlikely/classified.tsv
