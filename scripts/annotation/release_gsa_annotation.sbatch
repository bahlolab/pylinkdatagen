#!/bin/bash
# Build the Global Screening Array (GSA) annotation for a release: one version-2 array
# annotation for the four public GSA manifests (v1.0 to v4.0), on GRCh37 (the default) or
# GRCh38. The GRCh37 file has frequencies from the 1000 Genomes phase 3 panel and the
# lifted deCODE map. The GRCh38 file has frequencies from the 30x panel and the native
# deCODE map. The script writes only under OUT, never into the shared inputs.
#
#   sbatch --export=ALL,BUILD=<GRCh37|GRCh38>,OUT=<out>,SRC=<checkout at the release tag>,\
#   INPUTS=<folder with sites/ panel/ meta/>,MANIFESTS=<folder with the manifests> \
#     scripts/annotation/release_gsa_annotation.sbatch
#
# INPUTS is the folder that release_annotation.sbatch reads with the same BUILD. For
# GRCh37 it holds sites/ and panel/ from grch37_1kg_sites.sbatch, and
# meta/decode2019_*_hg19 maps from lift_map.py. For GRCh38 it holds sites/ from
# grch38_1kg_sites.sbatch, panel/ from grch38_1kg_panel.sbatch, and
# meta/decode2019_*_hg38 maps from decode_map.py. MANIFESTS holds the four manifest CSVs
# of the build under the names that Illumina publishes (see MANIFEST_SUMS below).
# Download them from the product files pages of the chip at support.illumina.com; they
# need no login. The job checks their SHA-256 before it reads them. PREVIOUS is
# optional: an earlier build to compare with.
#
# The header date comes from the commit time of SRC (SOURCE_DATE_EPOCH), so two builds
# at one commit give the same bytes. The job writes
# OUT/annot/grch37_gsa_v1-v4_1kg_p3_decode2019.tsv.gz (GRCh37) or
# OUT/annot/grch38_gsa_v1-v4_1kg30x_decode2019.tsv.gz (GRCh38) and its .sha256 file. Beside them
# it writes <stem>.report.json (the counts of `annot from-manifest`) and
# <stem>.compare.txt with the size, the SHA-256, the number of markers, and whether the
# data rows equal those of PREVIOUS. The names carry the stem, so that OUT can be the
# folder of release_annotation.sbatch without a clash on compare.txt.
#SBATCH --job-name=release-gsa-annot
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=2:00:00
#SBATCH --output=%x_%j.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
: "${INPUTS:?set INPUTS to the folder with sites/, panel/ and meta/}"
: "${MANIFESTS:?set MANIFESTS to the folder with the four GSA manifests}"
module load uv
mkdir -p "$OUT"
OUT=$(realpath "$OUT") SRC=$(realpath "$SRC") INPUTS=$(realpath "$INPUTS")
MANIFESTS=$(realpath "$MANIFESTS")
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
if [ -n "$(git -C "$SRC" status --porcelain)" ]; then
    echo "$SRC has uncommitted changes; build from a clean checkout of the tag" >&2
    exit 1
fi
SOURCE_DATE_EPOCH=$(git -C "$SRC" log -1 --format=%ct)
export SOURCE_DATE_EPOCH

# The public manifests of GSA v1.0, v2.0, v3.0 and v4.0 on the chosen build. The GRCh38
# build passes no header options, so it keeps the command's GRCh38 defaults, as
# release_annotation.sbatch does.
BUILD="${BUILD:-GRCh37}"
case "$(echo "$BUILD" | tr A-Z a-z)" in grch38) BUILD=GRCh38 ;; grch37) BUILD=GRCh37 ;; esac
case "$BUILD" in
GRCh37)
    stem=grch37_gsa_v1-v4_1kg_p3_decode2019 map_build=hg19
    MANIFEST_SUMS="39be0e10c92c9cf677e9c49fcd9cfaccfd2e7685816a41d353ac19c30bcae6ef  GSA-24v1-0_C1.csv
b26201d90c5ece4f6cc251b7c0410e9b2a8f192f60e3d61b81978cf2d7d383e3  GSA-24v2-0_A1.csv
b8b38edce48b0a1afbd5dd725db19545590efc7fa63d1a5015cd3fed36604c1c  GSA-24v3-0_A1.csv
9f5ff8ff31128fc78e57de16dd40257ff3edcd04c9e8db602bd29b8ab09af2c0  GSA-48v4-0_20085471_D1.csv"
    header_options=(--build GRCh37
        --panel 1000G_phase3_biallelic_snv_maf0.05
        --frequencies 1000G_phase3
        --phase3-deletions
        --map-name "decode2019_avg_hg38 lifted to hg19 (hg38ToHg19 chain; interpolated; X is female)")
    ;;
GRCh38)
    stem=grch38_gsa_v1-v4_1kg30x_decode2019 map_build=hg38
    MANIFEST_SUMS="5c2669b34908716bdfde1545f86860cc2daa06671723da39554519e71ec4b5e9  GSA-24v1-0_C2.csv
4c4b971401e523566ba1dae8cdc2b428728e7be5714971a92671be27f4142d01  GSA-24v2-0_A2.csv
74b8d88bd65f0178cff4e1aacd46c0a658e8e82a6df813140feb7e9998515ecd  GSA-24v3-0_A2.csv
8f2a4ca570c4aa14287e1130ce27108003c530f6eb4fc3b0c8156243ab028da4  GSA-48v4-0_20085471_D2.csv"
    header_options=()
    ;;
*)
    echo "BUILD must be GRCh37 or GRCh38, not $BUILD" >&2
    exit 1
    ;;
esac
echo "BUILD $BUILD"
while read -r _ file; do
    if [ ! -f "$MANIFESTS/$file" ]; then
        echo "BUILD is $BUILD, which needs $file, but $MANIFESTS has no such file; check BUILD and MANIFESTS" >&2
        exit 1
    fi
done <<< "$MANIFEST_SUMS"
(cd "$MANIFESTS" && echo "$MANIFEST_SUMS" | sha256sum -c -)
manifests=()
while read -r _ file; do
    manifests+=(--manifest "$MANIFESTS/$file")
done <<< "$MANIFEST_SUMS"

sites=() panel=()
for c in $(seq 1 22) X; do
    sites+=("$INPUTS/sites/chr$c.tsv.gz")
    panel+=(--panel-vcf "$INPUTS/panel/chr$c.sites.bcf")
done
name="$stem.tsv.gz"
annot="annot/$name"
if [ -n "${PREVIOUS:-}" ]; then
    PREVIOUS=$(realpath "$PREVIOUS")
    gzip -t "$PREVIOUS" || { echo "PREVIOUS is not a readable gzip file" >&2; exit 1; }
    [ "$PREVIOUS" != "$OUT/$annot" ] || { echo "PREVIOUS is the output file" >&2; exit 1; }
fi
cd "$OUT"
mkdir -p annot

# The header options are those of the same build in release_annotation.sbatch.
uv run --locked --project "$SRC" linkdatagen annot from-manifest "${sites[@]}" \
    "${manifests[@]}" \
    --map "$INPUTS/meta/decode2019_avg_$map_build.txt.gz" \
    --male-map "$INPUTS/meta/decode2019_pat_$map_build.txt.gz" \
    --female-map "$INPUTS/meta/decode2019_mat_$map_build.txt.gz" \
    "${panel[@]}" ${header_options[@]+"${header_options[@]}"} \
    --out "$annot" --report "annot/$stem.report.json"
(cd annot && sha256sum "$name" > "$name.sha256")

rows() { zcat "$1" | grep -v '^##'; }
{
    printf 'code %s\nfile %s\nsize %s bytes\n' \
        "$(git -C "$SRC" describe --tags --always --dirty)" "$name" "$(stat -c %s "$annot")"
    cat "annot/$name.sha256"
    printf 'markers %s\n' "$(rows "$annot" | tail -n +2 | wc -l)"
    if [ -n "${PREVIOUS:-}" ]; then
        printf '\nprevious %s\nprevious markers %s\n' \
            "$(basename "$PREVIOUS")" "$(rows "$PREVIOUS" | tail -n +2 | wc -l)"
        if cmp -s <(rows "$PREVIOUS") <(rows "$annot"); then
            printf '\ndata rows and column header identical\n'
        else
            printf '\ndata rows differ: %s\n' \
                "$(cmp <(rows "$PREVIOUS") <(rows "$annot") 2>&1 | head -n 1 || true)"
        fi
    fi
} > "annot/$stem.compare.txt"
cat "annot/$stem.compare.txt"
