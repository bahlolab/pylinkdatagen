#!/bin/bash
# Build the genome-wide GRCh38 annotation for a release, and compare it with an earlier
# build of the same inputs. The build command is the one in validate_1kg_trio.sbatch,
# without the trio run. The script writes only under OUT, never into the shared inputs.
#
#   sbatch --export=ALL,OUT=<out>,SRC=<checkout at the release tag>,\
#   INPUTS=<folder with sites/ panel/ meta/>,PREVIOUS=<earlier annotation> \
#     scripts/annotation/release_annotation.sbatch
#
# INPUTS holds sites/chr<N>.tsv.gz from grch38_1kg_sites.sbatch, panel/chr<N>.sites.bcf
# from grch38_1kg_panel.sbatch, and the deCODE 2019 maps in meta/ from decode_map.py.
# CHROMS (default 1 to 22 and X) sets the chromosomes. PREVIOUS is optional. The default
# set writes the release name, grch38_1kg30x_decode2019.tsv.gz. Any other CHROMS value
# adds a _chr<list> suffix to the name, as in grch38_1kg30x_decode2019_chr1_2.tsv.gz.
#
# The header date comes from the commit time of SRC (SOURCE_DATE_EPOCH), so two builds
# at one commit give the same bytes. The job writes OUT/annot/<name>.tsv.gz, its
# .sha256 file, and OUT/annot/compare.txt with the size, the SHA-256, the data row
# counts, the header diff against PREVIOUS, and whether the data rows are identical.
#SBATCH --job-name=release-annot
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=6:00:00
#SBATCH --output=%x_%j.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
: "${INPUTS:?set INPUTS to the folder with sites/, panel/ and meta/}"
module load uv
mkdir -p "$OUT"
OUT=$(realpath "$OUT") SRC=$(realpath "$SRC") INPUTS=$(realpath "$INPUTS")
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
if [ -n "$(git -C "$SRC" status --porcelain)" ]; then
    echo "$SRC has uncommitted changes; build from a clean checkout of the tag" >&2
    exit 1
fi
SOURCE_DATE_EPOCH=$(git -C "$SRC" log -1 --format=%ct)
export SOURCE_DATE_EPOCH

DEFAULT_CHROMS="1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X"
CHROMS="${CHROMS:-$DEFAULT_CHROMS}"
CHROMS=$(echo $CHROMS)
sites=() panel=()
for c in $CHROMS; do
    sites+=("$INPUTS/sites/chr$c.tsv.gz")
    panel+=(--panel-vcf "$INPUTS/panel/chr$c.sites.bcf")
done
if [ "$CHROMS" = "$DEFAULT_CHROMS" ]; then
    name="grch38_1kg30x_decode2019.tsv.gz"
else
    name="grch38_1kg30x_decode2019_chr$(echo $CHROMS | tr ' ' '_').tsv.gz"
fi
annot="annot/$name"
if [ -n "${PREVIOUS:-}" ]; then
    PREVIOUS=$(realpath "$PREVIOUS")
    gzip -t "$PREVIOUS" || { echo "PREVIOUS is not a readable gzip file" >&2; exit 1; }
    [ "$PREVIOUS" != "$OUT/$annot" ] || { echo "PREVIOUS is the output file" >&2; exit 1; }
fi
cd "$OUT"
mkdir -p annot

uv run --locked --project "$SRC" linkdatagen annot build "${sites[@]}" \
    --map "$INPUTS/meta/decode2019_avg_hg38.txt.gz" \
    --male-map "$INPUTS/meta/decode2019_pat_hg38.txt.gz" \
    --female-map "$INPUTS/meta/decode2019_mat_hg38.txt.gz" \
    "${panel[@]}" --out "$annot"
(cd annot && sha256sum "$name" > "$name.sha256")

header() { zcat "$1" | grep '^##' || true; }
rows() { zcat "$1" | grep -v '^##'; }
{
    printf 'code %s\nfile %s\nsize %s bytes\n' \
        "$(git -C "$SRC" describe --tags --always --dirty)" "$name" "$(stat -c %s "$annot")"
    cat "annot/$name.sha256"
    printf 'data rows %s\n' "$(rows "$annot" | tail -n +2 | wc -l)"
    if [ -n "${PREVIOUS:-}" ]; then
        printf '\nprevious %s\nprevious data rows %s\n' \
            "$(basename "$PREVIOUS")" "$(rows "$PREVIOUS" | tail -n +2 | wc -l)"
        printf '\nheader diff (previous, then this build)\n'
        diff <(header "$PREVIOUS") <(header "$annot") || true
        if cmp -s <(rows "$PREVIOUS") <(rows "$annot"); then
            printf '\ndata rows and column header identical\n'
        else
            first=$(cmp <(rows "$PREVIOUS") <(rows "$annot") 2>&1 | head -n 1 || true)
            printf '\ndata rows differ: %s\n' "$first"
            n=$(echo "$first" | sed -n 's/.*line \([0-9]*\).*/\1/p')
            if [ -n "$n" ]; then
                printf 'previous:   %s\n' "$(rows "$PREVIOUS" | sed -n "${n}{p;q}" || true)"
                printf 'this build: %s\n' "$(rows "$annot" | sed -n "${n}{p;q}" || true)"
            fi
        fi
    fi
} > annot/compare.txt
cat annot/compare.txt
