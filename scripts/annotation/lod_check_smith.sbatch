#!/bin/bash
# Parametric LOD check of the GRCh38 path on the Smith et al. (2011) families: r997 on
# hg19 (vcf2linkdatagen.pl, then linkdatagen.pl with the HapMap II annotation) against
# `linkdatagen run` on the same calls lifted to GRCh38 (scripts/lod_check.py), each
# scored by MERLIN on the autosomes. Families A and T are recessive (one affected child
# of cousins), M dominant (two affected siblings). The pedigrees are reconstructions
# (tests/oracle/pedigrees/README.md), so the LODs check concordance between builds,
# not the paper's results.
#
#   sbatch --export=ALL,OUT=<output folder>,SRC=<checkout>,\
#   SIF=<oracle .sif>,ANNOT=annot/<genome-wide v2 annotation>.tsv.gz \
#     scripts/annotation/lod_check_smith.sbatch
#
# SIF is the amd64 oracle image (see compare_r997_trio.sbatch). MERLIN must be on PATH
# or in ~/bin. Results go to $OUT/lod_smith/; report.md is the summary. The last step
# runs scripts/lod_regions.py on each family and writes $OUT/lod_smith/regions/fam<F>/
# (regions.tsv, markers.tsv, report.md): where the two curves differ outside the peaks
# and why. MODE=regions (default all) runs only that step on outputs that are already
# in $OUT/lod_smith; it needs only OUT and SRC. BUILD=GRCh37 (default GRCh38) runs the
# port on hg19 with a GRCh37 annotation in ANNOT and no liftover, so that only the
# annotation differs (markers, genetic map, frequencies). The file names keep `grch38` for the port.
# Give each build its own OUT, because a run removes $OUT/lod_smith first.
#SBATCH --job-name=lod-smith
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=2:00:00
#SBATCH --output=%x_%j.log

set -euo pipefail
MODE="${MODE:-all}"
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
case "$MODE" in
    all) : "${SIF:?set SIF to the oracle apptainer image}" "${ANNOT:?set ANNOT}" ;;
    regions) ;;
    *) echo "MODE must be all or regions, not $MODE" >&2; exit 1 ;;
esac
BUILD="${BUILD:-GRCh38}"
case "$BUILD" in
    GRCh38 | GRCh37) ;;
    *) echo "BUILD must be GRCh38 or GRCh37, not $BUILD" >&2; exit 1 ;;
esac
module load apptainer uv
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
export PYLINKDATAGEN_CACHE="$OUT/cache" PATH="$HOME/bin:$PATH"
cd "$OUT"

work=lod_smith

run_checks() {
    uv run "$SRC/scripts/fetch_data.py" smith2011 annot_hapmap2u
    data="$PYLINKDATAGEN_CACHE/data"
    chain_option=()
    if [ "$BUILD" = GRCh38 ]; then
        chain=meta/hg19ToHg38.over.chain.gz
        mkdir -p meta
        [ -s "$chain" ] || curl -fsSL -o "$chain" \
            https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz
        gzip -t "$chain"
        chain_option=(--chain "$chain")
    fi

    rm -rf "$work" && mkdir -p "$work"
    report="$work/report.md"
    printf '# Smith families: MERLIN LOD, r997 hg19 vs linkdatagen %s\n\n' "$BUILD" > "$report"
    autosomes=$(seq -s, 1 22)
    smith=/data/smith/smith_kr_et_al_2011_test_data

    for spec in A:recessive:A-7: T:recessive:T-1:-mindepth\ 5 M:dominant:M-3,M-4:; do
        IFS=: read -r fam model ids v2l_opts <<< "$spec"
        dir="$work/fam$fam"
        mkdir -p "$dir/perl"
        cp "$SRC/tests/oracle/pedigrees/fam$fam.ped" "$SRC/tests/oracle/pedigrees/fam$fam.ws" \
            "$dir/perl/"
        for id in ${ids//,/ }; do echo "$smith/$id.HapMapII.SNPs.vcf"; done > "$dir/perl/ids.txt"

        # hg19 baseline, as the mps_fam* oracle scenarios.
        (cd "$dir/perl" && apptainer exec --bind "$data:/data" "$SIF" sh -c "
            perl /opt/ldg/r997-tiebreak/vcf2linkdatagen.pl -idlist ids.txt \
                -annotfile /data/annot/mps/annotHapMap2U.txt -vc mpileup -pop CEU $v2l_opts \
                > calls.brlmm &&
            perl /opt/ldg/r997-tiebreak/linkdatagen.pl -data m -pedfile fam$fam.ped \
                -whichSamplesFile fam$fam.ws -callFile calls.brlmm -chip 1 \
                -annotDir /data/annot/mps -pop CEU -prog me -MendelErrors removeSNPs \
                -outputDir out") > "$dir/perl.log" 2>&1

        # The same calls on GRCh38.
        uv run "$SRC/scripts/lod_check.py" vcf --calls "$dir/perl/calls.brlmm" \
            --ws "$dir/perl/fam$fam.ws" --ped "$dir/perl/fam$fam.ped" \
            --hg19 "$data/annot/mps/annotHapMap2U.txt" --grch38 "$ANNOT" \
            ${chain_option[@]+"${chain_option[@]}"} \
            --out "$dir/fam$fam.grch38.vcf" --lifted "$dir/lifted.tsv"
        uv run --project "$SRC" linkdatagen run --ped "$dir/perl/fam$fam.ped" \
            --vcf "$dir/fam$fam.grch38.vcf" --annot "$ANNOT" --pop CEU \
            --regions "$autosomes" --binsize 0.3 --mendel removeSNPs --out "$dir/port"

        uv run "$SRC/scripts/lod_check.py" lods --merlin "$dir/perl/out_merlin" \
            --ped "$dir/perl/fam$fam.ped" --model "$model" --out "$dir/lods_hg19.tsv"
        uv run "$SRC/scripts/lod_check.py" lods --merlin "$dir/port/merlin" \
            --ped "$dir/perl/fam$fam.ped" --model "$model" --out "$dir/lods_grch38.tsv"
        uv run "$SRC/scripts/lod_check.py" compare --hg19 "$dir/lods_hg19.tsv" \
            --grch38 "$dir/lods_grch38.tsv" --lifted "$dir/lifted.tsv" --family "$fam" \
            >> "$report"
    done
    cat "$report"
}

regions_step() {
    for fam in A T M; do
        uv run "$SRC/scripts/lod_regions.py" --family-dir "$work/fam$fam" --family "$fam" \
            --out "$work/regions/fam$fam"
    done
}

if [ "$MODE" = all ]; then
    run_checks
fi
regions_step
