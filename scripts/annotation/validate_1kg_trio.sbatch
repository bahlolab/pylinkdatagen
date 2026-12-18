#!/bin/bash
# Run `linkdatagen run` on a public 1000 Genomes trio and summarise the result, so that
# the GRCh37 and GRCh38 annotations can be compared on the same family.
#
#   BUILD=grch38 (default): the trio comes from the 30x phased panel that
#     grch38_1kg_sites.sbatch downloaded. Without ANNOT the annotation is built here from
#     the sites tables (each chromosome also needs panel/chr<N>.sites.bcf from
#     grch38_1kg_panel.sbatch); with ANNOT that file is used and no sites tables are needed.
#   BUILD=grch37: the trio comes from the phase 3 release VCFs that grch37_1kg_sites.sbatch
#     downloaded into vcf/. Only TRIO=yri can be built (the default on grch37; ceu is
#     rejected, because NA12891 and NA12892 are in neither phase 3 panel). Trio members
#     that are not in the main release file (for yri, the child NA19240) are taken from
#     the supporting/related_samples_vcf file, which this script downloads into
#     vcf/related/, and the parts are merged per chromosome. ANNOT is required (the
#     GRCh37 release annotation). Phase 3 holds only GT, with no DP or GQ, and its
#     genotypes are statistically phased and imputed with no missing calls. The depth
#     and quality filters therefore do nothing, and call rates and Mendel errors are not
#     comparable with a sequencing-based call set.
#
# TRIO=ceu (default) is NA12878 with parents NA12891 and NA12892; TRIO=yri is NA19240
# (female) with father NA19239 and mother NA19238. POP defaults to the upper-case TRIO.
#
#   sbatch --export=ALL,OUT=<grch38 folder>,SRC=<checkout> \
#     scripts/annotation/validate_1kg_trio.sbatch
#   sbatch --export=ALL,BUILD=grch37,TRIO=yri,OUT=<grch37 folder>,SRC=<checkout>,\
# ANNOT=<GRCh37 release annotation>.tsv.gz scripts/annotation/validate_1kg_trio.sbatch
#
# A relative ANNOT is resolved against OUT.
# CHROMS (default: 1 to 22 and X on grch37 or when ANNOT is set, otherwise every finished
# sites table on grch38) limits the chromosomes used. Outputs are in $OUT/trio/: run_<trio>_<build>_chr<CHROMS>/
# (the run) and summary_<trio>_<build>_chr<CHROMS>.tsv, one row per chromosome (23 is X)
# plus a total row, with the called markers, Mendel-error SNPs, selected markers, mean
# heterozygosity of the selected markers, pedstats errors and MERLIN or MINX unlikely
# genotypes. The last two need merlin, minx and pedstats on PATH or in ~/bin.
#SBATCH --job-name=1kg-trio
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=4:00:00
#SBATCH --output=%x_%j.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
BUILD=$(echo "${BUILD:-grch38}" | tr A-Z a-z)
TRIO=$(echo "${TRIO:-$([ "$BUILD" = grch37 ] && echo yri || echo ceu)}" | tr A-Z a-z)
case "$TRIO" in
    ceu) SAMPLES=(NA12878 NA12891 NA12892)
         PED='1463 NA12891 0 0 1 1\n1463 NA12892 0 0 2 1\n1463 NA12878 NA12891 NA12892 2 2\n' ;;
    yri) SAMPLES=(NA19240 NA19239 NA19238)
         PED='Y117 NA19239 0 0 1 1\nY117 NA19238 0 0 2 1\nY117 NA19240 NA19239 NA19238 2 2\n' ;;
    *) echo "TRIO must be ceu or yri" >&2; exit 1 ;;
esac
POP="${POP:-$(echo "$TRIO" | tr a-z A-Z)}"
case "$BUILD" in
    grch37) [ "$TRIO" = yri ] || { echo "BUILD=grch37 supports TRIO=yri only" >&2; exit 1; }
            : "${ANNOT:?BUILD=grch37 needs ANNOT, the GRCh37 release annotation}" ;;
    grch38) ;;
    *) echo "BUILD must be grch37 or grch38" >&2; exit 1 ;;
esac
module load bcftools/1.23 uv
OUT=$(realpath "$OUT"); SRC=$(realpath "$SRC")
# A relative ANNOT is taken from OUT, as in compare_r997_trio.sbatch.
case "${ANNOT:-}" in "" | /*) ;; *) ANNOT="$OUT/$ANNOT" ;; esac
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
cd "$OUT"

if [ -n "${CHROMS:-}" ]; then
    :
elif [ "$BUILD" = grch37 ] || [ -n "${ANNOT:-}" ]; then
    CHROMS="$(seq -s ' ' 1 22) X"
else
    CHROMS=$(ls sites/*.tsv.gz | sed 's|sites/chr||; s|\.tsv\.gz||' | sort -V | tr '\n' ' ')
fi
tag=$(echo $CHROMS | tr ' ' '_')
mkdir -p annot trio

if [ -z "${ANNOT:-}" ]; then
    sites=$(for c in $CHROMS; do printf 'sites/chr%s.tsv.gz ' "$c"; done)
    panel=$(for c in $CHROMS; do printf -- '--panel-vcf panel/chr%s.sites.bcf ' "$c"; done)
    # deCODE 2019 maps from scripts/annotation/decode_map.py, copied into meta/.
    ANNOT="annot/grch38_1kg30x_decode2019_chr${tag}.tsv.gz"
    uv run --project "$SRC" linkdatagen annot build $sites \
        --map meta/decode2019_avg_hg38.txt.gz \
        --male-map meta/decode2019_pat_hg38.txt.gz \
        --female-map meta/decode2019_mat_hg38.txt.gz $panel --out "$ANNOT"
fi

# The trio samples that a file holds, one per line (none when it has none).
present() { # vcf
    local names
    names=$(bcftools query -l "$1")
    printf '%s\n' "$names" | grep -Fx -f <(printf '%s\n' "${SAMPLES[@]}") || true
}
# Biallelic SNVs of the trio samples held in one file, indexed.
subset() { # vcf out
    bcftools view --threads 3 -s "$(present "$1" | paste -sd, -)" -v snps -m2 -M2 -Ob -o "$2" "$1"
    bcftools index -f "$2"
}
# Phase 3 child files are fetched once, with the size and gzip checks of the sites job.
related_url=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/related_samples_vcf
fetch_related() { # file name
    local f="vcf/related/$1" expected attempt want
    # A file that matches its recorded size was verified before; no network is needed.
    if [ -s "$f.size" ] && [ -s "$f" ] && [ "$(wc -c < "$f" | tr -d ' ')" = "$(cat "$f.size")" ] \
        && gzip -t "$f" 2>/dev/null; then
        return 0
    fi
    # The release lines of current.tree (115 MB whole), once. Not inside $( ), where -e is off.
    if [ ! -s trio/tree.txt ]; then
        if curl -sSf --retry 5 https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/current.tree \
            | awk -F'\t' '$1 ~ /^ftp\/release\/20130502\// { print $1 "\t" $5 }' > trio/tree.txt.part; then
            mv trio/tree.txt.part trio/tree.txt
        else
            rm -f trio/tree.txt.part
            echo "could not read current.tree" >&2
            return 1
        fi
    fi
    want=$(awk -F'\t' -v p="ftp/release/20130502/supporting/related_samples_vcf/$1" \
        '$1 == p { print $2 }' trio/tree.txt)
    [ -n "$want" ] || { echo "no MD5 listed for $1" >&2; return 1; }
    expected=$(curl -sSfIL --retry 5 "$related_url/$1" \
        | awk 'tolower($1) == "content-length:" { n = $2 } END { print n + 0 }')
    good() {
        [ -s "$f" ] && [ "$(wc -c < "$f" | tr -d ' ')" -eq "$expected" ] \
            && gzip -t "$f" 2>/dev/null \
            && [ "$( (md5sum "$f" 2>/dev/null || md5 -r "$f") | cut -d' ' -f1)" = "$want" ]
    }
    for attempt in 1 2 3; do
        good && { echo "$expected" > "$f.size"; return 0; }
        rm -f "$f" "$f.part"
        curl -sSfL --retry 5 --retry-all-errors -o "$f.part" "$related_url/$1" && mv "$f.part" "$f"
    done
    good || { echo "no valid download of $related_url/$1" >&2; return 1; }
    echo "$expected" > "$f.size"
}
# One chromosome of the trio on GRCh37: the main release file, plus the related-samples
# file when it holds a trio member, merged. -m none keeps records at one position apart,
# so SNVs are never merged with other alleles. The related files are release v5 and the main
# files v5b (v1c on X), so their site lists differ; only sites in both are kept, and the
# number in one file only is printed.
trio_chr37() { # chrom out
    local c=$1 main rel src srcs=() n=0
    main="vcf/ALL.chr${c}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
    [ "$c" = X ] && main="vcf/ALL.chrX.phase3_shapeit2_mvncall_integrated_v1c.20130502.genotypes.vcf.gz"
    rel="ALL.chr${c}.phase3_shapeit2_mvncall_integrated_v5_related_samples.20130502.genotypes.vcf.gz"
    mkdir -p vcf/related
    fetch_related "$rel"
    for src in "$main" "vcf/related/$rel"; do
        if [ -n "$(present "$src")" ]; then
            n=$((n + 1))
            subset "$src" "trio/chr${c}.part$n.bcf"
            srcs+=("trio/chr${c}.part$n.bcf")
        fi
    done
    if [ "${#srcs[@]}" -eq 1 ]; then
        cp "${srcs[0]}" "$2"
    else
        bcftools merge -m none --threads 3 -Ob -o "$2.all.bcf" "${srcs[@]}"
        bcftools view --threads 3 -e 'F_MISSING>0' -Ob -o "$2" "$2.all.bcf"
        echo "chr$c: $(( $(bcftools view -H "$2.all.bcf" | wc -l) - $(bcftools view -H "$2" | wc -l) )) sites in only one file dropped"
        rm -f "$2.all.bcf"
    fi
    local have
    have=$(bcftools query -l "$2" | wc -l | tr -d ' ')
    [ "$have" -eq 3 ] || { echo "chr$c holds $have of 3 trio samples" >&2; return 1; }
    rm -f "${srcs[@]}" "${srcs[@]/%/.csi}"
}

trio=trio/${TRIO}_trio_chr${tag}.vcf.gz
parts=()
for c in $CHROMS; do
    p="trio/chr${c}.${TRIO}.bcf"
    if [ "$BUILD" = grch37 ]; then
        trio_chr37 "$c" "$p"
    else
        vs=(vcf/*.chr${c}.filtered.*.vcf.gz)
        [ "${#vs[@]}" -eq 1 ] && [ -e "${vs[0]}" ] \
            || { echo "need exactly one vcf/*.chr${c}.filtered.*.vcf.gz, found: ${vs[*]}" >&2; exit 1; }
        bcftools view --threads 3 -s "$(IFS=,; echo "${SAMPLES[*]}")" -v snps -m2 -M2 \
            -Ob -o "$p" "${vs[0]}"
    fi
    parts+=("$p")
done
bcftools concat -Oz -o "$trio" "${parts[@]}"
bcftools index -f "$trio"

printf "$PED" > "trio/${TRIO}.ped"

# The panel has no DP or GQ, so the depth and quality filters do nothing here.
run="trio/run_${TRIO}_${BUILD}_chr${tag}"
uv run --project "$SRC" linkdatagen run --ped "trio/${TRIO}.ped" --vcf "$trio" \
    --annot "$ANNOT" --pop "$POP" --out "$run"

# MERLIN checks (MINX for X), when the binaries are on PATH or in ~/bin. unlikely.tsv
# has the chromosome (23 for X), the pedstats exit status and ERROR lines, and the
# number of unlikely genotypes.
export PATH="$HOME/bin:$PATH"
: > "$run/unlikely.tsv"
if command -v merlin >/dev/null && command -v minx >/dev/null && command -v pedstats >/dev/null; then
    cd "$run/merlin"
    for dat in merlin_*_${TRIO}.dat; do
        f=${dat%.dat}
        chr=$(echo "$f" | cut -d_ -f2)
        prog=merlin
        [ "$chr" = 23 ] && prog=minx
        ps=0
        xflag=()
        [ "$chr" = 23 ] && xflag=(--chromosomeX)
        pedstats -d "$f.dat" -p "$f.ped" "${xflag[@]}" > "$f.pedstats.out" 2>&1 || ps=$?
        n=NA
        if $prog -d "$f.dat" -p "$f.ped" -f "$f.freq" -m "$f.map" --error \
            --prefix "$f.check" > "$f.check.out" 2>&1 && [ -s "$f.check.err" ]; then
            n=$(($(wc -l < "$f.check.err") - 1))
        fi
        echo "$f: $n unlikely genotypes"
        printf '%s\t%s\t%s\t%s\n' "$chr" "$ps" "$(grep -cE '^FATAL ERROR|ERROR:' "$f.pedstats.out" || true)" "$n" \
            >> ../unlikely.tsv
    done
    cd "$OUT"
fi

# One row per chromosome (23 is X) and a total row. called is the markers after the
# Mendel step plus the Mendel-error SNPs, which holds for the default --mendel removeSNPs.
summary="trio/summary_${TRIO}_${BUILD}_chr${tag}.tsv"
{
    printf 'chr\tcalled\tmendel_error_snps\tafter_mendel\tselected\tmean_het_selected\t'
    printf 'pedstats_exit\tpedstats_error_lines\tunlikely_genotypes\n'
    awk -v OFS='\t' -v want="$(echo "$CHROMS" | sed 's/X/23/')" '
        BEGIN { n = split(want, w, " "); for (i = 1; i <= n; i++) keep[w[i]] = 1 }
        FILENAME ~ /SNP_TotalCountPerChromosome/ { if (FNR > 1) after[$1] = $2; next }
        FILENAME ~ /MendelErrorsPerChromosome/ { if (FNR > 1) me[$1] = $2; next }
        FILENAME ~ /SNP_SelectedCountPerChromosome/ { if (FNR > 1) { sel[$1] = $2; het[$1] = $3 } next }
        { ps[$1] = $2; pe[$1] = $3; ul[$1] = $4 }
        END {
            for (c in after) {
                if (!(c in keep)) continue
                m = (c in me) ? me[c] : 0
                print c, after[c] + m, m, after[c], sel[c] + 0, (c in het && het[c] != "na") ? het[c] : "NA", \
                    (c in ps) ? ps[c] : "NA", (c in pe) ? pe[c] : "NA", (c in ul) ? ul[c] : "NA"
                ta += after[c]; tm += m; ts += sel[c]; if (c in ul) { nu++; if (ul[c] ~ /^[0-9]+$/) tu += ul[c]; else bad = 1 }
            }
            print "all", ta + tm, tm, ta, ts, "NA", "NA", "NA", ((nu && !bad) ? tu : "NA")
        }' "$run/SNP_TotalCountPerChromosome.txt" "$run/MendelErrorsPerChromosome.txt" \
        "$run/SNP_SelectedCountPerChromosome.txt" "$run/unlikely.tsv" \
        | sort -t$'\t' -k1,1n | awk '$1 == "all" { total = $0; next } { print } END { print total }'
} > "$summary"
cat "$summary"
# A failed pedstats, MERLIN or MINX check must not end the job as COMPLETED.
if [ -s "$run/unlikely.tsv" ] \
    && awk -F'\t' '$4 == "NA" || $2 != 0 || $3 > 0 { f = 1 } END { exit !f }' "$run/unlikely.tsv"; then
    echo "a pedstats, MERLIN or MINX check failed; see $run/merlin/*.out" >&2
    exit 1
fi
