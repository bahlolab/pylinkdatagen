#!/bin/bash
# The routes docs/wgs.md recommends for getting calls at every panel site, run on the
# CEPH 1463 Platinum Pedigree's open-access Illumina GRCh38 BAMs and compared with the
# joint-called DRAGEN VCF that families_prep.sbatch downloaded. Three steps, chained:
#
#   jid=$(sbatch --parsable --array=0-9 --export=ALL,OUT=<out>,SRC=<checkout>,\
#   REF=<GRCh38 fasta>,DV_SIF=<deepvariant .sif>,MOSDEPTH=<mosdepth binary> \
#     scripts/annotation/validate_routes.sbatch)
#   mid=$(sbatch --parsable --dependency=afterok:$jid --export=ALL,OUT=<out>,\
#   SRC=<checkout>,REF=<fasta>,ANNOT=<v2 annotation>,CASE=mpileup \
#     scripts/annotation/validate_routes.sbatch)
#   sbatch --dependency=afterok:$mid --mem=64G --export=ALL,OUT=<out>,SRC=<checkout>,\
#   ANNOT=<v2 annotation>,CASE=compare scripts/annotation/validate_routes.sbatch
#
# OUT must hold families/ from families_prep.sbatch (pp_dragen.ped, the DRAGEN VCF).
#
# Array task n (0 to 9) takes one of the ten members with a BAM (NA12890 has none and
# stays in the pedigree untyped). It copies CHROMS (default 22) out of the BAM over
# HTTPS, then writes a GATK HaplotypeCaller gVCF, a DeepVariant gVCF (if DV_SIF is set)
# and a mosdepth callable BED (if MOSDEPTH is set), using the commands in docs/wgs.md
# where it gives them. CHROMS must be autosomes: the callers are given no ploidy.
#
# CASE=mpileup runs the docs/wgs.md bcftools mpileup | call commands as written, with
# only file names filled in, on all ten BAMs. If they fail, it records the error and
# runs a corrected form, so that the documentation can be fixed from the log.
#
# CASE=compare runs `linkdatagen run` and `oracle_vcf.py inputs` on CHROMS for each
# route: the DRAGEN joint VCF alone, with --absent-as-ref, and with --absent-as-ref and
# the mosdepth BEDs; the mpileup VCF; the HaplotypeCaller and DeepVariant gVCFs; and
# the pedigree's small-variant truth set (G2 and G3, read with --absent-as-ref inside its
# high-confidence regions). It writes routes/report.md with marker counts, run time and
# memory, and each route's genotype concordance with DRAGEN and with the truth set.
# DRAGEN is one of the truth set's sources, so agreement with it is not independent.
#
# The BAMs name samples by the pedigree's secondary IDs (README_sampleIDs in the
# bucket); --sample-names maps them to the NA names of pp_dragen.ped.
#SBATCH --job-name=routes
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=%x_%A_%a.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
CHROMS="${CHROMS:-22}"
CPUS="${SLURM_CPUS_PER_TASK:-8}"
module load bcftools/1.23 htslib/1.23 samtools/1.23.1 uv
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
cd "$OUT"
OUT=$(pwd -P)
peds=families/peds data=families/data
routes=$OUT/routes
mkdir -p "$routes"/{bam,hc,dv,mosdepth,mpileup,cmp,truth}
fc() { uv run "$SRC/scripts/family_check.py" "$@"; }
timed() { local log=$1; shift; /usr/bin/time -v -o "$log" "$@"; }

BUCKET=https://platinum-pedigree-data.s3.amazonaws.com
# Secondary ID, NA name and sex of each member with an open-access Illumina BAM.
MEMBERS=(2209:NA12877:M 2188:NA12878:F 2216:NA12879:F 2211:NA12881:F 2212:NA12882:M
    2217:NA12885:F 2189:NA12886:M 2281:NA12889:M 2214:NA12891:M 2213:NA12892:F)
IFS=, read -ra chroms <<< "$CHROMS"
contigs=("${chroms[@]/#/chr}")

# Download URL to FILE unless FILE already has the server's size.
fetch() {
    local url=$1 file=$2 size
    size=$(curl -fsSIL "$url" | tr -d '\r' | awk 'tolower($1)=="content-length:"{n=$2} END{print n}')
    if [ -s "$file" ] && [ "$(stat -c %s "$file")" = "$size" ]; then
        return
    fi
    curl -fsSL --retry 5 -o "$file.part" "$url"
    [ "$(stat -c %s "$file.part")" = "$size" ] || { echo "short download: $url" >&2; exit 1; }
    mv "$file.part" "$file"
}

CASE="${CASE:-member}"

# --- one member: slice, HaplotypeCaller, DeepVariant, mosdepth -----------------------

if [ "$CASE" = member ]; then
    : "${REF:?set REF to the GRCh38 FASTA the BAMs were aligned to}"
    IFS=: read -r id name _ <<< "${MEMBERS[${SLURM_ARRAY_TASK_ID:?run as an array}]}"
    bam=$routes/bam/$id.bam
    if ! samtools quickcheck "$bam" 2>/dev/null || [ ! -s "$bam.bai" ]; then
        # htslib downloads the remote index to the working directory.
        (cd "$routes/bam" && timed "$id.slice.time" samtools view -@ $((CPUS - 1)) -b \
            -o "$bam.part" "$BUCKET/data/illumina/mapped/GRCh38/$id.v4.2.4.grc38.bam" \
            "${contigs[@]}" && rm -f "$id.v4.2.4.grc38.bam.bai")
        mv "$bam.part" "$bam"
        samtools index "$bam"
    fi
    samtools idxstats "$bam" | awk '$3 > 0' > "$routes/bam/$id.idxstats"

    module load gatk/4.6.2.0
    intervals=()
    for c in "${contigs[@]}"; do intervals+=(-L "$c"); done
    timed "$routes/hc/$id.time" gatk --java-options "-Xmx16g" HaplotypeCaller \
        -R "$REF" -I "$bam" "${intervals[@]}" -ERC GVCF \
        --native-pair-hmm-threads "$CPUS" -O "$routes/hc/$id.g.vcf.gz"

    if [ -n "${DV_SIF:-}" ]; then
        module load apptainer
        rm -rf "$routes/dv/$id.tmp"
        timed "$routes/dv/$id.time" apptainer exec --bind "$OUT,$(dirname "$REF")" \
            "$DV_SIF" /opt/deepvariant/bin/run_deepvariant --model_type=WGS \
            --ref="$REF" --reads="$bam" --regions="${contigs[*]}" \
            --output_vcf="$routes/dv/$id.vcf.gz" --output_gvcf="$routes/dv/$id.g.vcf.gz" \
            --num_shards="$CPUS" --intermediate_results_dir="$routes/dv/$id.tmp"
        rm -rf "$routes/dv/$id.tmp"
    else
        echo "DV_SIF not set; no DeepVariant gVCF for $id"
    fi

    if [ -n "${MOSDEPTH:-}" ]; then
        # As docs/wgs.md, with a minimum depth of 10 to match the default --min-dp.
        (cd "$routes/mosdepth" && timed "$id.time" env MOSDEPTH_Q0=LOW \
            MOSDEPTH_Q1=CALLABLE "$MOSDEPTH" --no-per-base --quantize 0:10: \
            --fasta "$REF" --threads 3 "$id" "$bam")
        zcat "$routes/mosdepth/$id.quantized.bed.gz" | awk '$4 == "CALLABLE"' \
            | gzip > "$routes/mosdepth/$name.callable.bed.gz"
    else
        echo "MOSDEPTH not set; no callable BED for $id"
    fi
    ls -l "$routes"/{bam,hc,dv,mosdepth}/"$id"* "$routes/mosdepth/$name"* 2>/dev/null || true
    exit 0
fi

# --- bcftools mpileup | call, as docs/wgs.md gives it ----------------------------------

if [ "$CASE" = mpileup ]; then
    : "${REF:?set REF}" "${ANNOT:?set ANNOT}"
    cd "$routes/mpileup"
    bams=() sexes=()
    for m in "${MEMBERS[@]}"; do
        IFS=: read -r id _ sex <<< "$m"
        bams+=("$routes/bam/$id.bam")
        sexes+=("$id $sex")
    done
    printf '%s\n' "${sexes[@]}" > sexes.txt
    status=status.md
    : > "$status"

    # The site list, exactly as documented.
    zcat "$ANNOT" | grep -v '^#' \
      | awk -v OFS='\t' '{print "chr"$1, $2, $5","$6}' \
      | bgzip > panel_sites.tsv.gz
    tabix -f -s1 -b2 -e2 panel_sites.tsv.gz

    # The documented calling command; only the reference and alignments are filled in.
    cat > documented.sh <<EOF
set -euo pipefail
bcftools mpileup -f $REF -T panel_sites.tsv.gz -a FORMAT/AD,FORMAT/DP -Ou \\
    ${bams[*]} \\
  | bcftools call -m -C alleles -T panel_sites.tsv.gz -a GQ \\
      --ploidy GRCh38 -S sexes.txt -Oz -o family_sites.vcf.gz
bcftools index family_sites.vcf.gz
EOF
    if timed documented.time bash documented.sh > documented.log 2>&1; then
        printf -- '- The documented mpileup | call command ran as written.\n' >> "$status"
    else
        printf -- '- The documented mpileup | call command failed (`documented.log`):\n\n' \
            >> "$status"
        tail -n 5 documented.log | sed 's/^/    /' >> "$status"
        printf '\n' >> "$status"
        # mpileup takes a regions file of positions or intervals, not alleles, so give
        # it positions only and keep the alleles file for call.
        zcat panel_sites.tsv.gz | cut -f1,2 | bgzip > panel_positions.tsv.gz
        tabix -f -s1 -b2 -e2 panel_positions.tsv.gz
        sed 's/mpileup -f \(\S*\) -T panel_sites/mpileup -f \1 -T panel_positions/' \
            documented.sh > corrected.sh
        rm -f family_sites.vcf.gz family_sites.vcf.gz.csi
        if timed corrected.time bash corrected.sh > corrected.log 2>&1; then
            printf -- '- With positions only for mpileup -T (`corrected.sh`): ran.\n' \
                >> "$status"
        else
            printf -- '- With positions only for mpileup -T: failed too (`corrected.log`).\n' \
                >> "$status"
        fi
    fi
    if [ -s family_sites.vcf.gz ]; then
        printf -- '- %s records, samples %s.\n' \
            "$(bcftools index -n family_sites.vcf.gz)" \
            "$(bcftools query -l family_sites.vcf.gz | tr '\n' ' ')" >> "$status"
    fi
    cat "$status"
    exit 0
fi

# --- compare every route ---------------------------------------------------------------

[ "$CASE" = compare ] || { echo "unknown CASE $CASE" >&2; exit 2; }
: "${ANNOT:?set ANNOT}"
ped=$OUT/$peds/pp_dragen.ped
dragen=$OUT/$data/CEPH1463.GRCh38.illumina-dragen.oa.vcf.gz
truth=$routes/truth
tset=$BUCKET/variants/small_variant_truthset/GRCh38
fetch "$BUCKET/README_sampleIDs" "$truth/README_sampleIDs"
fetch "$tset/CEPH1463.GRCh38.family-truthset.ov.vcf.gz" "$truth/truthset.vcf.gz"
fetch "$tset/CEPH1463.GRCh38.family-truthset.ov.vcf.gz.tbi" "$truth/truthset.vcf.gz.tbi"
fetch "$tset/hq_regions_final.bed.gz" "$truth/hq_regions.bed.gz"

# Sample names: the BAMs' secondary IDs to the pedigree's NA names, checked against
# the bucket's README.
names=$routes/pp_illumina.names
: > "$names"
for m in "${MEMBERS[@]}"; do
    IFS=: read -r id name sex <<< "$m"
    printf '%s %s\n' "$name" "$id" >> "$names"
    code=$([ "$sex" = M ] && echo 1 || echo 2)
    awk -v id="$id" -v name="$name" -v sex="$code" \
        '$2 == id && $4 == name && $3 == sex {found = 1} END {exit !found}' \
        "$truth/README_sampleIDs" || { echo "README disagrees on $id $name" >&2; exit 1; }
done

callable=()
for bed in "$routes"/mosdepth/NA*.callable.bed.gz; do
    [ -e "$bed" ] || continue
    s=$(basename "$bed" .callable.bed.gz)
    callable+=(--callable "$s=$bed")
done
gvcfs() { local d=$1 f; for m in "${MEMBERS[@]}"; do
    f=$routes/$d/${m%%:*}.g.vcf.gz; [ -s "$f" ] && printf -- '--vcf\n%s\n' "$f"; done; }
mapfile -t hc < <(gvcfs hc)
mapfile -t dv < <(gvcfs dv)
mp=$routes/mpileup/family_sites.vcf.gz

# Each route's linkdatagen run options, apart from --ped, --annot, --pop and --out.
declare -A ROUTE
ROUTE[dragen]="--vcf $dragen"
ROUTE[dragen_absent]="--vcf $dragen --absent-as-ref"
[ ${#callable[@]} -gt 0 ] && ROUTE[dragen_callable]="--vcf $dragen --absent-as-ref ${callable[*]}"
[ -s "$mp" ] && ROUTE[mpileup]="--vcf $mp --sample-names $names"
[ ${#hc[@]} -gt 0 ] && ROUTE[hc_gvcf]="${hc[*]} --sample-names $names"
[ ${#dv[@]} -gt 0 ] && ROUTE[dv_gvcf]="${dv[*]} --sample-names $names"
ROUTE[truth]="--vcf $truth/truthset.vcf.gz --absent-as-ref --callable $truth/hq_regions.bed.gz"
ORDER=(dragen dragen_absent dragen_callable mpileup hc_gvcf dv_gvcf truth)

cmp=$routes/cmp
runs=() times=()
for r in "${ORDER[@]}"; do
    [ -n "${ROUTE[$r]:-}" ] || continue
    read -ra opts <<< "${ROUTE[$r]}"
    rm -rf "${cmp:?}/$r" && mkdir -p "$cmp/$r"
    timed "$cmp/$r/run.time" uv run --project "$SRC" linkdatagen run --ped "$ped" \
        --annot "$ANNOT" --pop CEU --regions "$CHROMS" "${opts[@]}" --out "$cmp/$r/port" \
        > "$cmp/$r/run.log" 2>&1 || echo "linkdatagen run failed on $r" >&2
    uv run "$SRC/scripts/oracle_vcf.py" inputs --ped "$ped" --annot "$ANNOT" --pop CEU \
        --regions "$CHROMS" "${opts[@]}" --out "$cmp/$r/in" > "$cmp/$r/inputs.log" 2>&1 \
        || echo "oracle_vcf.py inputs failed on $r" >&2
    runs+=(--run "$r=$cmp/$r/port/run.json")
    times+=(--time "$r=$cmp/$r/run.time")
done

concord() {
    local r=$1 ref=$2 label=$3
    [ -s "$cmp/$r/in/calls.brlmm" ] && [ -s "$cmp/$ref/in/calls.brlmm" ] || return 0
    printf '### %s vs %s\n\n' "$r" "$label"
    fc concordance --a "$cmp/$r/in" --b "$cmp/$ref/in" --ped-a "$cmp/$r/in/pp_dragen.ped" \
        --ped-b "$cmp/$ref/in/pp_dragen.ped" --label-a "$r" --label-b "$label"
    printf '\n'
}

report=$routes/report.md
{
    printf '# Calling routes on chromosome %s\n\nCode %s, annotation %s, --pop CEU.\n\n' \
        "$CHROMS" "$(git -C "$SRC" rev-parse --short HEAD)" "$(basename "$ANNOT")"
    printf '## bcftools mpileup | call as documented\n\n'
    cat "$routes/mpileup/status.md" 2>/dev/null || printf -- '- not run\n'
    printf '\n## Marker counts\n\n'
    fc counts "${runs[@]}" "${times[@]}"
    printf '\n## Concordance with DRAGEN\n\n'
    for r in "${ORDER[@]}"; do
        case $r in dragen | truth) ;; *) concord "$r" dragen DRAGEN ;; esac
    done
    printf '## Concordance with the truth set (G2 and G3, high-confidence regions)\n\n'
    for r in "${ORDER[@]}"; do [ "$r" = truth ] || concord "$r" truth truth; done
    printf '## Caller time and memory per member\n\n'
    usage=()
    for m in "${MEMBERS[@]}"; do
        id=${m%%:*}
        for step in bam/$id.slice hc/$id dv/$id mosdepth/$id; do
            log=$routes/$step.time
            [ -s "$log" ] && usage+=(--time "$id ${step%%/*}=$log")
        done
    done
    [ ${#usage[@]} -gt 0 ] && fc usage "${usage[@]}"
} > "$report"
cat "$report"
