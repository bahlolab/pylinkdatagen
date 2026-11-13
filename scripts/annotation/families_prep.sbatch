#!/bin/bash
# Download and prepare the public family data for validate_families.sbatch:
#   - the CEPH 1463 Platinum Pedigree joint-called GRCh38 small-variant VCFs (HiFi
#     DeepVariant + GLnexus, 23 members; Illumina DRAGEN, 11 members). These are the
#     open-access ("oa") files on AWS Open Data; the five members held only in dbGaP
#     are not in them and are never downloaded.
#   - the pedigree and GRCh38 inheritance table from Platinum-Pedigree-Inheritance,
#     pinned by commit;
#   - the 1000 Genomes three-generation families (tests/oracle/pedigrees/kg_*.ped),
#     extracted from the 30x phased panel that grch38_1kg_sites.sbatch downloaded.
#
#   sbatch --export=ALL,OUT=<out dir>,SRC=<checkout>,KG_VCF_DIR=<panel vcf dir> \
#     scripts/annotation/families_prep.sbatch
#
# KG_VCF_DIR defaults to $OUT/vcf. Everything goes to $OUT/families/; rerunning skips
# downloads that are complete.
#SBATCH --job-name=families-prep
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=6:00:00
#SBATCH --output=%x_%j.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
KG_VCF_DIR="${KG_VCF_DIR:-$OUT/vcf}"
module load bcftools/1.23 uv awscli/2.3.1
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
cd "$OUT"
data=families/data peds=families/peds
mkdir -p "$data" "$peds" families/kg

# Download URL to FILE unless FILE already has the server's size (GitHub files).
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

# sync skips files already complete; --no-sign-request because the bucket is public.
aws s3 sync --no-sign-request --only-show-errors \
    s3://platinum-pedigree-data/variants/small_variants/GRCh38/ "$data/" \
    --exclude '*' --include 'CEPH1463.GRCh38.deepvariant.glnexus.oa.vcf.gz*' \
    --include 'CEPH1463.GRCh38.illumina-dragen.oa.vcf.gz*'
for caller in deepvariant.glnexus illumina-dragen; do
    gzip -t "$data/CEPH1463.GRCh38.$caller.oa.vcf.gz"
done
ppc=https://raw.githubusercontent.com/Platinum-Pedigree-Consortium/Platinum-Pedigree-Inheritance/e12aca6b49ee7208952467db4a2a9e2f79b98efb/data
fetch "$ppc/CEPH1463.ped" "$data/CEPH1463.ped"
fetch "$ppc/ceph.GRCh38.viterbi.oa.csv.gz" "$data/ceph.GRCh38.viterbi.oa.csv.gz"
(cd "$data" && sha256sum CEPH1463.* ceph.* > SHA256SUMS)

# Platinum Pedigree pedigrees: whoever is in each VCF, then the sub-pedigrees MERLIN
# is run on (the whole DeepVariant pedigree is 28 bits, too many for MERLIN).
fc() { uv run "$SRC/scripts/family_check.py" "$@"; }
for pair in dv:deepvariant.glnexus dragen:illumina-dragen; do
    name=${pair%%:*} caller=${pair#*:}
    bcftools query -l "$data/CEPH1463.GRCh38.$caller.oa.vcf.gz" > "$peds/pp_$name.samples"
    fc ped --ped "$data/CEPH1463.ped" --samples "$peds/pp_$name.samples" --fid 1463 \
        --out "$peds/pp_$name.ped"
done
fc plant --ped "$peds/pp_dv.ped" --viterbi "$data/ceph.GRCh38.viterbi.oa.csv.gz" \
    --out families/trait
cp families/trait/dominant.ped "$peds/pp_core.ped"  # G1 to G3, the planted traits' pedigree
printf '%s\n' NA12879 200080 200081 200082 200084 200085 200086 200087 > "$peds/pp_g4a.samples"
printf '%s\n' NA12886 200100 200101 200102 200104 200106 > "$peds/pp_g4b.samples"
for sub in g4a g4b; do
    fc ped --ped "$data/CEPH1463.ped" --samples "$peds/pp_$sub.samples" --fid 1463 \
        --out "$peds/pp_$sub.ped"
done

# 1000 Genomes families: one pass over the 3,202-sample panel for all 18 members.
cp "$SRC"/tests/oracle/pedigrees/kg_*.ped "$peds/"
cat "$peds"/kg_*.ped | awk '{print $2}' > families/kg/samples.txt
parts=()
for c in $(seq 1 22) X; do
    v=$(ls "$KG_VCF_DIR"/*.chr${c}.filtered.*.vcf.gz)
    p=families/kg/chr$c.bcf
    [ -s "$p" ] || bcftools view --threads 3 -S families/kg/samples.txt -Ob -o "$p" "$v"
    parts+=("$p")
done
bcftools concat --threads 3 -Ob -o families/kg/kg_all.bcf "${parts[@]}"
for fam in chs mxl1 mxl2; do
    awk '{print $2}' "$peds/kg_$fam.ped" > "families/kg/kg_$fam.samples"
    bcftools view --threads 3 -S "families/kg/kg_$fam.samples" -Ob \
        -o "families/kg/kg_$fam.bcf" families/kg/kg_all.bcf
    bcftools index -f "families/kg/kg_$fam.bcf"
done
rm -f families/kg/chr*.bcf families/kg/kg_all.bcf
ls -l "$data" "$peds" families/kg families/trait
