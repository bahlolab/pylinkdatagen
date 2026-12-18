#!/bin/bash
# Extract GRCh37 marker sites and allele frequencies from the 1000 Genomes phase 3
# release (20130502, 2,504 samples), one chromosome per array task. This is the
# GRCh37 counterpart of grch38_1kg_sites.sbatch and writes the same files.
#
#   sbatch --export=ALL,OUT=<output folder> scripts/annotation/grch37_1kg_sites.sbatch
#
# Writes $OUT/sites/chr<N>.tsv.gz: chrom, pos, id, ref, alt, then AF of the ALT allele
# for ALL, each superpopulation and each population. Only biallelic SNVs with
# MAF >= $MIN_MAF in at least one superpopulation are kept. Chromosomes are named as in
# the panel (1 to 22 and X, no chr prefix); the annotation build strips the prefix
# anyway, so the GRCh37 and GRCh38 annotations name chromosomes the same way.
#
# Frequencies are recomputed from the genotypes with bcftools +fill-tags, which counts
# one allele for a haploid call. Phase 3 calls males haploid on X outside the
# pseudoautosomal regions, so X frequencies count each male once and each female twice,
# as the panel's own INFO/AF does.
#
# Also writes $OUT/panel/chr<N>.sites.bcf, the whole panel without genotypes, for
# `linkdatagen annot build --panel-vcf`. Phase 3 writes deletions as <CN0> alleles
# (SVTYPE=DEL, or within multiallelic CNV records); give the build --phase3-deletions
# so that all of them count as deletions (release_annotation.sbatch does). Each download is compared with the MD5 that EBI lists
# for it in vol1/ftp/current.tree, and gets a .sha256 file beside it as the record.
#SBATCH --job-name=grch37-1kg-sites
#SBATCH --array=1-23
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=6:00:00
#SBATCH --output=%x_%A_%a.log

set -euo pipefail

: "${OUT:?set OUT to the output directory}"
MIN_MAF="${MIN_MAF:-0.05}"
TREE=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/current.tree
BASE=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502
SAMPLES_URL="$BASE/integrated_call_samples_v3.20130502.ALL.panel"

module load bcftools/1.23

chrom=$([ "$SLURM_ARRAY_TASK_ID" -eq 23 ] && echo X || echo "$SLURM_ARRAY_TASK_ID")
vcf_name="ALL.chr${chrom}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
[ "$chrom" = X ] && vcf_name="ALL.chrX.phase3_shapeit2_mvncall_integrated_v1c.20130502.genotypes.vcf.gz"

mkdir -p "$OUT/vcf" "$OUT/sites" "$OUT/panel" "$OUT/meta"
cd "$OUT"

# A file counts as good when its size matches the server's Content-Length and it
# decompresses cleanly (VCFs and .tbi indexes are both BGZF; the sample list is text).
# Bad files are deleted and fetched again from scratch, as in grch38_1kg_sites.sbatch.
valid() { # file expected_bytes
    [ -s "$1" ] && [ "$(wc -c < "$1" | tr -d ' ')" -eq "$2" ] || return 1
    case "$1" in *.gz | *.tbi) gzip -t "$1" 2>/dev/null ;; esac
}
# The release lines of current.tree (115 MB whole), fetched once per task.
tree_lines="meta/tree.$SLURM_ARRAY_TASK_ID.txt"
load_tree() { # called outside $( ), where -e is off and a failure would be lost
    [ -s "$tree_lines" ] && return 0
    if curl -sSf --retry 5 "$TREE" \
        | awk -F'\t' '$1 ~ /^ftp\/release\/20130502\// { print $1 "\t" $5 }' > "$tree_lines.part"; then
        mv "$tree_lines.part" "$tree_lines"
    else
        rm -f "$tree_lines.part"
        echo "could not read current.tree" >&2
        return 1
    fi
}
listed_md5() { # url: the MD5 that current.tree lists for it
    awk -F'\t' -v p="ftp/${1#*/vol1/ftp/}" '$1 == p { print $2 }' "$tree_lines"
}
md5_of() { (md5sum "$1" 2>/dev/null || md5 -r "$1") | cut -d' ' -f1; }
fetch() { # url dest
    local expected attempt want
    # A file that matches its recorded size and has its checksum record was verified
    # before, so a rerun needs no network.
    if [ -s "$2.sha256" ] && [ -s "$2.size" ] && valid "$2" "$(cat "$2.size")"; then
        return 0
    fi
    expected=$(curl -sSfIL --retry 5 "$1" \
        | awk 'tolower($1) == "content-length:" { n = $2 } END { print n + 0 }')
    load_tree
    want=$(listed_md5 "$1")
    [ -n "$want" ] || { echo "no MD5 listed for $1" >&2; return 1; }
    for attempt in 1 2 3; do
        if valid "$2" "$expected" && [ "$(md5_of "$2")" = "$want" ]; then
            echo "$expected" > "$2.size"
            return 0
        fi
        rm -f "$2" "$2.part" "$2.sha256" "$2.size"
        curl -sSfL --retry 5 --retry-all-errors -o "$2.part" "$1" && mv "$2.part" "$2"
    done
    { valid "$2" "$expected" && [ "$(md5_of "$2")" = "$want" ]; } || { echo "no valid download of $1" >&2; return 1; }
    echo "$expected" > "$2.size"
}
checksum() { # file: write file.sha256 once
    [ -s "$1.sha256" ] && return 0
    (cd "$(dirname "$1")" && { sha256sum "$(basename "$1")" 2>/dev/null \
        || shasum -a 256 "$(basename "$1")"; } > "$(basename "$1").sha256")
}
# Sample groups: "sample<TAB>superpop,pop", shared by all tasks. The panel file has
# columns sample, pop, super_pop, gender (and trailing tabs). Each task fetches its own
# copy, so that tasks starting together do not delete each other's download.
groups=meta/groups.txt
if [ ! -s "$groups" ]; then
    mine="meta/samples.$SLURM_ARRAY_TASK_ID.txt"
    fetch "$SAMPLES_URL" "$mine"
    awk -F'\t' 'NR > 1 { print $1 "\t" $3 "," $2 }' "$mine" > "$groups.$SLURM_ARRAY_TASK_ID"
    mv -f "$mine" meta/samples.txt
    checksum meta/samples.txt
    mv -f "$groups.$SLURM_ARRAY_TASK_ID" "$groups"
fi

for f in "$vcf_name" "$vcf_name.tbi"; do
    fetch "$BASE/$f" "vcf/$f"
    checksum "vcf/$f"
done

# Genotype-free copy of the whole panel, for the build step's conflict check.
panel="panel/chr${chrom}.sites.bcf"
# Rebuilt when missing or older than a fresh download of the VCF.
if [ ! -s "$panel.csi" ] || [ "vcf/$vcf_name" -nt "$panel" ]; then
    bcftools view --threads 3 -G -Ob -o "$panel.part" "vcf/$vcf_name"
    mv "$panel.part" "$panel"
    bcftools index -f "$panel"
fi

superpops=$(cut -f2 "$groups" | cut -d, -f1 | sort -u)
pops=$(cut -f2 "$groups" | cut -d, -f2 | sort -u)
keep=$(for p in $superpops; do printf 'INFO/MAF_%s>=%s || ' "$p" "$MIN_MAF"; done | sed 's/ || $//')
fields=$(for p in $superpops $pops; do printf '\t%%INFO/AF_%s' "$p"; done)
header=$(for p in $superpops $pops; do printf '\t%s' "$p"; done)

tmp="sites/chr${chrom}.tsv.gz.part"
{
    printf 'chrom\tpos\tid\tref\talt\tALL%s\n' "$header"
    bcftools view --threads 3 -v snps -m2 -M2 -f PASS,. "vcf/$vcf_name" -Ou \
        | bcftools +fill-tags -Ou -- -S "$groups" -t AF,MAF \
        | bcftools view -i "$keep" -Ou \
        | bcftools query -f "%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/AF${fields}\n"
} | gzip -c > "$tmp"
mv "$tmp" "sites/chr${chrom}.tsv.gz"
echo "chr${chrom}: $(($(gzip -dc "sites/chr${chrom}.tsv.gz" | wc -l) - 1)) sites"
