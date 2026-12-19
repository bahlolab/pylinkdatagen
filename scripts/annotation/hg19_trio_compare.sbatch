#!/bin/bash
# Compare the VCF readers of r997 and the port on the hg19 CEU trio calls that
# hg19_trio_calls.sbatch wrote, chromosomes 22 and X.
#
#   sbatch --export=ALL,OUT=<out>,SRC=<checkout>,SIF=<oracle .sif>,\
#   ANNOT37=<grch37_1kg_p3_decode2019.tsv.gz> \
#     scripts/annotation/hg19_trio_compare.sbatch
#
# SIF is the oracle image as an apptainer image (see compare_r997_trio.sbatch). Both
# programs read the same three VCFs and the same markers: the port reads ANNOT37, and
# r997 reads annot/annotHapMap2U.txt and annot/reader/annotHapMap2U.txt, which
# hg19_trio_calls.sbatch (CASE=prep) wrote from
# ANNOT37 (the first with A and B swapped, the second alphabetical). Males are called diploid on X, so both readers see the
# same diploid X calls. Steps:
#   1. r997 `vcf2linkdatagen.pl -vc ug` on a copy of the annotation with A before B; the
#      calls are recoded (0 and 2 exchanged at flipped markers) to the run annotation, with
#      A and B swapped, which `linkdatagen.pl -data m` (r997-tiebreak) then reads.
#   2. `linkdatagen run --vcf` on 22 and X. Its run is also the count of the port on the
#      release annotation.
#   3. scripts/hg19_reader_compare.py: sites called by both, by one only, and genotype
#      disagreements, with the filter that explains each class where the VCF shows it.
#   4. Counts, and the outputs of linkdatagen.pl against the port (outputs.txt), as a second
#      part of the result. The job fails if part one finds a lost heterozygote lookup.
# Results are under $OUT/hg19_trio/compare: report.md, counts.txt, r997/ and port37/.
#SBATCH --job-name=hg19-trio-cmp
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=%x_%j.log

set -euo pipefail
: "${OUT:?set OUT}" "${SRC:?set SRC to the pylinkdatagen checkout}"
: "${SIF:?set SIF to the oracle apptainer image}" "${ANNOT37:?set ANNOT37}"
module load apptainer uv
export UV_CACHE_DIR="$OUT/uv-cache" UV_PROJECT_ENVIRONMENT="$OUT/venv"
w="$OUT/hg19_trio" d="$OUT/hg19_trio/compare"
rm -rf "$d" && mkdir -p "$d/r997"
cd "$d"
S=(NA12891 NA12892 NA12878)
ped=ceu_trio.ped
cp "$SRC/tests/oracle/pedigrees/$ped" .
echo "1 2 3" > ceu_trio.ws    # ped rows 1 to 3 are columns 1 to 3 of the call file
# r997 opens a .gz file with PerlIO::gzip, which stops at the end of the first bgzip block.
# bcftools ends that block after the header, so r997 would read no record. r997 therefore
# reads the same records as plain text.
for s in "${S[@]}"; do
    gzip -dc "$w/vcf/$s.vcf.gz" > "r997/$s.vcf"
    echo "$d/r997/$s.vcf"
done > ids.txt

# 1. r997. The image holds only Perl, so vcf2linkdatagen.pl reads bcftools output
# (-vc ug); -vc mpileup needs samtools 0.1.19 and its FQ field.
cp ceu_trio.ws $ped ids.txt r997/
cd r997
apptainer exec --bind "$OUT:$OUT" "$SIF" \
    perl /opt/ldg/r997-tiebreak/vcf2linkdatagen.pl -idlist ids.txt \
    -annotfile "$w/annot/reader/annotHapMap2U.txt" -vc ug -pop CEU \
    > calls.reader.brlmm 2> vcf2linkdatagen.log
# The reader annotation has A before B (the Perl codes a heterozygote only then). At the
# markers where that is the opposite of the run annotation, exchange the codes 0 and 2.
uv run "$SRC/scripts/oracle_vcf.py" recode --brlmm calls.reader.brlmm \
    --flipped "$w/annot/flipped.txt" --out calls.brlmm
apptainer exec --bind "$OUT:$OUT" "$SIF" \
    perl /opt/ldg/r997-tiebreak/linkdatagen.pl -data m -pedfile $ped \
    -whichSamplesFile ceu_trio.ws -callFile calls.brlmm -chip 1 \
    -annotDir "$w/annot" -pop CEU -prog me,pl -binsize 0.3 -MendelErrors removeSNPs \
    -outputDir out > linkdatagen.log 2>&1
cd "$d"

# 2. The port. Its defaults for depth (10) and GQ (20) equal r997's.
# `linkdatagen run` takes one --vcf for each file; the compare script takes a list.
vcfs=() vcf_options=()
for s in "${S[@]}"; do
    vcfs+=("$w/vcf/$s.vcf.gz")
    vcf_options+=(--vcf "$w/vcf/$s.vcf.gz")
done
uv run --project "$SRC" linkdatagen run --ped $ped "${vcf_options[@]}" --annot "$ANNOT37" \
    --pop CEU --regions 22,X --sex-check off --out port37 > port37.log 2>&1

fields=()
for s in "${S[@]}"; do fields+=("$s=$w/fields/$s.tsv.gz"); done
status=0
uv run "$SRC/scripts/hg19_reader_compare.py" --brlmm r997/calls.brlmm \
    --r997-annot "$w/annot/annotHapMap2U.txt" \
    --reader-annot "$w/annot/reader/annotHapMap2U.txt" --fields "${fields[@]}" \
    --ped $ped --vcf "${vcfs[@]}" --annot "$ANNOT37" --pop CEU --out report.md \
    --details details.tsv \
    || status=$?

# Part two of the report: the outputs of linkdatagen.pl, after the readers, against the
# port's (the comparison of compare_r997_trio.sbatch). The two programs call different
# markers, so differences here follow from part one.
uv run "$SRC/scripts/oracle_vcf.py" compare --perl r997 --port port37 \
    --names "$w/annot/names.tsv" > outputs.txt || true
cat outputs.txt

# 3. Counts.
{
    printf 'r997 sites with a call: %s\n' "$(wc -l < r997/calls.brlmm)"
    grep -E 'SNPs that have both|SNPs with allele frequency' r997/vcf2linkdatagen.log || true
    printf 'port run.json, numeric entries:\n'
    uv run python -I -c 'import json,sys; d=json.load(open(sys.argv[1])); print(*[f"{k} {v}" for k, v in d.items() if isinstance(v, (int, float))], sep="\n")' port37/run.json
} > counts.txt
cat counts.txt
exit $status
