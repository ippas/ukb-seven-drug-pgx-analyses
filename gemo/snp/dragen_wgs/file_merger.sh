#!/bin/bash
set -euo pipefail

if [[ "$#" -ne 1 ]]; then
    echo "Usage: $0 <chromosome_number>"
    exit 1
fi

CHR="$1"

INPUT_DIR="/cluster/"
WORKDIR="/cluster/tmp_chr${CHR}"
OUTPUT_PREFIX="/cluster/chr${CHR}_merged"        # merged PLINK1 (pre-PLINK2)
PLINK2_PREFIX="/cluster/chr${CHR}_merged"        # merged PLINK2 (pre-filter)
DX_DEST="/results/gemo/snp/chr${CHR}_dragen_wgs/"
mkdir -p "$WORKDIR"


RAW_TXT="${INPUT_DIR}/keep_pos_ch${CHR}_pt2.txt"
if [[ ! -s "$RAW_TXT" ]]; then
      echo "ERROR: Missing coords raw TXT: $RAW_TXT"
      exit 1
fi

awk 'NR>1 {print $3, $4, $5}' OFS="\t" "$RAW_TXT" > "${WORKDIR}/chr${CHR}_to_include.txt"

variants_to_include="${WORKDIR}/chr${CHR}_to_include.txt"

echo "Variants to keep generated"

echo "========================================================================================="

cd "$INPUT_DIR"

# dx download /results/gemo/snp/chr${CHR}/*.bed
# dx download /results/gemo/snp/chr${CHR}/*.bim
# dx download /results/gemo/snp/chr${CHR}/*.fam

PREFIXES=($(ls plink_group_*.bed | sed 's/\.bed//'))
cd - >/dev/null

if [[ ${#PREFIXES[@]} -eq 0 ]]; then
        echo "ERROR: No plink_group_*.bed found in $INPUT_DIR"
        exit 1
fi

STD_DIR="$WORKDIR/std_plink1"
mkdir -p "$STD_DIR"

for p in "${PREFIXES[@]}"; do
        awk 'BEGIN{OFS="\t"}{$2=$1":"$4":"$5":"$6; print}' "$INPUT_DIR/$p.bim" > "$STD_DIR/$(basename "$p").bim"
        cp "$INPUT_DIR/$p.bed" "$STD_DIR/$(basename "$p").bed"
        cp "$INPUT_DIR/$p.fam" "$STD_DIR/$(basename "$p").fam"
done

BASE="${PREFIXES[0]}"
MERGE_LIST="$WORKDIR/merge_list.txt"
: > "$MERGE_LIST"
for ((i=1;i<${#PREFIXES[@]};i++)); do
        b="$(basename "${PREFIXES[$i]}")"
        echo -e "$STD_DIR/$b.bed\t$STD_DIR/$b.bim\t$STD_DIR/$b.fam" >> "$MERGE_LIST"
done

if [[ -s "$MERGE_LIST" ]]; then
        plink --bfile "$STD_DIR/$(basename "$BASE")" \
              --merge-list "$MERGE_LIST" \
              --make-bed --out "$OUTPUT_PREFIX"
else
        cp "$STD_DIR/$(basename "$BASE").bed" "$OUTPUT_PREFIX.bed"
        cp "$STD_DIR/$(basename "$BASE").bim" "$OUTPUT_PREFIX.bim"
        cp "$STD_DIR/$(basename "$BASE").fam" "$OUTPUT_PREFIX.fam"
fi

echo "PLINK merged!"

echo "=================================================================================="

REMOVE_TXT="$WORKDIR/remove.txt"
awk '($1 ~ /^W/ || $1 ~ /^-/ || $2 ~ /^W/ || $2 ~ /^-/) {print $1, $2}' OFS="\t" "$OUTPUT_PREFIX.fam" > "$REMOVE_TXT"
echo "Samples to remove (WS* or -*): $(wc -l < "$REMOVE_TXT")"

plink2 --bfile "$OUTPUT_PREFIX" \
        --remove "$REMOVE_TXT" \
        --extract range ${variants_to_include} \
        --double-id \
        --set-all-var-ids '@-#-$r-$a' \
        --make-pgen --out "${WORKDIR}/chr${CHR}_snv"
        
plink2 --pfile "${WORKDIR}/chr${CHR}_snv" --make-bed --out "${WORKDIR}/chr${CHR}_snv"

plink2 --pfile "${WORKDIR}/chr${CHR}_snv" --export vcf-iid bgz --out "${WORKDIR}/chr${CHR}_snv"
