#!/bin/bash

DIR="/mnt/project/Bulk/Exome sequences/Population level exome OQFE variants, pVCF format - final release/"

declare -A gene_to_chrom
gene_to_chrom=(
    ["CYP2C9"]="10"
    ["CYP2D6"]="22"
    ["CYP4F2"]="19"
    ["CYP2C19"]="10"
    ["CYP3A5"]="7"
    ["DPYD"]="1"
    ["SLCO1B1"]="12"
    ["CYP2B6"]="19"
    ["NUDT15"]="13"
)

GENES_TO_PROCESS="CYP2C9 CYP2D6 CYP4F2 CYP2C19 CYP3A5 DPYD SLCO1B1 CYP2B6 NUDT15"
#VCF_PARTS="chr-22-b16 chr-19-b23 chr-8-b5 chr-19-b40 chr-7-b25 chr-13-b7 chr-12-b9 chr-1-b45 chr-10-b24"
VCF_PARTS="c22_b16 c19_b23 c8_b5 c19_b40 c7_b25 c13_b7 c12_b9 c1_b45 c10_b24"

for GENE in $GENES_TO_PROCESS
do
    expected_chrom_num=${gene_to_chrom[$GENE]}
    for PART in $VCF_PARTS
    do
        part_chrom_num=$(echo "$PART" | cut -d'_' -f1 | sed 's/c//')

        if [[ "$part_chrom_num" == "$expected_chrom_num" ]]; then
            echo "Analyze $GENE (chr$expected_chrom_num) for $PART (file from chr$part_chrom_num)..."

            python /opt/notebooks/PGxPOP/bin/PGxPOP.py \
                --vcf "$DIR/ukb23157_${PART}_v1.vcf.gz" \
                -g "$GENE" \
                --build grch38 \
                > "pgxpop-part-$PART-$GENE.log" 2>&1

            mv pgxpop_results.txt "pgxpop-part-$PART-$GENE.txt"
        fi
    done
done

echo "End"
