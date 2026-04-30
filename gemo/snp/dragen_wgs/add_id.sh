#!/bin/bash
set -euo pipefail

export PATH="/opt/conda/envs/bcftools-env/bin:$PATH"

INPUT_VCF="/cluster/chr21_dragen_wgs.vcf.bgz"
OUTPUT_VCF="/cluster/chr21_dragen_wgs_with_ids.vcf.bgz"
ID_TABLE="/cluster/id_table.tsv"

bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\n' "$INPUT_VCF" | \
awk '{
    chrom = $1;          
    chrom_clean = chrom;
    gsub(/^chr/, "", chrom_clean);
    id = ($3 == "." || $3 == "") ? chrom_clean "-" $2 "-" $4 "-" $5 : $3;
    print chrom, $2, $4, $5, id;
}' OFS='\t' > "$ID_TABLE"

bgzip -f "$ID_TABLE"
tabix -s 1 -b 2 -e 2 "$ID_TABLE.gz"

bcftools annotate -a "$ID_TABLE.gz" -c CHROM,POS,REF,ALT,ID -O z -o "$OUTPUT_VCF" "$INPUT_VCF"
tabix -p vcf "$OUTPUT_VCF"