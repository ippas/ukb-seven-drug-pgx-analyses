GENES_TO_PROCESS="CYP2C9 CYP2D6 CYP4F2 CYP2C19 CYP3A5 DPYD SLCO1B1 CYP2B6 NUDT15"
VCF_PARTS="c10_b24 c22_b16 c19_b23 c10_b24 c7_b25 c1_b45 c12_b9 c19_b40 c13_b7"

# Convert strings to arrays
GENES_ARRAY=($GENES_TO_PROCESS)
VCF_ARRAY=($VCF_PARTS)

# Loop using array indices
for i in ${!GENES_ARRAY[@]}
do
  echo "Gene: ${GENES_ARRAY[$i]}, VCF Part: ${VCF_ARRAY[$i]}"
  cat pgxpop-part-${VCF_ARRAY[$i]}-${GENES_ARRAY[$i]}.txt | cut -d ',' -f1,3 | sed 's/,/\t/' | sed 's/$/\tPASS/' | sed 's|\*1\+chr10.g.94781859G>A/\*35;||' | tail +2 > ${GENES_ARRAY[$i]}_genotypes.tsv

done
