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
  sed -i 's/1A/1/g' SLCO1B1_genotypes.tsv ; sed -i 's/1B/37/g' SLCO1B1_genotypes.tsv
  python3 scoring.py ${GENES_ARRAY[$i]}_activity_scores.tsv ${GENES_ARRAY[$i]}_genotypes.tsv > ${GENES_ARRAY[$i]}_results.tsv
done

cat CYP2B6_results.tsv | python3 convert_cyp2d6_to_vcf.py chr19 41040054 CYP2B6_dosages.vcf
cat CYP2C19_results.tsv | python3 convert_cyp2d6_to_vcf.py chr10 94809114 CYP2C19_dosages.vcf
cat CYP2C9_results.tsv | python3 convert_cyp2d6_to_vcf.py chr10 94964375 CYP2C9_dosages.vcf
cat CYP3A5_results.tsv | python3 convert_cyp2d6_to_vcf.py chr7 99664095 CYP3A5_dosages.vcf
cat CYP4F2_results.tsv | python3 convert_cyp2d6_to_vcf.py chr19 15888050 CYP4F2_dosages.vcf
cat DPYD_results.tsv | python3 convert_cyp2d6_to_vcf.py chr1 97499401 DPYD_dosages.vcf
cat NUDT15_results.tsv | python3 convert_cyp2d6_to_vcf.py chr13 48045241 NUDT15_dosages.vcf
cat SLCO1B1_results.tsv | python3 convert_cyp2d6_to_vcf.py chr12 21185495 SLCO1B1_dosages.vcf

cat DPYD_dosages.vcf > CYP_dosages.vcf
cat CYP3A5_dosages.vcf | grep -v '#' >> CYP_dosages.vcf
cat CYP2C19_dosages.vcf | grep -v '#' >> CYP_dosages.vcf
cat CYP2C9_dosages.vcf | grep -v '#' >> CYP_dosages.vcf
cat SLCO1B1_dosages.vcf | grep -v '#' >> CYP_dosages.vcf
cat NUDT15_dosages.vcf | grep -v '#' >> CYP_dosages.vcf
cat CYP4F2_dosages.vcf | grep -v '#' >> CYP_dosages.vcf
cat CYP2B6_dosages.vcf | grep -v '#' >> CYP_dosages.vcf
