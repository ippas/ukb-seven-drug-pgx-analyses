#!/bin/bash

PARTICIPANT_CSV="app62979-participant-hla.csv"
MARKER_TXT="app62979-ukb_hla_v2.txt"
OUTPUT_PREFIX="app62979-hla_data"

# Create.map file
#awk '{print "1", $0, "0", NR, "A", "T"}' "${MARKER_TXT}" > "${OUTPUT_PREFIX}.map"

#echo "Generated ${OUTPUT_PREFIX}.map"

# Create.ped file
awk '
BEGIN { FS=","; OFS=" " }
NR > 1 {
    printf "%s %s 0 0 0 -9", $1, $1;
    n_genotypes = split($2, genotypes, ",");
    for (i = 1; i <= n_genotypes; i++) {
        if (genotypes[i] == "0") {
            printf " A A";
        } else if (genotypes[i] == "1") {
            printf " A T";
        } else if (genotypes[i] == "2") {
            printf " T T";
        } else {
            printf " 0 0"; # Missing genotype for unknown values
        }
    }
    printf "\n";
}
' "${PARTICIPANT_CSV}" > "${OUTPUT_PREFIX}.ped"

echo "Generated ${OUTPUT_PREFIX}.ped"

# PLINK2 conversion (ensure plink2 is in your PATH)
plink2 --ped "${OUTPUT_PREFIX}.ped" \
       --map "${OUTPUT_PREFIX}.map" \
       --make-pgen \
       --out "${OUTPUT_PREFIX}"

echo "PLINK2 conversion complete. Output files: ${OUTPUT_PREFIX}.pgen, ${OUTPUT_PREFIX}.pvar, ${OUTPUT_PREFIX}.psam"
