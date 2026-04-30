# Step 1: Create the Sample Information File (.psam)

echo '#IID' > HLA_data.psam
cat app62979-participant-hla.csv | cut -d ',' -f 1 | tail +2 >> HLA_data.psam


# Step 2: Create the Variant Information File (.pvar)

printf '#CHROM\tPOS\tID\tREF\tALT' > hla_data.pvar

