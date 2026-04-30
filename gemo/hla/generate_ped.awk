# generate_ped.awk
# Usage: awk -F, -f generate_ped.awk app62979-participant-hla.csv > output.ped
BEGIN { OFS=" " } # Set output field separator to space
NR > 1 { # Skip header row
    # Column 1: Family ID (using participant ID)
    # Column 2: Individual ID (using participant ID)
    # Column 3: Paternal ID (default '0')
    # Column 4: Maternal ID (default '0')
    # Column 5: Sex (default '0' for unknown)
    # Column 6: Phenotype (default '-9' for missing)
    printf "%s %s 0 0 0 -9", $1, $1 # $1 is participant ID

    # Process genotype string (assuming it's in the second field, $2)
    n_genotypes = split($2, genotypes, ",")
    for (i = 1; i <= n_genotypes; i++) {
        if (genotypes[i] == "0") {
            printf " A A"
        } else if (genotypes[i] == "1") {
            printf " A T"
        } else if (genotypes[i] == "2") {
            printf " T T"
        } else {
            # Handle unexpected genotype values, e.g., print missing '0 0'
            # Or exit with an error: e.g., print "Error: Invalid genotype " genotypes[i] " for " $1 > "/dev/stderr"; exit 1
            printf " 0 0" # Defaulting to missing for unknown values
        }
    }
    printf "\n"
}
