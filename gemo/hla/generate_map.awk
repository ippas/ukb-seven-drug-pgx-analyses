# generate_map.awk
# Usage: awk -f generate_map.awk app62979-ukb_hla_v2.txt > output.map
{
    # Column 1: Chromosome (placeholder '1')
    # Column 2: Marker ID ($0 contains the whole line, which is the marker ID)
    # Column 3: Genetic distance in centimorgans (placeholder '0')
    # Column 4: Base-pair position (sequential, using NR for line number)
    # Column 5: Allele 1 (placeholder 'A')
    # Column 6: Allele 2 (placeholder 'T')
    print "1", $0, "0", NR, "A", "T"
}
