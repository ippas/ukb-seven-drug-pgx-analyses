marker_names_file = "app62979-ukb_hla_v2.txt"
output_pvar_file = "hla_data.pvar"

try:
    with open(marker_names_file, 'r') as infile:
        # Read the first line and split by whitespace to get marker names
        line = infile.readline().strip()
        if not line:
            raise ValueError("Marker file is empty or first line is blank.")
        marker_names = line.split() # Splits by any whitespace and handles multiple spaces

    with open(output_pvar_file, 'w') as outfile:
        # Write .pvar header
        outfile.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        
        for i, marker_id in enumerate(marker_names):
            # HLA is on chromosome 6
            # Using sequential positions (1-based)
            # REF='N' (e.g., Not present/reference), ALT='P' (e.g., Present/alternative)
            # QUAL, FILTER, INFO can be placeholders
            outfile.write(f"6\t{i+1}\t{marker_id}\tN\tP\t.\tPASS\t.\n")
            
    print(f"Successfully created '{output_pvar_file}' with {len(marker_names)} variants.")
    # Store marker_names for use in the next step if needed, or re-read
    # For simplicity, the next script will also read the marker file to get num_markers.

except FileNotFoundError:
    print(f"Error: Input file '{marker_names_file}' not found.")
except ValueError as ve:
    print(f"ValueError: {ve}")
except Exception as e:
    print(f"An error occurred: {e}")
