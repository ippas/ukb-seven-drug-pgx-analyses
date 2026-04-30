import csv

participant_genotypes_file = "app62979-participant-hla.csv"
marker_names_file = "app62979-ukb_hla_v2.txt" # Needed for the number of markers
output_dosage_matrix_file = "hla_dosage_matrix.txt"

try:
    # 1. Get the number of markers (variants)
    with open(marker_names_file, 'r') as infile_markers:
        line = infile_markers.readline().strip()
        if not line:
            raise ValueError("Marker file is empty or first line is blank.")
        marker_names = line.split()
    num_markers = len(marker_names)
    if num_markers == 0:
        raise ValueError("No markers found in marker file.")

    # 2. Read participant genotype data (sample-major: list of lists)
    # Each inner list holds the genotypes for one sample
    all_samples_genotypes_str = []
    with open(participant_genotypes_file, 'r', newline='') as infile_participants:
        reader = csv.reader(infile_participants)
        header = next(reader) # Skip header
        
        for i, row in enumerate(reader):
            if not row or len(row) < 2: # Skip empty or incomplete rows
                print(f"Warning: Skipping malformed row {i+2} in '{participant_genotypes_file}'.")
                continue
            
            # row[1] contains the comma-separated genotype string (e.g., "0,1,0,0,...")
            genotype_string = row[1]
            genotypes_for_sample = genotype_string.split(',')
            
            # CRITICAL CHECK: Ensure genotype string length matches num_markers
            if len(genotypes_for_sample) != num_markers:
                print(f"Error: Sample {row[0]} (row {i+2}) has {len(genotypes_for_sample)} genotype values, but expected {num_markers} (from '{marker_names_file}').")
                print("Please ensure your input CSV's genotype strings are complete and match the marker count.")
                print("The example CSV provided in the prompt ('cut -c 1-100') is truncated.")
                print("This script requires the full, untruncated CSV data.")
                # Option: pad or truncate with a warning, but it's better if data is correct.
                # Forcing exit if mismatch to ensure data integrity.
                raise ValueError("Genotype count mismatch for sample.")
            
            all_samples_genotypes_str.append(genotypes_for_sample)

    if not all_samples_genotypes_str:
        raise ValueError("No sample genotype data processed.")
    num_samples = len(all_samples_genotypes_str)

    # 3. Transpose data to be variant-major and write to file
    # Each row in the output file = one variant; columns = samples
    with open(output_dosage_matrix_file, 'w') as outfile:
        for marker_idx in range(num_markers):
            dosages_for_this_marker = []
            for sample_idx in range(num_samples):
                dosages_for_this_marker.append(all_samples_genotypes_str[sample_idx][marker_idx])
            outfile.write(" ".join(dosages_for_this_marker) + "\n")
            
    print(f"Successfully created '{output_dosage_matrix_file}' with {num_markers} variants (rows) and {num_samples} samples (columns).")

except FileNotFoundError as fnf_error:
    print(f"Error: Input file not found. Details: {fnf_error}")
except ValueError as ve:
    print(f"ValueError: {ve}")
except Exception as e:
    print(f"An general error occurred: {e}")
