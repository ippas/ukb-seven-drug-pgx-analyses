import csv

input_csv_file = "app62979-participant-hla.csv"
output_psam_file = "hla_data.psam"

try:
    with open(input_csv_file, 'r', newline='') as infile, \
         open(output_psam_file, 'w') as outfile:
        
        reader = csv.reader(infile)
        header = next(reader) # Skip header row
        
        # Write .psam header
        outfile.write("#FID\tIID\tSID\tMID\tSEX\tPHENO1\n")
        
        count = 0
        for row in reader:
            if not row: # Skip empty rows
                continue
            participant_eid = row[0]
            # Use participant_eid for both FID and IID for simplicity
            # SID, MID, SEX, PHENO are set to default/missing values
            outfile.write(f"{participant_eid}\t{participant_eid}\t0\t0\t0\t-9\n")
            count += 1
    print(f"Successfully created '{output_psam_file}' with {count} samples.")

except FileNotFoundError:
    print(f"Error: Input file '{input_csv_file}' not found.")
except Exception as e:
    print(f"An error occurred: {e}")
