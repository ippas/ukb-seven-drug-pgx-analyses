import pysam
import pandas as pd
import sys
import io

# Read table data from stdin
# print("Paste your table data below, then press Enter and Ctrl+D (on Linux/macOS) or Ctrl+Z then Enter (on Windows):")
table_data = sys.stdin.read()

# Read the table into a pandas DataFrame
df = pd.read_csv(io.StringIO(table_data), sep='\s+')

# Define VCF header
header = pysam.VariantHeader()

# Add INFO fields (these are variant-level, not per-sample)
# As discussed, your per-sample 'Genotype' and 'Status' are not standard INFO fields.
# They would be FORMAT fields if you want them per-sample.
# For this script, we'll stick to GT:DS as the FORMAT fields.
header.add_line('##INFO=<ID=DIPLOTYPE_INFO,Number=1,Type=String,Description="Placeholder for general diplotype info (not per-sample)">')
header.add_line('##INFO=<ID=COMMENT_INFO,Number=1,Type=String,Description="Placeholder for general comment info (not per-sample)">')

# Add FORMAT fields
header.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
header.add_line('##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage of ALT allele">')

# Add contig information (required for VCF)
header.add_line('##contig=<ID=chr22,length=51304566>') # Approximate length for chr22

# Add sample names to the header
for sample_id in df['SampleID']:
    header.add_sample(str(sample_id))

# Define VCF output filename
vcf_filename = "output_dosages.vcf"

# Open VCF file for writing
with pysam.VariantFile(vcf_filename, 'w', header=header) as outfile:
    # Define variant details (fixed for this request)
    chrom = 'chr22'
    pos = 42126499
    ref = 'A'
    alt = ['G'] # List of alt alleles

    # Create a new VCF record
    record = outfile.new_record(
        contig=chrom,
        start=pos - 1, # pysam uses 0-based start, VCF is 1-based
        stop=pos,
        alleles=(ref, alt[0]),
        id='.', # No specific ID for this variant
        qual=None, # <--- FIXED THIS LINE: Changed from '.' to None
        filter='PASS' # Assuming pass filter for all variants
    )

    # Iterate through samples and set genotype and dosage information
    for _, row in df.iterrows():
        sample_id = str(row['SampleID'])
        activity_score = float(row['ActivityScore'])

        # Calculate dosage (ActivityScore / 2, capped at 2.0)
        dosage = activity_score / 2.0
        if dosage > 2.0:
            dosage = 2.0

        # Set GT to 0/1 for all samples
        record.samples[sample_id]['GT'] = (0, 1)
        record.samples[sample_id]['DS'] = dosage

    outfile.write(record)

# print(f"\nVCF file '{vcf_filename}' created successfully.")
# print("\n--- Example VCF Content (first few lines) ---")
# Print the content of the generated VCF for quick verification
with open(vcf_filename, 'r') as f:
    for i, line in enumerate(f):
        if i < 15: # Print first 15 lines (header + variant line)
            print(line.strip())
        else:
            print("[... VCF content continues ...]")
            break
