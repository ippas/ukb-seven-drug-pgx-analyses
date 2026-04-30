---

## Description of Analysis Workflow

This document describes the steps taken to process CYP2D6 genotype data, calculate activity scores, convert relevant information to VCF format with dosage, and prepare it for further analysis using PLINK2.

### 1. Initial Setup and Environment Preparation

The process began by setting up a Python virtual environment to manage project dependencies. This ensures that specific versions of libraries are used and avoids conflicts with system-wide packages.

```bash
python3 -m venv venv
source venv/bin/activate
```

Essential Python packages, `pysam` and `pandas`, were installed within this environment, as they are crucial for VCF manipulation and data handling, respectively.

```bash
python3 -m pip install pysam
python3 -m pip install pandas
```

A text editor (`nano`) was used to create and modify Python scripts.

```bash
sudo apt install nano # If nano is not already installed
nano cyp2d6_scoring.py
nano convert_cyp2d6_to_vcf.py
```

### 2. Data Exploration and Preparation

The primary data source consists of DRAGEN-generated CYP2D6 genotype calls, likely from a large genomic dataset like the UK Biobank's 500k release. The location of this data was identified and stored in an environment variable for easier access.

```bash
export MYDIR="/mnt/project/Bulk/DRAGEN WGS/Whole genome CYP2D6 genotype calls (DRAGEN) [500k release]/"
ls "$MYDIR" # To inspect the directory structure
ls "$MYDIR"/10/ | head # To check contents of a sub-directory
cat "$MYDIR"/10/0000000_24065_0_0.dragen.cyp2d6.tsv | head # To view an example raw genotype file (participant EID hidden by 0000000)
```

A specific file containing CYP2D6 activity scores from pharmvar (`cyp2d6_activity_score.csv`) was prepared. This file maps CYP2D6 star alleles to their functional activity scores. A modification was made to remove "CYP2D6" prefix from the star alleles to match the format expected by the scoring script.

```bash
nano cyp2d6_activity_score.csv # Initial inspection/creation
sed -i 's/CYP2D6//' cyp2d6_activity_score.csv # Remove "CYP2D6" prefix
head cyp2d6_activity_score.csv # Verify change
```

A consolidated genotype file (`cyp2d6_genotypes.tsv`) was prepared, likely by concatenating or processing individual DRAGEN output files. This file contains `SampleID`, `Genotype`, and `Status` columns.

```bash
cat cyp2d6_genotypes.tsv | wc -l # Check number of lines
head cyp2d6_genotypes.tsv # Inspect format
```

### 3. CYP2D6 Activity Score Calculation

A custom Python script, `cyp2d6_scoring.py`, was developed to calculate the total activity score for each sample based on their CYP2D6 diplotype.

**Script (`cyp2d6_scoring.py`) Overview:**

This script reads a star-allele activity file and a genotype file. For each sample, it parses the diplotype, handles complex genotypes (e.g., multiple calls separated by ';', duplications like `*68`, and sub-alleles like `.002`), and sums the activity scores of the constituent alleles. Unknown alleles result in an "NA" score.

```python
#!/usr/bin/env python3
"""
cyp2d6_scoring.py

Usage:
    python cyp2d6_scoring.py <activity_scores_file> <variants_file>

Description:
    1) Reads a CSV/TSV file with columns: StarAllele, ActivityScore.
    2) Reads a second file containing genotype data (SampleID, Genotype, Status).
    3) For each sample's genotype:
        - If the Genotype is "None" or "No_call", produce an NA ActivityScore.
        - Otherwise, parse the genotype (handle multiple calls separated by ';').
        - If a star allele is unknown, produce NA.
        - If all alleles are known, output a numeric ActivityScore.

Outputs:
    SampleID, Genotype, Status, ActivityScore (or NA).
"""

import sys

# ... (load_activity_scores, canonicalize_star_allele, get_star_allele_activity,
#      parse_allele, parse_diplotype, parse_genotype_with_semicolons functions are as provided in the prompt) ...

def main():
    if len(sys.argv) < 3:
        print("Usage: python cyp2d6_scoring.py <activity_scores_file> <variants_file>", file=sys.stderr)
        sys.exit(1)

    activity_file = sys.argv[1]
    variants_file = sys.argv[2]

    # 1) Load star-allele activities
    star_allele_dict = load_activity_scores(activity_file)

    # 2) Process variants
    print("SampleID\tGenotype\tStatus\tActivityScore")  # header
    with open(variants_file, 'r', encoding='utf-8') as vf:
        for line in vf:
            line = line.strip()
            if not line or line.startswith('#'):
                continue

            parts = line.split()
            # Expect at least 3 columns: SampleID, Genotype, Status
            if len(parts) < 3:
                continue

            sample_id = parts[0].strip()
            genotype_str = parts[1].strip()
            status = parts[2].strip()

            # If genotype is "None" or "No_call", produce NA
            if genotype_str.lower() in ["none", "no_call"]:
                final_score = None
            else:
                final_score = parse_genotype_with_semicolons(genotype_str, star_allele_dict, sample_id=sample_id)

            if final_score is None:
                score_str = "NA"
            else:
                score_str = f"{final_score:.2f}"

            print(f"{sample_id}\t{genotype_str}\t{status}\t{score_str}")

if __name__ == "__main__":
    main()
```

The scoring script was executed, taking the activity score mapping and the genotype file as inputs, and redirecting its output to a new file, `cyp2d6_scores.tsv`.

```bash
python cyp2d6_scoring.py cyp2d6_activity_score.csv cyp2d6_genotypes.tsv >> cyp2d6_scores.tsv
cat cyp2d6_scores.tsv | head -20 # Inspect generated scores
```

### 4. Conversion to VCF with Dosage Information

The activity scores were then converted into a VCF (Variant Call Format) file, which is a standard format for genetic variant data. This conversion was performed by a dedicated Python script, `convert_cyp2d6_to_vcf.py`, utilizing the `pysam` library.

**Script (`convert_cyp2d6_to_vcf.py`) Overview:**

This script reads the `SampleID`, `Genotype`, `Status`, and `ActivityScore` data from standard input (stdin). It generates a single VCF variant record at a fixed position (`chr22:42,126,499`) with a reference allele 'A' and an alternate allele 'G'. For each sample, it sets the `GT` (Genotype) field to `0/1` (heterozygous) and calculates the `DS` (Dosage) field by dividing the `ActivityScore` by 2, capping the result at 2.0. The script ensures correct handling of VCF quality (QUAL) field by setting it to `None` when no specific quality score is available.

```python
import pysam
import pandas as pd
import sys
import io

# Read table data from stdin
# The script prompts the user to paste data or pipe it.
table_data = sys.stdin.read()

# Read the table into a pandas DataFrame
df = pd.read_csv(io.StringIO(table_data), sep='\s+')

# Define VCF header
header = pysam.VariantHeader()

# Add INFO fields (placeholder for variant-level info, not per-sample)
header.add_line('##INFO=<ID=DIPLOTYPE_INFO,Number=1,Type=String,Description="Placeholder for general diplotype info (not per-sample)">')
header.add_line('##INFO=<ID=COMMENT_INFO,Number=1,Type=String,Description="Placeholder for general comment info (not per-sample)">')

# Add FORMAT fields for per-sample data
header.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
header.add_line('##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage of ALT allele">')

# Add contig information (required for VCF)
header.add_line('##contig=<ID=chr22,length=51304566>') # Approximate length for chr22

# Add sample names to the header
for sample_id in df['SampleID']:
    header.add_sample(str(sample_id))

# Define VCF output filename
vcf_filename = "cyp2d6_dosages.vcf" # Changed from output_dosages.vcf for consistency with history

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
        qual=None, # Correctly set to None for missing quality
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

print(f"\nVCF file '{vcf_filename}' created successfully.")
```

The script was executed by piping the first 20 lines of the `cyp2d6_scores.tsv` file as input and redirecting the VCF output to `cyp2d6_dosages.vcf`.

```bash
cat cyp2d6_scores.tsv | head -20 | python3 convert_cyp2d6_to_vcf.py > cyp2d6_dosages.vcf
cat cyp2d6_dosages.vcf # Inspect generated VCF
```

### 5. PLINK2 Conversion for Downstream Analysis

Finally, the generated VCF file containing dosage information was converted into PLINK2's native binary format (`.pgen`, `.psam`, `.pvar`) for efficient downstream genetic association analysis.

First, PLINK2 was downloaded and made executable:

```bash
wget https://s3.amazonaws.com/plink2-assets/alpha5/plink2_linux_x86_64_20250604.zip
unzip plink2_linux_x86_64_20250604.zip && rm plink2_linux_x86_64_20250604.zip && chmod +x plink2 && sudo mv plink2 /usr/local/bin/
```

Then, the conversion was performed using the `plink2` command-line tool:

```bash
./plink2 --vcf cyp2d6_dosages.vcf dosage=DS --make-pgen --out cyp2d6_dosage
```

This command specifies the input VCF (`cyp2d6_dosages.vcf`), instructs PLINK2 to import the `DS` (Dosage) field, and outputs the data in the `.pgen` format with the prefix `cyp2d6_dosage`. This generates `cyp2d6_dosage.pgen`, `cyp2d6_dosage.psam`, and `cyp2d6_dosage.pvar`.

### 6. Data Management and Archiving

Throughout the process, intermediate and final files were uploaded to a remote storage path (`/results/gemo/cyp2d6/`) using the `dx upload` command, likely in a cloud environment such as DNAnexus. Markdown documentation of the steps (`cyp2d6.md`) was also maintained and uploaded.

```bash
dx upload cyp2d6_genotypes.tsv --path /results/gemo/cyp2d6/
dx upload cyp2d6_scores.tsv --path /results/gemo/cyp2d6/
dx upload cyp2d6_dosages.vcf --path /results/gemo/cyp2d6/
dx upload cyp2d6_dosage.pgen --path /results/gemo/cyp2d6/
dx upload cyp2d6_dosage.psam --path /results/gemo/cyp2d6/
dx upload cyp2d6_dosage.pvar --path /results/gemo/cyp2d6/
dx upload cyp2d6.md --path /results/gemo/cyp2d6/
```

---

## Method Paragraph for Scientific Paper

### Method for CYP2D6 Activity Score Calculation

CYP2D6 genotype data for [Number] samples was retrieved from the [Source of DRAGEN genotype calls, e.g., UK Biobank WGS 500k release] project, specifically from DRAGEN-generated whole-genome CYP2D6 genotype calls (500k release)`. A custom Python script was developed to calculate the CYP2D6 activity score for each sample based on their diplotype. The script utilized a predefined star-allele activity score mapping provided in PharmVar (April 2025) activity score, where star alleles were assigned value from 0 (poor metabolizer) to 2 (hipermetabolizer). Then using custom script complex diplotypes for each sample were assigned total activity score, including those with multiple possible calls (average), allele duplications (multiplication), to compute a continuous activity score. If an unknown star allele was encountered, or if the genotype was explicitly No call, the activity score was designated as missing data.

Subsequently, the total per sample scores data was transformed into a VCF format using pysam (version [pysam version]) library. For this conversion, a single arbitrary variant on chromosome 22 (chr22:42,126,499) with reference allele 'A' and alternate allele 'G' was used as a placeholder. For each sample, the VCF file's `FORMAT` field was populated with `GT` (Genotype) set to `0/1` (heterozygous) and `DS` (Dosage) derived from the calculated Total Activity Score. Specifically, the DS value was computed as the Activity Score divided by 2, with a maximum threshold of 2.0 to represent the maximum expected alternate allele dosage for a diploid organism. Missing quality scores were explicitly represented as `None` in the VCF output.

Finally, the vcf file was converted to the PLINK2 binary file format (`.pgen`, `.psam`, `.pvar`) for efficient storage and downstream genetic association analysis. This conversion was performed using PLINK2 (version `alpha5_20250604`), with the command `./plink2 --vcf cyp2d6_dosages.vcf dosage=DS --make-pgen --out cyp2d6_dosage`.

#1
