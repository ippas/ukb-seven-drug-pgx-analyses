# HLA Genotype Processing Pipeline

## Overview

This pipeline processes UK Biobank HLA genotyping data from microarray analysis, standardizes nomenclature according to IPD-IMGT/HLA database, and converts the data into standard genomic formats (VCF and PLINK2) for downstream analysis.

## Input Data

- **`app62979-participant-hla.csv`**: UK Biobank participant HLA genotype data
  - Format: CSV with participant IDs and comma-separated dosage values
  - Contains ~500,000 participants with 362 HLA variants

- **`app62979-ukb_hla_v2.txt`**: HLA variant identifiers
  - Format: Tab-separated list of HLA allele names in old nomenclature (e.g., A_101, DPA1_201)
  - Total: 362 HLA variants across multiple loci (HLA-A, B, C, DRB1, DQA1, DQB1, DPA1, DPB1)

- **`Allelelist_history.txt`**: IPD-IMGT/HLA database allele history
  - Source: [github.com/ANHIG/IMGTHLA](https://github.com/ANHIG/IMGTHLA)
  - Version: 3.60.0
  - Used for nomenclature standardization

## Processing Workflow

### 1. HLA Nomenclature Standardization

The `convert_hla.py` script converts old HLA allele names to current IPD-IMGT/HLA nomenclature:

```bash
python3 convert_hla.py Allelelist_history.txt A_101 A_102 ... > converted.hla.txt
```

Features:
- Handles multiple naming conventions (underscore format, asterisk format)
- Prioritizes canonical allele forms (e.g., preferring :01:01 in fields 3-4 for DP/DQ loci)
- Maps variant IDs to their canonical equivalents
- Special handling for complex cases (e.g., DPA1_201 → DPA1*02:01:01:01)

### 2. VCF Generation

The `convert_to_vcf.py` script transforms genotype data into VCF format:

```bash
python3 convert_to_vcf.py
```

Processing steps:
- Reads participant genotype matrix
- Rounds dosage values to diploid genotypes:
  - 0 → 0/0 (homozygous reference)
  - 1 → 0/1 (heterozygous)
  - 2 → 1/1 (homozygous alternate)
- Creates VCF with HLA variants on chromosome 6
- Uses placeholder positions (sequential from 29941259)

### 3. PLINK2 Conversion

Multiple approaches available for PLINK2 format generation:

#### Option A: Direct from VCF
```bash
plink2 --vcf app62979-hla_output.vcf --make-pgen --out app62979-hla_data
```

## Output Files

- **`converted.hla.txt`**: Mapping of old to new HLA nomenclature
  - Format: `old_name<TAB>HLA_ID<TAB>new_name`
  
- **`app62979-hla_output.vcf`**: VCF file with HLA genotypes
  - 362 variants × ~500,000 samples
  - Genotypes encoded as GT field

- **PLINK2 binary files**:
  - `app62979-hla_data.pgen`: Genotype data
  - `app62979-hla_data.pvar`: Variant information
  - `app62979-hla_data.psam`: Sample information

## Requirements

- Python 3.6+
- Required packages: `pandas`, `pysam`, `dxpy`
- PLINK2 (for binary conversion)
- Access to UK Biobank data via DNAnexus platform

## Methods for Scientific Paper

### HLA Genotype Processing and Standardization

HLA genotyping data for 502,486 UK Biobank participants was obtained from microarray analysis, comprising 362 HLA variants across classical HLA loci (HLA-A, -B, -C, -DRB1, -DQA1, -DQB1, -DPA1, -DPB1) and associated genes (DRB3, DRB4, DRB5). The HLA allele nomenclature was standardized according to the IPD-IMGT/HLA database (Version 3.60.0, available at github.com/ANHIG/IMGTHLA) using the Allelelist_history.txt reference file. A custom Python script was developed to map legacy HLA nomenclature (e.g., A_101, DPA1_201) to current IPD-IMGT/HLA format (e.g., A*01:01:01:01, DPA1*02:01:01:01), with special handling for DP and DQ loci to ensure canonical allele representation. Three HLA identifiers (A_4027, A_4386, B_70:20) could not be mapped to the current nomenclature and were excluded from further analysis. The raw microarray-derived dosage values were rounded to integer genotypes (0, 1, or 2) and interpreted as diploid states: 0 corresponding to homozygous absence (0/0), 1 to heterozygous presence (0/1), and 2 to homozygous presence (1/1) of the specific HLA allele. These processed genotypes were converted to Variant Call Format (VCF) using a custom Python script, with each HLA allele treated as an individual biallelic variant positioned on chromosome 6 starting with 29941260 position and incrementing by one for each consecutive haplotype. The reference allele was designated as 'A' (absence of the specific HLA type) and the alternate allele as 'T' (presence of the specific HLA type). Finally, the VCF file was converted to PLINK2 binary format (.pgen, .pvar, .psam) using PLINK v2.00a5 (www.cog-genomics.org/plink/2.0/) with the command: `plink2 --vcf app62979-hla_output.vcf --make-pgen --out app62979-hla_data`, enabling efficient storage and rapid analysis of the HLA genotype data in subsequent association studies.

## References

1. IPD-IMGT/HLA Database: Robinson J, et al. (2020) IPD-IMGT/HLA Database. Nucleic Acids Research. 48:D948-D955
2. UK Biobank HLA imputation: [UK Biobank HLA Typing Documentation](https://biobank.ndph.ox.ac.uk/showcase/showcase/docs/HLA_typing.pdf)
