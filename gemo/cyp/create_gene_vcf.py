#!/usr/bin/env python3
"""
create_gene_vcf.py - Universal VCF generation script for pharmacogene activity scores

Usage:
    python create_gene_vcf.py <gene_results.tsv>

Description:
    Creates VCF files from gene scoring results TSV files.
    Automatically detects gene name from filename and uses appropriate GRCh38 coordinates.
    Sets GT=0/1 for valid scores, GT=./. for NA scores.
    Sets DS (dosage) field to ActivityScore/2 (capped at 2.0).
"""

import pysam
import pandas as pd
import sys
import os
import re

# Gene coordinate mapping (GRCh38 middle positions)
GENE_COORDINATES = {
    'CYP2C9': {'chr': 'chr10', 'pos': 94964375},
    'CYP4F2': {'chr': 'chr19', 'pos': 15888050},
    'DPYD': {'chr': 'chr1', 'pos': 97499401},
    'CYP2C19': {'chr': 'chr10', 'pos': 94809114},
    'CYP3A5': {'chr': 'chr7', 'pos': 99664095},
    'SLCO1B1': {'chr': 'chr12', 'pos': 21185495},
    'CYP2B6': {'chr': 'chr19', 'pos': 41040054},
    'NUDT15': {'chr': 'chr13', 'pos': 48045241}
}

def extract_gene_name(filename):
    """Extract gene name from filename."""
    basename = os.path.basename(filename)
    # Try to extract gene name from patterns like CYP2C9_activity_scores.tsv
    gene_match = re.search(r'([A-Z0-9]+)_', basename)
    if gene_match:
        return gene_match.group(1)
    
    # Try to extract from other patterns
    gene_match = re.search(r'([A-Z0-9]+)', basename)
    if gene_match:
        return gene_match.group(1)
    
    return None

def create_vcf_header(gene_name, samples):
    """Create VCF header with appropriate fields."""
    header = pysam.VariantHeader()
    
    # Add standard VCF fields
    header.add_line('##fileformat=VCFv4.2')
    header.add_line('##source=pharmvar-claude-activity-scores')
    header.add_line(f'##reference=GRCh38')
    
    # Add INFO fields
    header.add_line(f'##INFO=<ID=GENE,Number=1,Type=String,Description="Gene name: {gene_name}">')
    
    # Add FORMAT fields
    header.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    header.add_line('##FORMAT=<ID=DS,Number=1,Type=Float,Description="Activity Score (Dosage)">')
    
    # Add contig information
    coord = GENE_COORDINATES[gene_name]
    chrom_num = coord['chr'].replace('chr', '')
    header.add_line(f'##contig=<ID={coord["chr"]},length=250000000>')
    
    # Add sample names
    for sample_id in samples:
        header.add_sample(str(sample_id))
    
    return header

def main():
    if len(sys.argv) < 2:
        print("Usage: python create_gene_vcf.py <gene_results.tsv>", file=sys.stderr)
        sys.exit(1)
    
    input_file = sys.argv[1]
    
    # Extract gene name from filename
    gene_name = extract_gene_name(input_file)
    if not gene_name or gene_name not in GENE_COORDINATES:
        print(f"Error: Could not determine gene name from filename or gene not supported: {gene_name}", file=sys.stderr)
        print(f"Supported genes: {list(GENE_COORDINATES.keys())}", file=sys.stderr)
        sys.exit(1)
    
    print(f"Processing gene: {gene_name}")
    
    # Read the input file
    try:
        # Read as TSV with whitespace separator
        df = pd.read_csv(input_file, sep='\s+')
    except Exception as e:
        print(f"Error reading file {input_file}: {e}", file=sys.stderr)
        sys.exit(1)
    
    # Check expected columns for results format
    required_cols = ['SampleID', 'Genotype', 'Status', 'ActivityScore']
    if not all(col in df.columns for col in required_cols):
        print(f"Error: Missing required columns. Expected: {required_cols}", file=sys.stderr)
        print(f"Found: {list(df.columns)}", file=sys.stderr)
        sys.exit(1)
    
    # Get gene coordinates
    coord = GENE_COORDINATES[gene_name]
    chrom = coord['chr']
    pos = coord['pos']
    
    # Create VCF header
    samples = df['SampleID'].astype(str).tolist()
    header = create_vcf_header(gene_name, samples)
    
    # Create output filename
    output_file = f"{gene_name}_dosages.vcf"
    
    # Create VCF file
    with pysam.VariantFile(output_file, 'w', header=header) as outfile:
        # Create a single variant record
        record = outfile.new_record(
            contig=chrom,
            start=pos - 1,  # pysam uses 0-based coordinates
            stop=pos,
            alleles=('A', 'G'),  # Reference A, Alternative G
            id='.',  # No specific ID
            qual=None,
            filter='PASS'
        )
        
        # Set INFO field
        record.info['GENE'] = gene_name
        
        # Set sample genotypes and dosages
        for _, row in df.iterrows():
            sample_id = str(row['SampleID'])
            activity_score = row['ActivityScore']
            
            # Handle NA or missing values
            if pd.isna(activity_score) or str(activity_score).upper() == 'NA':
                record.samples[sample_id]['GT'] = (None, None)  # ./.
                record.samples[sample_id]['DS'] = None
            else:
                try:
                    score_float = float(activity_score)
                    
                    # Calculate dosage (ActivityScore / 2, capped at 2.0)
                    dosage = score_float / 2.0
                    if dosage > 2.0:
                        dosage = 2.0
                    
                    record.samples[sample_id]['GT'] = (0, 1)  # 0/1
                    record.samples[sample_id]['DS'] = dosage
                except (ValueError, TypeError):
                    # If score can't be converted to float, treat as NA
                    record.samples[sample_id]['GT'] = (None, None)  # ./.
                    record.samples[sample_id]['DS'] = None
        
        # Write the record
        outfile.write(record)
    
    print(f"VCF file created: {output_file}")
    print(f"Gene: {gene_name}")
    print(f"Position: {chrom}:{pos}")
    print(f"Samples: {len(samples)}")

if __name__ == "__main__":
    main()