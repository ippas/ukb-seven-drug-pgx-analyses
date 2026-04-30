#!/usr/bin/env python3
"""
create_gene_vcf_fast.py - Fast VCF generation for large sample sets

Usage:
    python create_gene_vcf_fast.py <gene_results.tsv>

Description:
    Optimized for speed - writes VCF directly without pysam.
    Handles 500,000+ samples efficiently.
"""

import sys
import os
import re
from datetime import datetime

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
    gene_match = re.search(r'([A-Z0-9]+)_', basename)
    if gene_match:
        return gene_match.group(1)
    return None

def main():
    if len(sys.argv) < 2:
        print("Usage: python create_gene_vcf_fast.py <gene_results.tsv>", file=sys.stderr)
        sys.exit(1)
    
    input_file = sys.argv[1]
    
    # Extract gene name
    gene_name = extract_gene_name(input_file)
    if not gene_name or gene_name not in GENE_COORDINATES:
        print(f"Error: Could not determine gene name or gene not supported: {gene_name}", file=sys.stderr)
        print(f"Supported genes: {list(GENE_COORDINATES.keys())}", file=sys.stderr)
        sys.exit(1)
    
    print(f"Processing gene: {gene_name}")
    start_time = datetime.now()
    
    # Get gene coordinates
    coord = GENE_COORDINATES[gene_name]
    chrom = coord['chr']
    pos = coord['pos']
    
    # Output filename
    output_file = f"{gene_name}_dosages.vcf"
    
    # Process input and write VCF
    sample_count = 0
    with open(input_file, 'r') as infile, open(output_file, 'w') as outfile:
        # Read header to get column positions
        header_line = infile.readline().strip()
        headers = header_line.split()
        
        # Verify required columns
        try:
            sample_idx = headers.index('SampleID')
            score_idx = headers.index('ActivityScore')
        except ValueError:
            print("Error: Required columns 'SampleID' and 'ActivityScore' not found", file=sys.stderr)
            sys.exit(1)
        
        # Collect all samples and their scores
        samples = []
        genotypes = []
        dosages = []
        
        print("Reading input file...")
        for line in infile:
            parts = line.strip().split()
            if len(parts) > max(sample_idx, score_idx):
                sample_id = parts[sample_idx]
                activity_score = parts[score_idx]
                
                samples.append(sample_id)
                
                # Handle NA values
                if activity_score.upper() == 'NA':
                    genotypes.append('./.')
                    dosages.append('.')
                else:
                    try:
                        score_float = float(activity_score)
                        # Calculate dosage (ActivityScore / 2, capped at 2.0)
                        dosage = min(score_float / 2.0, 2.0)
                        genotypes.append('0/1')
                        dosages.append(f"{dosage:.2f}")
                    except ValueError:
                        genotypes.append('./.')
                        dosages.append('.')
                
                sample_count += 1
                if sample_count % 10000 == 0:
                    print(f"  Processed {sample_count} samples...")
        
        print(f"Writing VCF for {sample_count} samples...")
        
        # Write VCF header
        outfile.write("##fileformat=VCFv4.2\n")
        outfile.write("##source=pharmvar-claude-fast\n")
        outfile.write("##reference=GRCh38\n")
        outfile.write(f"##INFO=<ID=GENE,Number=1,Type=String,Description=\"Gene name: {gene_name}\">\n")
        outfile.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
        outfile.write("##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"Dosage of ALT allele\">\n")
        outfile.write(f"##contig=<ID={chrom}>\n")
        
        # Write column header
        outfile.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT")
        for sample in samples:
            outfile.write(f"\t{sample}")
        outfile.write("\n")
        
        # Write variant line
        outfile.write(f"{chrom}\t{pos}\t.\tA\tG\t.\tPASS\tGENE={gene_name}\tGT:DS")
        
        # Write genotypes and dosages for all samples
        for i in range(sample_count):
            outfile.write(f"\t{genotypes[i]}:{dosages[i]}")
        outfile.write("\n")
    
    end_time = datetime.now()
    duration = (end_time - start_time).total_seconds()
    
    print(f"VCF file created: {output_file}")
    print(f"Gene: {gene_name}")
    print(f"Position: {chrom}:{pos}")
    print(f"Samples: {sample_count}")
    print(f"Time taken: {duration:.1f} seconds")

if __name__ == "__main__":
    main()