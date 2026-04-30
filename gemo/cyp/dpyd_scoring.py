#!/usr/bin/env python3
"""
dpyd_scoring.py - DPYD-specific scoring script

Usage:
    python dpyd_scoring.py <dpyd_activity_scores.tsv> <dpyd_mapping.tsv> <genotypes_file>

Description:
    Scores DPYD genotypes that use HGVS nomenclature (e.g., c.2846A>T) or "Reference".
    Converts HGVS to rs IDs using mapping file and looks up activity scores.
    "Reference" alleles are assigned a score of 1.0.
"""

import sys
import re

def load_activity_scores(activity_file):
    """
    Reads rs ID activity scores from TSV file.
    Returns a dict: { rs_id (str): float(activity_score) }.
    """
    activity_dict = {}
    with open(activity_file, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            
            parts = line.split('\t')
            if len(parts) < 2:
                continue
            
            rs_id = parts[0].strip()
            try:
                score = float(parts[1].strip()) if parts[1].strip() != 'NA' else None
            except ValueError:
                score = None
            
            activity_dict[rs_id] = score
    
    return activity_dict

def load_hgvs_mapping(mapping_file):
    """
    Reads HGVS to rs ID mapping from TSV file.
    Returns a dict: { hgvs (str): rs_id (str) }.
    """
    hgvs_to_rs = {}
    with open(mapping_file, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            
            parts = line.split('\t')
            if len(parts) < 2:
                continue
            
            hgvs = parts[0].strip()
            rs_id = parts[1].strip()
            hgvs_to_rs[hgvs] = rs_id
    
    return hgvs_to_rs

def get_allele_activity(allele, activity_dict, hgvs_to_rs):
    """
    Returns the activity score for a single allele.
    Handles "Reference", HGVS notation, and direct rs IDs.
    """
    allele = allele.strip()
    
    # Handle Reference allele
    if allele.lower() == 'reference':
        return 1.0
    
    # Check if it's already an rs ID
    if allele.startswith('rs') and allele in activity_dict:
        return activity_dict[allele]
    
    # Try to map HGVS to rs ID
    if allele in hgvs_to_rs:
        rs_id = hgvs_to_rs[allele]
        if rs_id in activity_dict:
            return activity_dict[rs_id]
    
    # If not found, return None (will be output as NA)
    return None

def parse_diplotype(diplotype_str, activity_dict, hgvs_to_rs):
    """
    Parse a diplotype (e.g., 'Reference/c.2846A>T').
    Returns the sum of both allele activities or None if any unknown.
    """
    diplotype_str = diplotype_str.strip()
    
    # Handle compound heterozygotes with '+' (e.g., "Reference+chr1.g.97573863C>T")
    # Split by '/' first to get the two alleles
    if '/' not in diplotype_str:
        # Single allele case (shouldn't happen for diplotypes)
        return get_allele_activity(diplotype_str, activity_dict, hgvs_to_rs)
    
    alleles = diplotype_str.split('/')
    if len(alleles) != 2:
        return None
    
    total_score = 0.0
    
    for allele in alleles:
        # Handle compound alleles with '+'
        if '+' in allele:
            # For compound alleles, we need to handle each part
            # For now, take the first variant as the functional one
            # This might need adjustment based on DPYD-specific rules
            sub_alleles = allele.split('+')
            # Use the first non-Reference allele if present
            allele_score = None
            for sub_allele in sub_alleles:
                score = get_allele_activity(sub_allele, activity_dict, hgvs_to_rs)
                if score is not None and sub_allele.lower() != 'reference':
                    allele_score = score
                    break
            # If all sub-alleles are Reference or unknown, use Reference score
            if allele_score is None:
                allele_score = get_allele_activity('Reference', activity_dict, hgvs_to_rs)
        else:
            allele_score = get_allele_activity(allele, activity_dict, hgvs_to_rs)
        
        if allele_score is None:
            return None
        
        total_score += allele_score
    
    return total_score

def main():
    if len(sys.argv) < 4:
        print("Usage: python dpyd_scoring.py <dpyd_activity_scores.tsv> <dpyd_mapping.tsv> <genotypes_file>", file=sys.stderr)
        sys.exit(1)
    
    activity_file = sys.argv[1]
    mapping_file = sys.argv[2]
    genotypes_file = sys.argv[3]
    
    # Load data
    activity_dict = load_activity_scores(activity_file)
    hgvs_to_rs = load_hgvs_mapping(mapping_file)
    
    # Add Reference to activity dict
    activity_dict['Reference'] = 1.0
    
    # Process genotypes
    print("SampleID\tGenotype\tStatus\tActivityScore")  # header
    
    with open(genotypes_file, 'r', encoding='utf-8') as gf:
        for line in gf:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            
            # Parse input line - expecting: SampleID Genotype Status
            parts = line.split('\t')
            if len(parts) < 3:
                # Try splitting by multiple spaces
                parts = line.split()
            
            if len(parts) < 3:
                continue
            
            sample_id = parts[0].strip()
            genotype = parts[1].strip()
            status = parts[2].strip()
            
            # Calculate activity score
            score = parse_diplotype(genotype, activity_dict, hgvs_to_rs)
            
            if score is None:
                score_str = "NA"
            else:
                score_str = f"{score:.2f}"
            
            print(f"{sample_id}\t{genotype}\t{status}\t{score_str}")

if __name__ == "__main__":
    main()