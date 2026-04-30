#!/usr/bin/env python3
import re
import subprocess
import sys

def extract_allele_functions(gene_name, html_file):
    """Extract star allele functions for a specific gene using proper HTML row parsing"""
    
    # Split HTML by table rows
    cmd = f"cat {html_file} | sed 's|</tr>|</tr>\\n|g'"
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    rows = result.stdout.split('\n')
    
    allele_functions = {}
    
    # Process each row
    for row in rows:
        if 'signature-haplotype-row' in row and f'{gene_name}*' in row:
            # Extract the star allele number (core allele without dot)
            allele_match = re.search(rf'{gene_name}\*(\d+)</a>', row)
            if allele_match:
                allele_num = allele_match.group(1)
                star_allele = f"*{allele_num}"
                
                # Extract function information from the same row
                if 'normal function' in row:
                    function = 'normal function'
                elif 'decreased function' in row:
                    function = 'decreased function'
                elif 'no function' in row:
                    function = 'no function'
                elif 'increased function' in row:
                    function = 'increased function'
                elif 'uncertain function' in row:
                    function = 'uncertain function'
                else:
                    # Try to extract from icon or tooltip
                    if 'icon-normal-function' in row:
                        function = 'normal function'
                    elif 'icon-decreased-function' in row:
                        function = 'decreased function'
                    elif 'icon-no-function' in row:
                        function = 'no function'
                    elif 'icon-increased-function' in row:
                        function = 'increased function'
                    elif 'uncertain.svg' in row:
                        function = 'uncertain function'
                    else:
                        function = 'unknown'
                
                allele_functions[star_allele] = function
    
    return allele_functions

def function_to_numeric(function_text):
    """Convert function text to numeric value"""
    function_text = function_text.lower().strip()
    
    if 'normal function' in function_text:
        return 1.0
    elif 'decreased function' in function_text:
        return 0.5
    elif 'no function' in function_text:
        return 0.0
    elif 'increased function' in function_text:
        return 2.0
    else:  # uncertain function or unknown
        return 'NA'

def main():
    if len(sys.argv) != 2:
        print("Usage: python extract_gene_functions.py <GENE_NAME>", file=sys.stderr)
        sys.exit(1)
    
    gene_name = sys.argv[1]
    html_file = f"{gene_name}.html"
    
    # Extract allele functions
    allele_functions = extract_allele_functions(gene_name, html_file)
    
    # Sort alleles numerically
    if allele_functions:
        sorted_alleles = sorted(allele_functions.keys(), key=lambda x: int(x[1:]))
        
        # Output in tab-delimited format
        for allele in sorted_alleles:
            function_text = allele_functions[allele]
            numeric_value = function_to_numeric(function_text)
            print(f"{allele}\t{numeric_value}")
    else:
        print(f"No allele functions found for {gene_name}", file=sys.stderr)

if __name__ == "__main__":
    main()