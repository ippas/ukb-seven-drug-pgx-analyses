#!/usr/bin/env python3
import re
import subprocess
import sys

def extract_dpyd_functions():
    """Extract rs IDs and activity scores from DPYD.html"""
    
    # Split HTML by table rows
    cmd = "cat DPYD.html | sed 's|</tr>|</tr>\\n|g'"
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    rows = result.stdout.split('\n')
    
    rs_functions = []
    
    # Process each row
    for row in rows:
        if 'haplotype-row' in row:
            # Extract function information first
            function = None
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
            elif 'severely decreased' in row:
                function = 'severely decreased'
            elif 'possibly decreased' in row:
                function = 'possibly decreased'
            elif 'function not assigned' in row:
                function = 'function not assigned'
            elif 'unknown function' in row:
                function = 'unknown function'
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
                elif 'icon-not-available-function' in row:
                    function = 'function not assigned'
                else:
                    function = 'unknown'
            
            # Extract all rs IDs from the row
            rs_matches = re.findall(r'rs\d+', row)
            
            # If we found rs IDs and a function, add them
            if rs_matches and function:
                for rs_id in rs_matches:
                    rs_functions.append((rs_id, function))
    
    return rs_functions

def function_to_numeric(function_text):
    """Convert function text to numeric value"""
    function_text = function_text.lower().strip()
    
    if 'normal function' in function_text:
        return 1.0
    elif 'decreased function' in function_text or 'severely decreased' in function_text or 'possibly decreased' in function_text:
        return 0.5
    elif 'no function' in function_text:
        return 0.0
    elif 'increased function' in function_text:
        return 2.0
    else:  # uncertain function, unknown function, function not assigned
        return 'NA'

def main():
    # Extract rs IDs and functions
    rs_functions = extract_dpyd_functions()
    
    # Remove duplicates while preserving order
    seen = set()
    unique_rs_functions = []
    for rs_id, function in rs_functions:
        if rs_id not in seen:
            unique_rs_functions.append((rs_id, function))
            seen.add(rs_id)
    
    # Output in tab-delimited format
    for rs_id, function_text in unique_rs_functions:
        numeric_value = function_to_numeric(function_text)
        print(f"{rs_id}\t{numeric_value}")

if __name__ == "__main__":
    main()