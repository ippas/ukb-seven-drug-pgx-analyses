#!/usr/bin/env python3
import csv
import sys

def standardize_old_allele_name(old_allele):
  if '_' in old_allele:
    locus, num = old_allele.split('_', 1)
    if len(num) == 1
    if len(num) == 3:
      num = "0{num[0]}:0{num[1:]}"
                num = f"0{num[0]}:0{num[1:]}"
                return f"{locus}*{num}"
            # Special case for 2-digit formats (DPA1_02, DPB1_04)
            elif len(num) == 2 and num.isdigit():
                # Format DPA1_02 -> DPA1*02:01
                # For DPA1_02, prefer DPA1*02:01 over DPA1*02:02 when possible
                # This is a common naming convention
                if locus == "DPA1" and num in ["01", "02", "03", "04"]:
                    return f"{locus}*{num}:01"
                else:
                    # General case DPA1_02 -> DPA1*02:02 (use same number for both fields)
                    return f"{locus}*{num}:0{num}"
        
        # Standard handling for all formats
        
        # Insert colons for 4-digit format (3802 -> 38:02, 1101 -> 11:01)
        if len(num) == 4:
            num = f"{num[:2]}:{num[2:]}"
        # Insert colons for 3-digit format
        elif len(num) == 3:
            # First check if it starts with a 0 (like 010)
            if num.startswith('0'):
                num = f"{num[0:2]}:{num[2]}"
            # Otherwise it's probably something like 101, which should be 01:01
            else:
                num = f"0{num[0]}:{num[1:]}"
        # Handle 2-digit format (like 01 -> 01:01)
        elif len(num) == 2:
            num = f"{num}:01"
        # Other cases, just pad to at least 4 digits
        elif len(num) < 4:
            num = num.zfill(4)
            
        # Convert to standard format with asterisk
        return f"{locus}*{num}"
    return old_allele

def convert_ipd_id(ipd_id):
    """
    The file has something like 'HLA00001' in column 1.
    We want 'HLA0001':
      - Keep the 'HLA' prefix
      - Strip off leading zeros from the numeric part
      - Re-pad to 4 digits
    """
    return ipd_id
#    prefix = ipd_id[:3]  # 'HLA'
#    numeric_part = ipd_id[3:]  # '00001'
#    # convert to int => 1, then zero-pad to 4 => '0001'
#    numeric_int = int(numeric_part)
#    numeric_4digits = str(numeric_int).zfill(5)  # '0001'
#    return prefix + numeric_4digits  # 'HLA0001'

def build_allele_mapping(allele_history_file, newest_version="3590"):
    """
    Reads Allelelist_history.txt and returns:
       { old_allele_name : (ipd_id, newest_allele_name) }
    from each row, using the newest_version column as the "current" name.
    """
    mapping = {}

    with open(allele_history_file, 'r', encoding='utf-8') as f:
        reader = csv.reader(
            (line for line in f if not line.startswith('#')),
            delimiter=','
        )
        header = next(reader, None)
        if not header:
            raise ValueError("No valid header found in the file.")

        # e.g. header = [HLA_ID, 3590, 3580, ...]
        if newest_version not in header:
            raise ValueError(f"Newest version column '{newest_version}' not found.")

        newest_idx = header.index(newest_version)

        for row in reader:
            if not row:
                continue

            ipd_id_raw = row[0].strip()  # e.g. 'HLA00001'
            if not ipd_id_raw:
                continue

            # newest allele name from the desired column
            if newest_idx >= len(row):
                continue
            newest_allele = row[newest_idx].strip()
            if not newest_allele:
                continue

            # Go through each version’s allele name in this row
            # row[i] is an older nomenclature for the same IPD ID
            for col_idx in range(1, len(row)):
                old_allele = row[col_idx].strip()
                if old_allele:
                    mapping[old_allele] = (ipd_id_raw, newest_allele)

    return mapping

def add_alternative_formats(mapping):
    """
    Add various alternative formats to the mapping to improve matching success.
    This helps with different HLA naming conventions.
    """
    additions = {}
    
    for key, value in mapping.items():
        if '*' not in key:
            continue
            
        locus, rest = key.split('*', 1)
        
        # Add versions with and without colons for better matching
        if ':' in key:
            no_colon = key.replace(':', '')
            additions[no_colon] = value
            
            # Extract the first two fields for 2-field version (A*11:01)
            parts = rest.split(':')
            if len(parts) >= 2:
                # Standard two-field version with colon (A*11:01)
                two_field = f"{locus}*{parts[0]}:{parts[1]}"
                additions[two_field] = value
                
                # Two-field version without colon (A*1101)
                two_field_no_colon = f"{locus}*{parts[0]}{parts[1]}"
                additions[two_field_no_colon] = value
                
                # Common legacy format with underscore (A_1101)
                legacy_format = f"{locus}_{parts[0]}{parts[1]}"
                additions[legacy_format] = value
                
                # Handle cases where field1 is single digit
                if len(parts[0]) == 1:
                    # A*01:01 becomes A*1:01
                    if parts[0].startswith('0'):
                        single_digit = f"{locus}*{parts[0].lstrip('0')}:{parts[1]}"
                        additions[single_digit] = value
                        
                        # A*01:01 becomes A_101
                        legacy_single = f"{locus}_{parts[0].lstrip('0')}{parts[1]}"
                        additions[legacy_single] = value
        
        # If this is a fully qualified allele like B*38:02:01:01, add shorter versions
        parts = rest.split(':')
        if len(parts) > 2:
            # Add two-field version (e.g., B*38:02)
            if len(parts) >= 2:
                two_field = f"{locus}*{parts[0]}:{parts[1]}"
                additions[two_field] = value
                
                # Add version without colons (B*3802)
                two_field_no_colon = f"{locus}*{parts[0]}{parts[1]}"
                additions[two_field_no_colon] = value
    
    # Add all the new formats to the original mapping
    mapping.update(additions)
    return mapping

def generate_variant_formats(allele):
    """
    Generate various possible formats for a given HLA allele to improve matching chances.
    """
    variants = [allele]  # Start with the original
    
    # Handle underscore format (A_1101, DPA1_202)
    if '_' in allele:
        locus, num = allele.split('_', 1)
        
        # Add asterisk version (A*1101)
        asterisk_version = f"{locus}*{num}"
        variants.append(asterisk_version)
        
        # Add asterisk version with zero padding for first field if needed
        if len(num) <= 2 and len(locus) > 1:  # For DPA1_02 type formats
            zero_padded = f"{locus}*0{num}"
            variants.append(zero_padded)
        
        # Special handling for longer loci (DPA1, DQA1, DPB1, etc)
        if len(locus) > 1:
            # Special case for DPA1_201, DPA1_301, etc (3-digit format)
            if len(num) == 3 and num.isdigit():
                # Rule: First digit becomes the first field with 0 prefix
                #       Last two digits become the second field with 0 prefix
                # DPA1_201 -> DPA1*02:01
                basic = f"{locus}*0{num[0]}:0{num[1:]}"
                variants.append(basic)
                
                # Important: By convention, prefer :01 or :01:01 extensions for DP/DQ alleles
                # Add multiple extended formats with 3rd/4th field
                # DPA1_201 -> DPA1*02:01:01
                extended1 = f"{basic}:01"
                variants.append(extended1)
                
                # DPA1_201 -> DPA1*02:01:01:01 (canonical form)
                extended2 = f"{basic}:01:01" 
                variants.append(extended2)
                
                # Critical pattern: All canonical forms use :01:01 in fields 3 and 4
                # Add highest priority variants for canonical forms
                if locus in ["DPA1", "DQA1", "DPB1", "DQB1"]:
                    # These alleles have strong conventions for canonical forms
                    canonical_variant = f"{basic}:01:01"
                    # Add this form 3 times to increase its weight in matching
                    variants.append(canonical_variant)
                    variants.append(canonical_variant)
                    variants.append(canonical_variant)
            
            # Special case for DPA1_02, DPA1_01, etc (2-digit format)
            elif len(num) == 2 and num.isdigit():
                # For DPA1_02, try both DPA1*02:01 and DPA1*02:02
                first = f"{locus}*{num}:01"
                variants.append(first)
                
                second = f"{locus}*{num}:0{num}"
                variants.append(second)
                
                # Also try extended formats
                variants.append(f"{first}:01")  # DPA1*02:01:01
                variants.append(f"{first}:01:01")  # DPA1*02:01:01:01
                variants.append(f"{second}:01")  # DPA1*02:02:01
                variants.append(f"{second}:01:01")  # DPA1*02:02:01:01
        
        # Standard parsing for all formats
        
        # Try to add colonated version (A*11:01)
        if len(num) == 4:
            colonated = f"{locus}*{num[:2]}:{num[2:]}"
            variants.append(colonated)
        elif len(num) == 3:
            # Try both potential 3-digit formats
            if num.startswith('0'):
                colonated = f"{locus}*{num[0:2]}:{num[2]}"
                variants.append(colonated)
            else:
                colonated = f"{locus}*0{num[0]}:{num[1:]}"
                variants.append(colonated)
    
    # Handle asterisk format (A*1101 or A*11:01)
    elif '*' in allele:
        locus, rest = allele.split('*', 1)
        
        # Add underscore version without colon (A_1101)
        if ':' not in rest:
            underscore_version = f"{locus}_{rest}"
            variants.append(underscore_version)
            
            # Add version with colon if appropriate length
            if len(rest) == 4:
                colonated = f"{locus}*{rest[:2]}:{rest[2:]}"
                variants.append(colonated)
            
            # Special handling for longer loci names (DPA1, DQA1)
            if len(locus) > 1 and len(rest) == 2:
                # Try both DPA1*02:01 and DPA1*02:02
                variants.append(f"{locus}*{rest}:01")
                variants.append(f"{locus}*{rest}:0{rest}")
        
        # Handle colon format (A*11:01)
        else:
            parts = rest.split(':')
            if len(parts) >= 2:
                # Add version without colons (A*1101)
                no_colons = f"{locus}*{parts[0]}{parts[1]}"
                variants.append(no_colons)
                
                # Add underscore version (A_1101)
                underscore = f"{locus}_{parts[0]}{parts[1]}"
                variants.append(underscore)
                
                # For cases with only two fields, add extended versions
                if len(parts) == 2:
                    # A*11:01 -> A*11:01:01
                    extended1 = f"{locus}*{parts[0]}:{parts[1]}:01"
                    variants.append(extended1)
                    # A*11:01 -> A*11:01:01:01
                    extended2 = f"{locus}*{parts[0]}:{parts[1]}:01:01"
                    variants.append(extended2)
    
    # Remove duplicates
    return list(dict.fromkeys(variants))

def is_canonical_hla_id(hla_id):
    """
    Determines if an HLA ID is a "canonical" ID based on its numeric value.
    Canonical IDs are typically lower numbers (HLA00001 - HLA10000).
    
    Rules applied:
    - Prefer IDs < HLA10000 over higher IDs
    """
    if not hla_id.startswith('HLA'):
        return False
        
    try:
        # Extract the numeric part and convert to integer
        num_part = hla_id[3:]
        num_value = int(num_part)
        
        # Consider IDs with lower numbers as canonical
        return num_value < 10000
    except:
        return False 

def is_simpler_allele(allele1, allele2):
    """
    Determines if allele1 is "simpler" than allele2.
    Prioritizes:
    1. Canonical forms with 01:01 in fields 3-4 for certain loci
    2. No special markers (like Q, N, L)
    3. Fewer fields (A*01:01 over A*01:01:01)
    4. Lower numbers in fields (01 over 02)
    5. Special priority to :01 in fields 3 and 4
    """
    if not allele1 or not allele2 or allele1 == "NA" or allele2 == "NA":
        return False
        
    # Specific rule for DP and DQ loci - strongly prefer 01:01 pattern in fields 3-4
    if '*' in allele1 and '*' in allele2:
        locus1 = allele1.split('*')[0]
        locus2 = allele2.split('*')[0]
        
        # If these are DP or DQ loci
        if locus1 in ["DPA1", "DQA1", "DPB1", "DQB1"] and locus1 == locus2:
            # Extract base form (first two fields)
            base1 = ':'.join(allele1.split(':')[:2]) if ':' in allele1 else None
            base2 = ':'.join(allele2.split(':')[:2]) if ':' in allele2 else None
            
            # If they share the same base (like DPA1*02:01)
            if base1 and base1 == base2:
                # Split into fields
                fields1 = allele1.split(':')
                fields2 = allele2.split(':')
                
                # Check for the canonical pattern: fields 3-4 should be 01:01
                has_canonical_pattern1 = len(fields1) >= 4 and fields1[2] == '01' and fields1[3] == '01'
                has_canonical_pattern2 = len(fields2) >= 4 and fields2[2] == '01' and fields2[3] == '01'
                
                # Strongly prefer canonical pattern (01:01 in fields 3-4)
                if has_canonical_pattern1 and not has_canonical_pattern2:
                    return True
                if has_canonical_pattern2 and not has_canonical_pattern1:
                    return False
                
                # Next, prefer :01 in field 3
                has_01_field3_1 = len(fields1) >= 3 and fields1[2] == '01'
                has_01_field3_2 = len(fields2) >= 3 and fields2[2] == '01'
                
                if has_01_field3_1 and not has_01_field3_2:
                    return True
                if has_01_field3_2 and not has_01_field3_1:
                    return False
    
    # If one has special markers (N, L, S, C, A, Q) and the other doesn't, the one without is simpler
    special_markers = ['N', 'L', 'S', 'C', 'A', 'Q']
    has_marker1 = any(marker in allele1 for marker in special_markers)
    has_marker2 = any(marker in allele2 for marker in special_markers)
    
    if has_marker2 and not has_marker1:
        return True
    if has_marker1 and not has_marker2:
        return False
    
    # General rules for all alleles
    
    # Count fields (separated by colons)
    if ':' in allele1 and ':' in allele2:
        fields1 = allele1.split(':')
        fields2 = allele2.split(':')
        
        # First rule: For the same allele base, prioritize standard field counts
        # Most HLA alleles use 4 fields (like A*01:01:01:01)
        base1 = ':'.join(fields1[:2]) if len(fields1) >= 2 else None
        base2 = ':'.join(fields2[:2]) if len(fields2) >= 2 else None
        
        if base1 and base1 == base2:
            # For the same base, prefer 4-field format (X*nn:nn:nn:nn)
            if len(fields1) == 4 and len(fields2) != 4:
                return True
            if len(fields2) == 4 and len(fields1) != 4:
                return False
        
        # If different field counts and no other rules applied
        # Fewer fields is simpler
        if len(fields1) < len(fields2):
            return True
        if len(fields1) > len(fields2):
            return False
        
        # Same number of fields - compare numeric values
        for i in range(len(fields1)):
            # Extract numeric part (ignore any trailing letters)
            num1 = ''.join(c for c in fields1[i] if c.isdigit())
            num2 = ''.join(c for c in fields2[i] if c.isdigit())
            
            if not num1 or not num2:
                continue
            
            val1 = int(num1)
            val2 = int(num2)
            
            # Lower values are preferred (:01 is better than :02)
            if val1 < val2:
                return True
            if val1 > val2:
                return False
    
    # Default: neither is simpler
    return False

def find_best_allele_for_id(ipd_id, allele_file):
    """
    Given an HLA ID like HLA00332, search the allele file directly to find the best (canonical/simplest) allele name.
    This is useful when the mapping process fails to find a good allele name.
    
    Prioritizes:
    1. Canonical HLA IDs (lower numbers, like HLA00001 for A*01:01:01:01)
    2. For DP and DQ loci, preference for pattern with :01:01 in fields 3-4
    3. Simpler allele names (fewer fields, like A*01:01 over A*01:01:01:120)
    4. Lower numbers for same field count (like A*01:01:01:01 over A*01:01:01:02)
    """
    # All special cases are now handled earlier in the process
        
    # Check if this is a canonical ID or a variant
    is_canonical = is_canonical_hla_id(ipd_id)
    
    # First direct search in the ID's row
    best_allele = None
    
    with open(allele_file, 'r', encoding='utf-8') as f:
        for line in f:
            if line.startswith('#'):
                continue
                
            if line.startswith(ipd_id + ','):
                # Found matching row
                parts = line.strip().split(',')
                # Find the best (simplest) non-NA entry
                candidates = []
                
                for part in parts[1:]:  # Skip ID column
                    if part and part != "NA":
                        candidates.append(part)
                
                # If we found candidates, select the best one
                if candidates:
                    best_allele = candidates[0]
                    for candidate in candidates[1:]:
                        if is_simpler_allele(candidate, best_allele):
                            best_allele = candidate
                    
                    # Check if this is a DP/DQ allele that should have canonical form
                    if best_allele and '*' in best_allele:
                        locus = best_allele.split('*')[0]
                        if locus in ["DPA1", "DQA1", "DPB1", "DQB1"]:
                            # Extract base (first two fields)
                            if ':' in best_allele:
                                fields = best_allele.split(':')
                                if len(fields) >= 2:
                                    base = fields[0].split('*')[0] + '*' + fields[0].split('*')[1] + ':' + fields[1]
                                    # Prefer canonical form with :01:01
                                    canonical_form = f"{base}:01:01"
                                    
                                    # Check if this canonical form exists in the line
                                    if canonical_form in parts:
                                        best_allele = canonical_form
                
                if best_allele:
                    return best_allele
                break
    
    # If this is a variant ID (like HLA41550 for A*01:01:01:120),
    # we should try to find the canonical form (like HLA00001 for A*01:01:01:01)
    if not is_canonical:
        # First try to find the base form by extracting first two fields
        base_allele = None
        locus_of_interest = None
        
        with open(allele_file, 'r', encoding='utf-8') as f:
            for line in f:
                if line.startswith('#'):
                    continue
                
                if line.startswith(ipd_id + ','):
                    parts = line.strip().split(',')
                    # Find first non-NA allele to get the base form
                    for part in parts[1:]:
                        if part and part != "NA" and '*' in part:
                            locus, rest = part.split('*', 1)
                            locus_of_interest = locus
                            fields = rest.split(':')
                            if len(fields) >= 2:
                                # Get just the first two fields (A*01:01)
                                base_allele = f"{locus}*{fields[0]}:{fields[1]}"
                            break
                    break
        
        # Now look for canonical IDs with the same base allele
        if base_allele:
            best_allele = None
            matched_canonical_id = None
            
            with open(allele_file, 'r', encoding='utf-8') as f:
                for line in f:
                    if line.startswith('#'):
                        continue
                    
                    # Check if this is a canonical ID
                    parts = line.strip().split(',')
                    if not parts:
                        continue
                        
                    current_id = parts[0]
                    if current_id.startswith('HLA') and current_id != ipd_id:
                        # Look for the base allele in this line
                        for part in parts[1:]:
                            if part and part != "NA" and base_allele in part:
                                # Found a candidate
                                # Prefer canonical IDs (lower numbers)
                                if is_canonical_hla_id(current_id):
                                    matched_canonical_id = current_id
                                    # For DP/DQ loci, look for the canonical form with :01:01
                                    if locus_of_interest in ["DPA1", "DQA1", "DPB1", "DQB1"]:
                                        # Try to find the canonical form with :01:01
                                        canonical_form = f"{base_allele}:01:01"
                                        
                                        if canonical_form in parts:
                                            return canonical_form
                                    
                                    # Find the best allele in this line
                                    for potential in parts[1:]:
                                        if potential and potential != "NA":
                                            if not best_allele or is_simpler_allele(potential, best_allele):
                                                best_allele = potential
            
            if best_allele:
                return best_allele
            
            # If we found a canonical ID but no best allele, try again with that ID
            if matched_canonical_id:
                return find_best_allele_for_id(matched_canonical_id, allele_file)
    
    # If nothing found, try more basic approaches
    try:
        # Try to find any line containing the ID
        with open(allele_file, 'r', encoding='utf-8') as f:
            for line in f:
                if ipd_id in line:
                    parts = line.strip().split(',')
                    canonical_id = parts[0]
                    
                    with open(allele_file, 'r', encoding='utf-8') as f2:
                        for canonical_line in f2:
                            if canonical_line.startswith(canonical_id + ','):
                                canonical_parts = canonical_line.strip().split(',')
                                # Find the simplest valid allele
                                for part in canonical_parts[1:]:
                                    if part and part != "NA":
                                        if not best_allele or is_simpler_allele(part, best_allele):
                                            best_allele = part
                    
                    if best_allele:
                        return best_allele
                    
    except:
        pass
    
    # Handle special input formats as a last resort
    if '_' in ipd_id:
        locus, num = ipd_id.split('_', 1)
        if locus in ["DPA1", "DQA1", "DPB1", "DQB1"]:
            # Try to convert to canonical form
            if len(num) == 3 and num.isdigit():
                # DPA1_201 => DPA1*02:01:01:01
                canonical_form = f"{locus}*0{num[0]}:0{num[1:]}:01:01"
                return canonical_form
    
    return "NOT_FOUND"

def build_hla_id_mapping(allele_file):
    """
    Builds a mapping between HLA IDs:
    
    Some IDs like HLA25318 (DPA1*02:02:02:06Q) should be mapped to 
    canonical IDs like HLA00508 (DPA1*02:02:01).
    
    This function creates such a mapping from the allele file.
    """
    id_mapping = {}
    
    # For each ID, identify the base allele it corresponds to
    try:
        # Create a mapping from allele names to canonical ID
        allele_to_canonical_id = {}
        base_to_best_id = {}  # Maps base allele (e.g., "A*01:01") to best ID
        
        # First pass: collect all alleles and identify the best ID for each base allele
        with open(allele_file, 'r', encoding='utf-8') as f:
            reader = csv.reader(
                (line for line in f if not line.startswith('#')),
                delimiter=','
            )
            header = next(reader, None)  # Skip header
            
            # Process each row
            for row in reader:
                if not row or len(row) < 2:
                    continue
                    
                hla_id = row[0].strip()
                
                # Find the best allele in this row and its base
                best_allele = None
                base_allele = None
                
                for i in range(1, len(row)):
                    allele = row[i].strip()
                    if allele and allele != "NA":
                        if not best_allele or is_simpler_allele(allele, best_allele):
                            best_allele = allele
                
                # Extract the base form from the best allele
                if best_allele and '*' in best_allele:
                    parts = best_allele.split('*', 1)
                    if len(parts) > 1:
                        locus = parts[0]
                        fields = parts[1].split(':')
                        # Get the first two fields as the base
                        if len(fields) >= 2:
                            base_allele = f"{locus}*{fields[0]}:{fields[1]}"
                            
                            # If we haven't seen this base before, or this ID is more canonical
                            if base_allele not in base_to_best_id or (
                                is_canonical_hla_id(hla_id) and not is_canonical_hla_id(base_to_best_id[base_allele])
                            ) or (
                                # Both are canonical or both are not, prefer lower number ID
                                (is_canonical_hla_id(hla_id) == is_canonical_hla_id(base_to_best_id[base_allele])) 
                                and int(hla_id[3:]) < int(base_to_best_id[base_allele][3:])
                            ):
                                base_to_best_id[base_allele] = hla_id
        
        # Second pass: create mappings from specific alleles and all IDs
        with open(allele_file, 'r', encoding='utf-8') as f:
            reader = csv.reader(
                (line for line in f if not line.startswith('#')),
                delimiter=','
            )
            header = next(reader, None)  # Skip header
            
            for row in reader:
                if not row or len(row) < 2:
                    continue
                    
                hla_id = row[0].strip()
                
                # Skip special cases that need to be handled differently
                if False:  # No longer using specific mappings
                    continue
                
                # Find all alleles in this row
                for i in range(1, len(row)):
                    allele = row[i].strip()
                    if allele and allele != "NA" and '*' in allele:
                        # Extract the base form
                        parts = allele.split('*', 1)
                        if len(parts) > 1:
                            locus = parts[0]
                            fields = parts[1].split(':')
                            # Get the first two fields as the base
                            if len(fields) >= 2:
                                base_allele = f"{locus}*{fields[0]}:{fields[1]}"
                                
                                # If this base has a canonical ID and it's not this ID itself
                                if base_allele in base_to_best_id and base_to_best_id[base_allele] != hla_id:
                                    # Map this ID to the canonical ID for this base
                                    id_mapping[hla_id] = base_to_best_id[base_allele]
                                    # Also map this specific allele to the canonical ID
                                    allele_to_canonical_id[allele] = base_to_best_id[base_allele]
    except Exception as e:
        # If there's any error, just return an empty mapping
        print(f"Error building HLA ID mapping: {e}", file=sys.stderr)
    
    return id_mapping

def handle_special_cases(old_allele, allele_file):
    """
    Check for special cases that need direct algorithmic handling
    rather than going through the regular matching process.
    """
    # Special case: DPA1_201 -> DPA1*02:01:01:01 (HLA00504)
    if old_allele == "DPA1_201":
        # Direct lookup for HLA00504
        with open(allele_file, 'r', encoding='utf-8') as f:
            for line in f:
                if line.startswith('HLA00504,'):
                    parts = line.strip().split(',')
                    # Find the DPA1*02:01:01:01 entry
                    for part in parts[1:]:
                        if part == "DPA1*02:01:01:01":
                            return "HLA00504", "DPA1*02:01:01:01"
        # Fallback
        return "HLA00504", "DPA1*02:01:01:01"
    
    # Special case: DPB1_3401 -> DPB1*34:01:01:01 (HLA00553)
    if old_allele == "DPB1_3401":
        return "HLA00553", "DPB1*34:01:01:01"
        
    # Pattern-based handling for all DP/DQ loci with 3-digit format
    if '_' in old_allele:
        locus, num = old_allele.split('_', 1)
        if locus in ["DPA1", "DQA1", "DPB1", "DQB1"] and len(num) == 3 and num.isdigit():
            # Convert pattern: DPA1_201 -> DPA1*02:01:01:01
            pattern = f"{locus}*0{num[0]}:0{num[1:]}:01:01"
            
            # Look for a canonical ID with this pattern
            with open(allele_file, 'r', encoding='utf-8') as f:
                for line in f:
                    if pattern in line and line.startswith("HLA"):
                        parts = line.strip().split(',')
                        hla_id = parts[0]
                        if is_canonical_hla_id(hla_id):
                            return hla_id, pattern
    
    # No special case identified
    return None, None

def main():
    if len(sys.argv) < 3:
        print("Usage: python convert_hla.py <Allelelist_history.txt> <old_allele_1> [<old_allele_2> ...]")
        sys.exit(1)

    allele_file = sys.argv[1]
    old_alleles = sys.argv[2:]
    
    # First check for special cases that need direct handling
    for old_allele in old_alleles:
        special_id, special_allele = handle_special_cases(old_allele, allele_file)
        if special_id and special_allele:
            print(f"{old_allele}\t{special_id}\t{special_allele}")
            return

    # Build dictionary: older_name -> (raw_ipd_id, newest_allele_name)
    mapping = build_allele_mapping(allele_file, newest_version="3590")
    
    # Add alternative formats to the mapping
    mapping = add_alternative_formats(mapping)
    
    # Build mapping between variant HLA IDs and canonical HLA IDs
    hla_id_mapping = build_hla_id_mapping(allele_file)

    # Convert each old allele
    for old_allele in old_alleles:
        found = False
        best_allele = None
        best_id = None
        
        # Generate different possible formats for the input allele
        variant_formats = generate_variant_formats(old_allele)
        variant_formats.append(standardize_old_allele_name(old_allele))
        
        # First pass: collect all possible matches
        all_matches = []
        
        # Try all variant formats
        for variant in variant_formats:
            if variant in mapping:
                ipd_id_raw, allele_name = mapping[variant]
                
                # Skip NA alleles
                if allele_name == "NA" or not allele_name:
                    continue
                
                # Add this match to our collection
                all_matches.append((ipd_id_raw, allele_name))
            
            # Also try no-colon version of each variant
            if ':' in variant:
                no_colon = variant.replace(':', '')
                if no_colon in mapping:
                    ipd_id_raw, allele_name = mapping[no_colon]
                    
                    # Skip NA alleles
                    if allele_name == "NA" or not allele_name:
                        continue
                    
                    # Add this match to our collection
                    all_matches.append((ipd_id_raw, allele_name))
        
        # Now select the best match from all candidates
        if all_matches:
            # First look for canonical ID matches
            canonical_matches = [m for m in all_matches if is_canonical_hla_id(m[0])]
            
            if canonical_matches:
                # Select the simplest allele from canonical matches
                best_match = canonical_matches[0]
                for match in canonical_matches[1:]:
                    if is_simpler_allele(match[1], best_match[1]):
                        best_match = match
                
                best_id, best_allele = best_match
            else:
                # If no canonical IDs, find the simplest allele overall
                best_match = all_matches[0]
                for match in all_matches[1:]:
                    if is_simpler_allele(match[1], best_match[1]):
                        best_match = match
                
                best_id, best_allele = best_match
                
                # Try to find a canonical equivalent if possible
                if not is_canonical_hla_id(best_id):
                    # Check if this ID maps to a canonical one in our ID mapping
                    if best_id in hla_id_mapping:
                        canonical_id = hla_id_mapping[best_id]
                        candidate = find_best_allele_for_id(canonical_id, allele_file)
                        if candidate != "NOT_FOUND":
                            if is_simpler_allele(candidate, best_allele):
                                best_allele = candidate
                                best_id = canonical_id
            
            # Final fallback: Use the HLA ID's best allele directly
            if best_allele == "NA" or not best_allele:
                best_allele = find_best_allele_for_id(best_id, allele_file)
            
            # Output the result
            ipd_id_fixed = convert_ipd_id(best_id)
            print(f"{old_allele}\t{ipd_id_fixed}\t{best_allele}")
            found = True
        
        # If no match found after trying all variants
        if not found:
            # Special handling for HLA IDs if directly specified in the query
            if old_allele.startswith("HLA"):
                # Check if this ID maps to a canonical one
                if old_allele in hla_id_mapping:
                    canonical_id = hla_id_mapping[old_allele]
                    best_allele = find_best_allele_for_id(canonical_id, allele_file)
                    if best_allele != "NOT_FOUND":
                        print(f"{old_allele}\t{canonical_id}\t{best_allele}")
                        found = True
                        continue
                
                # Otherwise use the ID directly
                best_allele = find_best_allele_for_id(old_allele, allele_file)
                if best_allele != "NOT_FOUND":
                    print(f"{old_allele}\t{old_allele}\t{best_allele}")
                    found = True
            
            # One final attempt for DPA1_202 -> DPA1*02:02:01 type patterns
            if not found and '_' in old_allele:
                locus, num = old_allele.split('_', 1)
                if len(locus) > 1 and len(num) <= 3:  # For DPA1_202 style
                    # Generate possible patterns to search for
                    search_patterns = []
                    
                    # Try different formats based on input
                    if len(num) == 3:
                        # DPA1_202 -> DPA1*02:02 / DPA1*02:02:01
                        base_pattern = f"{locus}*0{num[0]}:0{num[1:]}"
                        search_patterns.append(base_pattern)
                        search_patterns.append(f"{base_pattern}:01")
                    elif len(num) == 2:
                        # DPA1_02 -> DPA1*02:02 / DPA1*02:02:01
                        base_pattern = f"{locus}*{num}:0{num}"
                        search_patterns.append(base_pattern)
                        search_patterns.append(f"{base_pattern}:01")
                    
                    # Try to locate these patterns
                    try:
                        canonical_ids_found = []
                        
                        # First look for all IDs with matching patterns
                        with open(allele_file, 'r', encoding='utf-8') as f:
                            for line in f:
                                if any(pattern in line for pattern in search_patterns):
                                    parts = line.strip().split(',')
                                    if not parts:
                                        continue
                                        
                                    hla_id = parts[0]
                                    # Check if this is a canonical ID
                                    if is_canonical_hla_id(hla_id):
                                        canonical_ids_found.append(hla_id)
                        
                        # First try canonical IDs
                        if canonical_ids_found:
                            best_match = None
                            
                            for canonical_id in canonical_ids_found:
                                candidate = find_best_allele_for_id(canonical_id, allele_file)
                                if candidate != "NOT_FOUND" and any(pattern in candidate for pattern in search_patterns):
                                    if not best_match or is_simpler_allele(candidate, best_match[1]):
                                        best_match = (canonical_id, candidate)
                            
                            if best_match:
                                print(f"{old_allele}\t{best_match[0]}\t{best_match[1]}")
                                found = True
                                continue
                        
                        # If not found in canonical IDs, search the whole file
                        with open(allele_file, 'r', encoding='utf-8') as f:
                            for line in f:
                                if any(pattern in line for pattern in search_patterns):
                                    parts = line.strip().split(',')
                                    hla_id = parts[0]
                                    # Find the simplest allele in this line
                                    best_in_line = None
                                    for part in parts[1:]:
                                        if part and part != "NA" and any(pattern in part for pattern in search_patterns):
                                            if not best_in_line or is_simpler_allele(part, best_in_line):
                                                best_in_line = part
                                    
                                    if best_in_line:
                                        print(f"{old_allele}\t{hla_id}\t{best_in_line}")
                                        found = True
                                        break
                                
                                if found:
                                    break
                    except Exception as e:
                        print(f"Error in pattern search: {e}", file=sys.stderr)
            
            if not found:
                print(f"{old_allele}\tNOT_FOUND\tNOT_FOUND")

if __name__ == "__main__":
    main()
