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

def round_to_nearest_half(value):
    """
    Round a numeric value to the nearest 0.5.
    Examples: 0.33 -> 0.5, 0.75 -> 1.0, 1.25 -> 1.0, 1.8 -> 2.0
    """
    return round(value * 2) / 2

def load_activity_scores(activity_file):
    """
    Reads a star-allele activity table from a CSV/TSV file.
    Returns a dict: { star_allele (str): float(activity_score) }.
    Example line:
      *1,1
      *2,1
      *4,0
    """
    activity_dict = {}
    with open(activity_file, 'r', encoding='utf-8') as f:
        header = True
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue

            # If there's a known header, skip it
            if header and ('StarAllele' in line or 'ActivityScore' in line):
                header = False
                continue
            header = False

            # Split on comma or tab
            parts = line.replace(',', '\t').split('\t')
            if len(parts) < 2:
                continue

            star = parts[0].strip()
            try:
                score = float(parts[1].strip())
            except ValueError:
                score = 1.0  # or skip

            activity_dict[star] = score

    return activity_dict

def canonicalize_star_allele(star: str) -> str:
    """
    Remove any sub-allele extensions (e.g. .001, .002)
    so '*4.002' becomes '*4'.
    """
    star = star.strip()
    if '.' in star:
        # e.g. '*4.002' -> '*4'
        main_part, _ = star.split('.', 1)
        return main_part
    return star

def get_star_allele_activity(star: str, star_allele_dict, sample_id=""):
    """
    Returns the activity score for a single star allele (no '+' or 'x').
    If unknown, returns None.
    """
    star = star.strip()
    
    # Skip genomic coordinate notation (e.g., chr10.g.94781859G>A)
    if star.startswith('chr') and '.g.' in star:
        return None

    star = canonicalize_star_allele(star)

    # If it's in the dictionary, return that
    if star in star_allele_dict:
        return star_allele_dict[star]
    else:
        # Not recognized => unknown
        print(f"WARNING: Unknown star allele '{star}' in sample '{sample_id}'. Using NA.", file=sys.stderr)
        return None

def parse_allele(allele_str: str, star_allele_dict, sample_id=""):
    """
    Parses a single allele string that might include '+' sub-alleles or 'xN'.
    Example: '*1+*68', '*2x2', '*4.002+*68x2'.
    Returns float or None if unknown encountered.
    """
    allele_str = allele_str.strip()
    if not allele_str:
        return 0.0

    # Handle 'xN' multiplier
    multiplier = 1.0
    base_part = allele_str
    if 'x' in allele_str:
        parts = allele_str.rsplit('x', 1)
        base_part = parts[0]
        try:
            multiplier = float(parts[1])
        except ValueError:
            multiplier = 1.0

    # Split on '+'
    sub_alleles = base_part.split('+')
    scores = []
    for sa in sub_alleles:
        sa = sa.strip()
        score = get_star_allele_activity(sa, star_allele_dict, sample_id=sample_id)
        if score is None:
            # Unknown allele => entire genotype becomes NA
            return None
        scores.append(score)

    # Take the minimum score among all sub-alleles
    if scores:
        base_score = min(scores)
    else:
        return None

    return base_score * multiplier

def parse_diplotype(diplotype_str: str, star_allele_dict, sample_id=""):
    """
    Parse a single diplotype (e.g. '*1/*4+*68').
    If unknown => None.
    """
    diplotype_str = diplotype_str.strip()
    if '/' not in diplotype_str:
        # Single allele or 'None'
        return parse_allele(diplotype_str, star_allele_dict, sample_id=sample_id)

    left, right = diplotype_str.split('/', 1)
    score_left = parse_allele(left, star_allele_dict, sample_id=sample_id)
    score_right = parse_allele(right, star_allele_dict, sample_id=sample_id)

    if score_left is None or score_right is None:
        return None
    return score_left + score_right

def parse_genotype_with_semicolons(genotype_str: str, star_allele_dict, sample_id=""):
    """
    If multiple genotype calls appear (separated by ';'), parse each one
    and average the scores from valid diplotypes. Skip diplotypes with unknown alleles.
    Return NA only if no valid diplotypes remain.
    """
    genotype_str = genotype_str.strip()
    if not genotype_str:
        return None

    possible_calls = genotype_str.split(';')
    scores = []
    for call_str in possible_calls:
        call_str = call_str.strip().lower()
        if call_str in ['none', 'no_call']:
            # if explicitly "none" or "no_call", treat as unknown => None
            return None

    # -- Real parse loop with case-sensitivity restored
    possible_calls = genotype_str.split(';')
    for g in possible_calls:
        g = g.strip()
        # Parse diplotype
        score = parse_diplotype(g, star_allele_dict, sample_id=sample_id)
        if score is not None:
            # Only add valid scores, skip NA diplotypes
            scores.append(score)

    if len(scores) == 0:
        return None
    return sum(scores) / len(scores)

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
                rounded_score = round_to_nearest_half(final_score)
                score_str = f"{rounded_score:.2f}"

            print(f"{sample_id}\t{genotype_str}\t{status}\t{score_str}")

if __name__ == "__main__":
    main()
