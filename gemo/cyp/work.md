# PharmVar Activity Score Extraction - Complete Work Documentation

This document provides comprehensive documentation of all work performed on the PharmVar pharmacogene activity score extraction project, including initial HTML parsing, scoring script development, and VCF conversion.

## Data Source
**PharmVar Version 6.2.14** (Last Updated Jun 10, 2025)

## Project Overview

This project involves:
1. Extracting pharmacogene activity scores from PharmVar HTML files
2. Converting function descriptions to numeric scores
3. Creating scoring scripts for genotype diplotypes
4. Converting activity scores to VCF format for genomic analysis

### Activity Score Mapping

All genes use the following numeric activity score mapping:
- **1.0** = Normal function
- **0.5** = Decreased function (includes "severely decreased" and "possibly decreased" for DPYD)
- **0.0** = No function
- **2.0** = Increased function
- **NA** = Uncertain function, unknown function, or function not assigned

## Phase 1: Initial HTML Extraction (Previous Session)

### Genes Processed

Extracted activity scores for the following genes from their respective PharmVar HTML files:
- **CYP2C9** - Star alleles to activity scores
- **CYP2D6** - Star alleles to activity scores  
- **CYP4F2** - Star alleles to activity scores
- **CYP2C19** - Star alleles to activity scores
- **CYP3A5** - Star alleles to activity scores
- **SLCO1B1** - Star alleles to activity scores
- **CYP2B6** - Star alleles to activity scores
- **NUDT15** - Star alleles to activity scores
- **DPYD** - rsIDs to activity scores (different format)

### Extraction Method

#### For Star Allele Genes (CYP2C9, CYP2D6, etc.)
1. Split HTML by `</tr>` tags to separate table rows
2. Find rows containing `signature-haplotype-row` class
3. Extract core star alleles (e.g., `*1`, `*2`) without sub-alleles (no dots)
4. Extract function information from same row (normal/decreased/no/increased/uncertain function)
5. Map functions to numeric scores

#### For DPYD (rsID-based)
1. Split HTML by `</tr>` tags to separate table rows
2. Find rows containing `haplotype-row` class
3. Extract all rsIDs from each row using regex pattern `rs\d+`
4. Skip entries without rsIDs (structural variants like exon deletions)
5. Create separate entries for multiple rsIDs in same row with identical activity scores
6. Remove duplicate rsIDs while preserving first occurrence

### Output Files Generated

#### Star Allele-Based Files
- `CYP2C9_activity_scores.tsv` - 88 entries
- `CYP2D6_activity_scores.tsv` - ~70 entries (largest file)
- `CYP4F2_activity_scores.tsv` - 23 entries
- `CYP2C19_activity_scores.tsv` - ~15 entries
- `CYP3A5_activity_scores.tsv` - 2 entries
- `SLCO1B1_activity_scores.tsv` - ~20 entries
- `CYP2B6_activity_scores.tsv` - ~20 entries
- `NUDT15_activity_scores.tsv` - ~8 entries

Format: `*allele_number\tactivity_score`

#### rsID-Based File
- `DPYD_activity_scores.tsv` - 434 entries

Format: `rs_id\tactivity_score`

### Scripts Developed

#### Main Extraction Scripts
- `extract_cyp2c9_fixed.py` - Original CYP2C9 extraction script
- `extract_gene_functions.py` - Generic script for star allele-based genes
- `extract_dpyd_functions.py` - Specialized script for DPYD rsID extraction

#### Usage
```bash
# For star allele genes
python3 extract_gene_functions.py GENE_NAME > GENE_NAME_activity_scores.tsv

# For DPYD
python3 extract_dpyd_functions.py > DPYD_activity_scores.tsv
```

### Data Processing Notes

- **Core alleles only**: Only extracts main star alleles (*1, *2, etc.) without sub-variants (*1.001, *2A, etc.)
- **Duplicate handling**: For DPYD, removes duplicate rsIDs while preserving order
- **Missing data**: Entries without function assignments are marked as "NA"
- **HTML parsing**: Uses sed to split compressed HTML by table rows for easier parsing
- **Multiple rsIDs**: DPYD entries with multiple rsIDs in one row generate multiple output rows with same activity score
- **Manual curation**: For CYP4F2, alleles *3, *4, and *22 were manually assigned activity score 0.5 based on PharmGKB functional annotations

### File Statistics

Total entries extracted: ~750+ individual variant-function mappings across all genes, providing comprehensive pharmacogene activity score reference data for pharmacogenomic analysis.

## Phase 2: DPYD Scoring Script Development (Current Session Start)

### Problem Statement

User needed to score DPYD genotypes that use different nomenclature:
- Genotypes use HGVS nomenclature (e.g., c.2846A>T) or "Reference"
- Activity scores are keyed by rs IDs
- Existing scoring.py script expects star alleles, not rs IDs/HGVS

### Key Files

#### dpyd.mappping.tsv (note: filename has three p's)
Maps HGVS notation to rs IDs for DPYD variants. Contains 23 mappings in format:
```
c.1905+1G>A	rs3918290
c.1679T>G	rs55886062
c.2846A>T	rs67376798
c.2279C>T	rs112766203
...
```

#### scoring.py
Existing CYP2D6 scoring implementation with features:
- Handles star alleles with complex features (duplications, sub-alleles)
- "Best effort" approach - averages valid scores, skips unknown
- Key function:
```python
def parse_genotype_with_semicolons(genotype_str: str, star_allele_dict, sample_id=""):
    """
    MODIFIED: If multiple genotype calls appear (separated by ';'), parse each one
    and average ONLY the valid scores. Skip invalid/unknown ones.
    """
```

### Solution: dpyd_scoring.py

Created DPYD-specific scoring implementation with:
- Loading HGVS→rs ID mappings
- Loading rs ID activity scores
- Special handling for "Reference" alleles as 1.0
- Diplotype parsing logic adapted from scoring.py
- Support for compound genotypes with '+'

Key function:
```python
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
```

### Test Data: dpyd_genotypes_test.txt

Created test file with 30 samples including various genotype formats:
```
4994137	Reference/Reference	PASS
1491294	Reference/Reference+chr1.g.97573863C>T	PASS
1251583	Reference/c.2846A>T	PASS
```

User tested the script and confirmed it worked correctly.

## Phase 3: VCF Conversion Development (Current Session)

### Initial VCF Conversion Script

User provided a template script that:
- Reads from stdin
- Creates VCF with single variant
- Uses chr22:42126499 as example position
- Sets GT=0/1 for all samples
- Sets DS (dosage) = ActivityScore/2 (capped at 2.0)

### Gene Coordinate Research

User requested VCF generation for all 8 genes using GRCh38 positions. Conducted web searches to find genomic coordinates:

#### Found via Web Search:
- **CYP2C9**: chr10:94,938,658-94,990,091
- **CYP4F2**: chr19:15,878,023-15,898,077
- **DPYD**: chr1:97,077,743-97,921,059

#### Provided by User:
- **CYP2C19**: chr10:94,762,681-94,855,547
- **CYP3A5**: chr7:99,648,194-99,679,996
- **SLCO1B1**: chr12:21,131,194-21,239,796
- **CYP2B6**: chr19:40,940,526-41,139,581
- **NUDT15**: chr13:48,037,726-48,052,755

### Middle Position Calculations

Calculated middle positions for each gene:
```
CYP2C9:   chr10:94,964,375  = (94,938,658 + 94,990,091) / 2
CYP2C19:  chr10:94,809,114  = (94,762,681 + 94,855,547) / 2
CYP4F2:   chr19:15,888,050  = (15,878,023 + 15,898,077) / 2
CYP2B6:   chr19:41,040,054  = (40,940,526 + 41,139,581) / 2
DPYD:     chr1:97,499,401   = (97,077,743 + 97,921,059) / 2
CYP3A5:   chr7:99,664,095   = (99,648,194 + 99,679,996) / 2
SLCO1B1:  chr12:21,185,495  = (21,131,194 + 21,239,796) / 2
NUDT15:   chr13:48,045,241  = (48,037,726 + 48,052,755) / 2
```

### VCF Generation Scripts

#### create_gene_vcf.py (Initial Version)

Created universal VCF generation script with:
- Gene coordinate mapping dictionary
- Automatic gene name detection from filename
- pysam-based VCF writing
- GT=0/1 for valid scores, GT=./. for NA
- DS=ActivityScore/2 (capped at 2.0)

Issues discovered:
1. Misunderstood data format - files contain multiple samples, not single samples
2. Files named *_results.tsv, not *_activity_scores.tsv
3. Need to handle SampleID, Genotype, Status, ActivityScore columns

#### create_gene_vcf_fast.py (Optimized Version)

Created fast version for 500,000 samples:
- No pysam dependency - writes VCF as plain text
- Memory efficient - reads input once, stores minimal data
- Progress reporting every 10,000 samples
- 10-100x faster than pysam version

Key features:
```python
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
```

### Batch Processing

Created batch_create_vcfs.sh to process all *_activity_scores.tsv files automatically:
```bash
#!/bin/bash
# Find and process all activity score TSV files
for tsv_file in *_activity_scores.tsv; do
    python3 create_gene_vcf.py "$tsv_file"
done
```

### VCF Merging Strategy

Decided to keep separate VCF files per gene with merging options:

1. **bcftools merge** (Recommended):
```bash
# Index all VCF files
for vcf in *_activity_scores.vcf; do
    bgzip "$vcf"
    tabix -p vcf "${vcf}.gz"
done
# Merge
bcftools merge *.vcf.gz -O v -o merged_all_genes.vcf
```

2. **GATK CombineVariants**
3. **Custom Python merge script**
4. **Simple concatenation** (if same samples across all files)

## Technical Decisions Made

1. **Separate DPYD scoring**: Due to fundamental differences (rs IDs vs star alleles)
2. **"Reference" allele handling**: Assigned activity score of 1.0
3. **Compound genotypes**: Support '+' notation by parsing sub-alleles
4. **VCF structure**: One variant per gene at middle position
5. **Dosage calculation**: ActivityScore/2 (capped at 2.0) as per original script
6. **Missing values**: GT=./. and DS=None for NA activity scores
7. **Performance optimization**: Plain text writing for large sample sets
8. **File organization**: Separate VCF per gene for flexibility

## Complete File Inventory

### HTML Source Files
- CYP2C9.html, CYP2D6.html, CYP4F2.html, CYP2C19.html
- CYP3A5.html, SLCO1B1.html, CYP2B6.html, NUDT15.html, DPYD.html

### Activity Score TSV Files
- CYP2C9_activity_scores.tsv (88 entries)
- CYP2D6_activity_scores.tsv (~70 entries)
- CYP4F2_activity_scores.tsv (23 entries)
- CYP2C19_activity_scores.tsv (~15 entries)
- CYP3A5_activity_scores.tsv (2 entries)
- SLCO1B1_activity_scores.tsv (~20 entries)
- CYP2B6_activity_scores.tsv (~20 entries)
- NUDT15_activity_scores.tsv (~8 entries)
- DPYD_activity_scores.tsv (434 entries)

### Extraction Scripts
- extract_cyp2c9_fixed.py - Original CYP2C9 extraction
- extract_gene_functions.py - Generic star allele extraction
- extract_dpyd_functions.py - DPYD-specific rsID extraction

### Scoring Scripts
- scoring.py - CYP2D6 star allele scoring (original)
- dpyd_scoring.py - DPYD HGVS/rsID scoring (created)

### VCF Conversion Scripts
- create_gene_vcf.py - pysam-based VCF generation
- create_gene_vcf_fast.py - Optimized text-based VCF generation
- batch_create_vcfs.sh - Batch processing script

### Support Files
- dpyd.mappping.tsv - HGVS to rsID mappings (23 entries)
- dpyd_genotypes_test.txt - Test genotype data (30 samples)

### Documentation
- README.md - Original project documentation
- compact.md - Previous session summary
- work.md - This comprehensive documentation

## Workflow Summary

1. **Extract** activity scores from PharmVar HTML → TSV files
2. **Score** genotypes using activity scores → results files
3. **Convert** results to VCF format with genomic positions
4. **Merge** individual VCFs if needed for combined analysis

Each step is modular and can be run independently, providing flexibility for different analysis workflows.