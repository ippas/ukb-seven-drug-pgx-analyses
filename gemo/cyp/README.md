# Pharmacogene Activity Score Extraction and VCF Conversion Pipeline

This pipeline processes pharmacogene star allele data from PharmVar and UK Biobank genotypes to create standardized VCF files with activity scores for pharmacogenomic analysis.

## Overview

The pipeline extracts pharmacogene activity scores from PharmVar HTML files, processes UK Biobank genotype data using PGxPOP, calculates activity scores for each sample's diplotype, and converts the results to VCF format suitable for genetic association studies.

## Supported Genes

- **CYP genes**: CYP2B6, CYP2C9, CYP2C19, CYP2D6, CYP3A5, CYP4F2
- **Other pharmacogenes**: DPYD, NUDT15, SLCO1B1

Note: CYP2D6 is processed from two independent sources (see [CYP2D6 Dual-Source Processing](#cyp2d6-dual-source-processing) below).

## Data Statistics

### CYP Microhaplotypes (cypmicro)

Individual SNP/indel markers located within or near pharmacogene loci, called by PGxPOP from UK Biobank WES pVCF data. Variant IDs use rsID with `_cypmicro` suffix (e.g., `rs1135840_cypmicro`).

- **Total variants**: 1,629
- **Samples**: 488,377
- **Chromosomes**: 14 VCF files
- **DNAnexus path**: `/results/gemo/cypmicro/chr{N}_cypmicro.vcf.gz`

| Chromosome | Variants |
|---|---|
| chr2 | 68 |
| chr3 | 5 |
| chr4 | 23 |
| chr6 | 882 |
| chr7 | 119 |
| chr8 | 69 |
| chr10 | 143 |
| chr11 | 4 |
| chr12 | 9 |
| chr14 | 10 |
| chr15 | 78 |
| chr19 | 143 |
| chr20 | 45 |
| chr22 | 31 |

### CYP Activity Score Dosages (cypdosage)

Per-gene activity score dosages derived from star allele diplotype calling. Each gene is represented as a single pseudo-variant with dosage (DS) field encoding the activity score divided by 2. Variant IDs use `GENE_cypdosage` format.

- **Total variants**: 10 (9 genes, CYP2D6 from 2 sources)
- **Samples**: 497,518
- **Chromosomes**: 7 VCF files
- **DNAnexus path**: `/results/gemo/cyp2/chr{N}_cypdosage.vcf.gz`

| Variant ID | Chromosome | Position (GRCh38) | Gene | Source |
|---|---|---|---|---|
| DPYD_cypdosage | chr1 | 97,078,987 | DPYD | PGxPOP (WES) |
| CYP3A5_cypdosage | chr7 | 99,648,194 | CYP3A5 | PGxPOP (WES) |
| CYP2C19_cypdosage | chr10 | 94,762,681 | CYP2C19 | PGxPOP (WES) |
| CYP2C9_cypdosage | chr10 | 94,938,658 | CYP2C9 | PGxPOP (WES) |
| SLCO1B1_cypdosage | chr12 | 21,130,388 | SLCO1B1 | PGxPOP (WES) |
| NUDT15_cypdosage | chr13 | 48,037,748 | NUDT15 | PGxPOP (WES) |
| CYP4F2_cypdosage | chr19 | 15,879,180 | CYP4F2 | PGxPOP (WES) |
| CYP2B6_cypdosage | chr19 | 41,497,204 | CYP2B6 | PGxPOP (WES) |
| CYP2D6_cypdosage | chr22 | 42,126,499 | CYP2D6 | PGxPOP (WES) |
| CYP2D6DRAGEN_cypdosage | chr22 | 42,126,500 | CYP2D6 | DRAGEN (WGS) |

### CYP2D6 DRAGEN Standalone

A separate VCF file containing only the DRAGEN WGS-derived CYP2D6 activity score dosage.

- **Total variants**: 1
- **Samples**: 490,095
- **Variant ID**: `cyp2d6_dragencyp2d6`
- **DNAnexus path**: `/results/gemo/cyp2d6/chr22_cyp2d6_dosages.vcf.gz`

## Requirements

### Software Dependencies
- Python 3 with packages:
  - `pysam` - VCF file manipulation
  - `pandas` - Data handling
- [PGxPOP](https://github.com/PharmGKB/PGxPOP) - Population-scale pharmacogenetic allele caller
- `bcftools` - VCF manipulation and merging
- `tabix` - VCF indexing
- `plink2` - Genetic data format conversion
- Standard Unix tools: `sed`, `cut`, `grep`, `tail`

### Data Requirements
- PharmVar HTML files (version 6.2.14)
- UK Biobank VCF files (pVCF format)
- DPYD HGVS to rsID mapping file (`dpyd.mapping.tsv`)

## Pipeline Workflow

### 1. Extract Activity Scores from PharmVar

Extract star allele activity scores from PharmVar HTML files:

```bash
# For standard star allele genes
python3 extract_gene_functions.py CYP2C9 > CYP2C9_activity_scores.tsv

# For DPYD (uses rsID format)
python3 extract_dpyd_functions.py > DPYD_activity_scores.tsv
```

### 2. Run PGxPOP Analysis

Process UK Biobank VCF files to call star alleles:

```bash
./pgxpop.sh
```

This script processes VCF parts by chromosome and gene, generating genotype files.

### 3. Process Genotypes

Extract and format genotype data:

```bash
# Example for CYP2C19
cat pgxpop-part-c10_b24-CYP2C19.txt | cut -d ',' -f1,3 | \
  sed 's/,/\t/' | sed 's/$/\tPASS/' | tail +2 > CYP2C19_genotypes.tsv
```

### 4. Calculate Activity Scores

Score genotypes based on activity mappings:

```bash
# For standard genes
python3 scoring.py CYP2C9_activity_scores.tsv CYP2C9_genotypes.tsv > CYP2C9_results.tsv

# For DPYD (with HGVS mapping)
python3 dpyd_scoring.py DPYD_activity_scores.tsv dpyd.mapping.tsv DPYD_genotypes.tsv > DPYD_results.tsv
```

### 5. Convert to VCF Format

Create VCF files with dosage information:

```bash
# Batch process all genes
./batch_create_vcfs.sh

# Or process individual genes
python3 create_gene_vcf.py CYP2C9_activity_scores.tsv
```

### 6. Merge VCFs (Optional)

Combine individual gene VCFs:

```bash
# Compress and index
for vcf in *_dosages.vcf; do
    bgzip "$vcf"
    tabix -p vcf "${vcf}.gz"
done

# Merge
bcftools merge *.vcf.gz -O v -o merged_all_genes.vcf
```

### 7. Convert to PLINK Format (Optional)

```bash
plink2 --vcf merged_all_genes.vcf dosage=DS --make-pgen --out pharmacogenes
```

## Activity Score System

The pipeline uses the following activity score mapping:
- **1.0** = Normal function
- **0.5** = Decreased function
- **0.0** = No function
- **2.0** = Increased function
- **NA** = Uncertain/unknown function

## Output Files

### Activity Score TSV Files
- Format: `Allele\tFunction\tActivityScore`
- One file per gene (e.g., `CYP2C9_activity_scores.tsv`)

### Genotype TSV Files
- Format: `SampleID\tGenotype\tStatus`
- Raw PGxPOP output (e.g., `CYP2C9_genotypes.tsv`)

### Results TSV Files
- Format: `SampleID\tGenotype\tStatus\tActivityScore`
- Scored genotypes (e.g., `CYP2C9_results.tsv`)

### VCF Files
- Standard VCF format with GT and DS (dosage) fields
- One variant per gene at middle genomic position
- Individual files (e.g., `CYP2C9_dosages.vcf`) or merged

## Gene Coordinates (GRCh38)

| Gene | Chromosome | Middle Position |
|------|------------|----------------|
| CYP2C9 | chr10 | 94,964,375 |
| CYP2C19 | chr10 | 94,809,114 |
| CYP4F2 | chr19 | 15,888,050 |
| CYP2B6 | chr19 | 41,040,054 |
| CYP3A5 | chr7 | 99,664,095 |
| DPYD | chr1 | 97,499,401 |
| SLCO1B1 | chr12 | 21,185,495 |
| NUDT15 | chr13 | 48,045,241 |

## CYP2D6 Dual-Source Processing

CYP2D6 is processed from two independent data sources to provide complementary genotyping approaches:

### Source 1: PGxPOP (WES-based)

Uses UK Biobank whole-exome sequencing (WES) population VCF (pVCF) data, processed through the same PGxPOP pipeline as all other pharmacogenes.

- **Pipeline**: pVCF → PGxPOP star allele calling → `scoring.py` → `create_gene_vcf.py`
- **Variant ID**: `CYP2D6_cypdosage` (chr22:42,126,499)
- **Included in**: `/results/gemo/cyp2/chr22_cypdosage.vcf.gz`
- **Samples**: 497,518

### Source 2: DRAGEN (WGS-based)

Uses UK Biobank 500k release DRAGEN-generated whole-genome CYP2D6 genotype calls, which provide superior CYP2D6 calling due to WGS coverage of the complex CYP2D6 locus (gene deletions, duplications, hybrids).

- **Pipeline**: DRAGEN CYP2D6 calls → `cyp2d6_scoring.py` → `convert_cyp2d6_to_vcf.py`
- **Variant ID**: `CYP2D6DRAGEN_cypdosage` (chr22:42,126,500) in merged VCF, `cyp2d6_dragencyp2d6` (chr22:42,126,499) in standalone VCF
- **Standalone VCF**: `/results/gemo/cyp2d6/chr22_cyp2d6_dosages.vcf.gz`
- **Also merged into**: `/results/gemo/cyp2/chr22_cypdosage.vcf.gz`
- **Samples**: 490,095
- **Source data**: `Bulk/DRAGEN WGS/Whole genome CYP2D6 genotype calls (DRAGEN) [500k release]/`

The DRAGEN source has a dedicated scoring script (`cyp2d6_scoring.py`) that handles DRAGEN-specific genotype formats including "None" and "No_call" entries. Activity scores are mapped from PharmVar (177 star alleles).

## Special Cases

### DPYD Processing
- Uses HGVS notation instead of star alleles
- Requires `dpyd.mapping.tsv` for HGVS to rsID conversion
- Has dedicated scoring script (`dpyd_scoring.py`)

### SLCO1B1 Processing
- Requires conversion: 1A → 1, 1B → 37
- Applied automatically in the pipeline

### Complex Genotypes
The pipeline handles:
- Duplications (e.g., *68)
- Sub-alleles (e.g., *4.002)
- Compound alleles (e.g., *2+*35)
- Multiple possible calls (averaged)

## Performance Optimization

For large datasets (500K+ samples), use the optimized VCF creator:

```bash
python3 create_gene_vcf_fast.py CYP2C9_activity_scores.tsv
```

This version is 10-100x faster than the pysam-based version.

## Troubleshooting

### Common Issues

1. **Missing activity scores**: Ensure PharmVar HTML files are complete
2. **PGxPOP errors**: Check VCF file paths and chromosome naming
3. **VCF conversion fails**: Verify all samples have valid activity scores
4. **PLINK conversion errors**: Check for NaN values in dosage fields

### Data Validation

Verify extracted alleles:
```bash
# Check unique genotypes
cat CYP2C9_genotypes.tsv | cut -f 2 | sort | uniq | head

# Count samples with specific genotypes
cat CYP2C19_genotypes.tsv | grep '\*1/\*2' | wc -l
```

## Methods for Scientific Publications

### Pharmacogene Activity Score Assignment and VCF Conversion

Pharmacogene star allele activity scores were extracted from PharmVar version 6.2.14 (June 2025) HTML documentation for eight key pharmacogenes (CYP2B6, CYP2C9, CYP2C19, CYP3A5, CYP4F2, DPYD, NUDT15, and SLCO1B1). Activity scores were assigned according to the standardized PharmVar system: 1.0 for normal function, 0.5 for decreased function, 0.0 for no function, 2.0 for increased function, and NA for uncertain or unknown function alleles. For CYP2B6*16 which is currently assigned as CYP2B16*18.002 the activity score was manually set as 0.0. CYP3A5*2 *4 *5 -> *3 and 0.0.

UK Biobank whole-exome sequencing data in population VCF (pVCF) format for 488,377 samples was processed using PGxPOP (Population-scale Pharmacogenetic Allele and Phenotype Caller) via custom shell script (`pgxpop.sh`), which processes VCF parts by chromosome and gene.

For each sample, diplotype activity scores were calculated using `scoring.py` by summing the individual allele scores, with special handling for complex genotypes including duplications, sub-alleles, and multiple possible diplotype calls (averaged). DPYD required specialized processing due to its use of HGVS nomenclature rather than star alleles, necessitating a mapping file (`dpyd.mapping.tsv`) to convert HGVS notation (PGxPOP) to rsIDs (PharmVar) before scoring using `dpyd_scoring.py`.

The scored genotype data was converted to Variant Call Format (VCF) using `create_gene_vcf.py` (or the optimized `create_gene_vcf_fast.py` for 10-100x faster processing on 500K+ samples). For each gene, a single variant record was created at the gene's middle genomic position (GRCh38) with genotype (GT) field set to 0/1 (heterozygous) for all samples with valid scores, and dosage (DS) field calculated as ActivityScore/2 (capped at 2.0). This encoding preserves the pharmacogenetic activity information in a format compatible with standard genetic analysis tools. All gene VCFs were batch-processed using `batch_create_vcfs.sh`, then merged per chromosome using bcftools and converted to PLINK2 binary format for efficient storage and downstream pharmacogenomic association analyses. The final merged VCFs produced 10 activity score dosage variants across 7 chromosomes for 497,518 samples.

### CYP2D6 Dual-Source Processing

CYP2D6 was processed independently from two complementary data sources. First, PGxPOP was applied to WES pVCF data following the same pipeline as other pharmacogenes (PGxPOP → `scoring.py` → `create_gene_vcf.py`), producing the `CYP2D6_cypdosage` variant for 497,518 samples. Second, DRAGEN whole-genome sequencing CYP2D6 genotype calls from the UK Biobank 500k release were processed using a dedicated scoring script (`cyp2d6_scoring.py`) that handles DRAGEN-specific formats including 177 star alleles mapped from PharmVar (April 2025). Complex diplotypes including multiple possible calls (averaged) and allele duplications (multiplied) were scored to compute continuous activity scores. The scored data was converted to VCF using `convert_cyp2d6_to_vcf.py` with pysam, producing the `CYP2D6DRAGEN_cypdosage` variant at chr22:42,126,500 for 490,095 samples. Both CYP2D6 sources were merged into the chromosome 22 cypdosage VCF, enabling comparison of WES-based and WGS-based CYP2D6 activity scores in downstream GWAS.

### Microhaplotype Markers

In parallel with the activity score dosages, PGxPOP also produced 1,629 individual microhaplotype markers across 14 chromosomes for 488,377 samples. These markers represent individual SNPs and indels within pharmacogene loci (variant IDs with `_cypmicro` suffix) and are stored separately in `/results/gemo/cypmicro/` VCF files. The highest density of microhaplotype markers is on chromosome 6 (882 variants, overlapping the HLA/pharmacogene-dense region), followed by chromosomes 10 and 19 (143 variants each).

### Pipeline Scripts

| Script | Description |
|---|---|
| `extract_gene_functions.py` | Extract star allele activity scores from PharmVar HTML files |
| `extract_dpyd_functions.py` | Extract DPYD activity scores (HGVS notation) |
| `pgxpop.sh` | Run PGxPOP star allele calling on UK Biobank WES pVCF |
| `scoring.py` | Calculate diplotype activity scores from star alleles |
| `dpyd_scoring.py` | DPYD-specific scoring with HGVS-to-rsID mapping |
| `cyp2d6_scoring.py` | CYP2D6-specific scoring for DRAGEN WGS genotype calls |
| `create_gene_vcf.py` | Convert scored genotypes to VCF with GT and DS fields |
| `create_gene_vcf_fast.py` | Optimized VCF creator (10-100x faster for 500K+ samples) |
| `convert_cyp2d6_to_vcf.py` | Convert DRAGEN CYP2D6 scores to VCF using pysam |
| `batch_create_vcfs.sh` | Batch process all gene activity score TSVs to VCFs |

## Citation

If you use this pipeline, please cite:
- PharmVar: [https://www.pharmvar.org](https://www.pharmvar.org)
- PGxPOP: [https://github.com/PharmGKB/PGxPOP](https://github.com/PharmGKB/PGxPOP)
- UK Biobank: [https://www.ukbiobank.ac.uk](https://www.ukbiobank.ac.uk)

## License

This pipeline is provided as-is for research purposes. Please ensure you have appropriate permissions for UK Biobank data access.

## Contact

For questions or issues, please contact the repository maintainers.
