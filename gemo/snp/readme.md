# DRAGEN WGS SNP Filtering Pipeline

This repository documents the pipeline used to filter whole-genome sequencing (WGS) data from DRAGEN into a set of **common, high-quality SNPs**.

---

## 🎯 Goal
The main objective of this task was to **filter all chromosomes to keep only the most common SNPs** with good quality control.

---

## 📂 Input Data
- Source: **DRAGEN WGS** outputs  
- Format: **VCF files** split into batches  

---

## ⚙️ Methods

Batches were copied to a Spark cluster and processed in parallel. Once one batch was filtered, the next was copied and filtered.  

Filtering steps:

1. **Variant type filters**
   - Remove multiallelic sites
   - Keep only SNPs (exclude other mutation types)

2. **Genomic region filters**
   - Exclude repeated regions using the **RepeatMasker** file from the UCSC website  

3. **Frequency and quality filters**
   - Keep variants with:  
     - Allele Frequency (AF) > 0.5% and AF < 99.5%
     - Call rate > 95%  
   - Keep variants with Hardy-Weinberg Equilibrium **p-value > 0.01**, which was chosen empirically based on chromosome 21 data.
   
    > **Note:** To obtain larger set of SNVs additional thresholds were also evaluated: AF > 0.05% and AF < 99.95%, and a HWE p-value > 10⁻¹⁵.

4. **External annotation**
   - Annotate with **gnomAD 4.1.0**
   - Keep only variants passing gnomAD quality filters (**FILTER==PASS**, meaning the variant wasn't flagged in any way)   

---

### 🔧 Implementation

- **Batch-level filtering script**  
  [dragen_processing_with_copying.sh](https://github.com/ippas/ifpan-abm-pgxpred/blob/master/preprocessing/gemo/snp/dragen_wgs/dragen_processing_with_copying.sh)  

- **File merger** (concatenates 1000 filtered batches, converts to PLINK)  
  [file_merger.sh](https://github.com/ippas/ifpan-abm-pgxpred/blob/master/preprocessing/gemo/snp/dragen_wgs/file_merger.sh)  

**Workflow:**
- Batches filtered in **packages of 1000**
- Concatenated → single VCF file
- Converted to **PLINK**  
- Data stored on **DNAnexus** in both **VCF** (BGZF) and **PLINK** formats
- Final PLINK files merged and converted to **PLINK2**

---

## 📊 Results

- Final results available in:
  - **PLINK2** (`.pgen/.pvar/.psam`)  
  - **Block-zipped VCF** (`.vcf.gz`)  

- **Sanity check** performed on chromosome 21
📈 Graphs for chr21:  
[Google Docs Report](https://docs.google.com/document/d/1vT3jzJqhGnxEHn1AlZVadVSI6gdh2PEE6H8JiWdnYAE/edit?tab=t.0)

## Chromosome X - homozygous genotypes

### Purpose
Original data for chromosome X contained hemizygous genotypes. To ensure compatibility with downstream analysis tools, hemizygous genotypes were converted to equivalent homozygous diploid representations.

### Method
The VCF file was processed to transform haploid genotype calls in sample columns into diploid homozygous genotypes according to the following rules:

|Hemizygous genotype | Converted genotype|
|--------------------|-------------------|
|                   0|	              0/0|
|                   1|	              1/1|
|         . (missing)|	              ./.|

Only genotype fields were modified; all other VCF content (metadata, variant information, formatting) was preserved unchanged.

### Implementation Overview
The conversion was performed as a streaming text transformation:

- the VCF file was read sequentially

- sample genotype columns (columns ≥ 10) were identified

- single-character genotype values were detected as haploid calls

- these values were replaced with their diploid homozygous equivalents

- multi-character fields and non-genotype data were left unchanged

This approach avoids full parsing of the VCF structure and allows efficient processing of large files.

### Rationale
Encoding hemizygous genotypes as homozygous diploid enables consistent treatment of all samples in tools that assume diploidy, while preserving allele state information.

[Scripts location](https://github.com/ippas/ifpan-abm-pgxpred/tree/master/preprocessing/utils)


## SNP - clean up

- Directory tree was simplified (`snp/chr1/chr1_snv.vcf.gz` -> `snv/chr1_snv.vcf.gz`)

- Index was added (`snv/chr1_snv.vcf.gz.tbi`) with `bcftools index -t vcf_file`.

- chrX was recompressed with bgzip and path was simplified (`chrX/hemizygous_to_homozygous/chrX_snv_homozygous.vcf.gz` -> `chrX_snv.vcf.gz`)

- vcf.gz files were reheaded to include length of a chromosome into config field (`analysis/jhajto/reheader_contig/`)

---

## ⚠️ Additional Notes on Other README Files (Not Used in This Pipeline)

The repository also contains documentation for several auxiliary preprocessing steps that were **not used in the final DRAGEN WGS SNP filtering pipeline** described above. These materials are provided for reference only.

### Alternate Loci BED Files
Two `.bed` files containing alternate loci locations (GRCh37 and GRCh38) were generated from UCSC tables and cleaned by:

- Removing duplicate rows  
- Removing zero-length regions  
- Keeping only chromosomes 1–22, X, Y  
- Converting to minimal BED format  

Repository location:  
https://github.com/ippas/ifpan-abm-pgxpred/tree/master/preprocessing/gemo/snp/alt_loci  

➡️ **These files were not used in the current pipeline.**

### Microarray Marker-QC Filtering (Chromosome 21)
Separate preprocessing was performed for microarray genotype data:

- Marker-QC file filtered for chr21 (`batch_qc == 1`)
- Results saved as `.tsv`
- Converted to PLINK (`.bed/.bim/.fam`) and VCF using PLINK
- Files stored on DNAnexus

➡️ **This workflow concerns microarray data and was not used in the DRAGEN WGS pipeline.**

---

## ✅ Conclusions / Lessons Learned
- The pipeline successfully reduced the dataset to **high-quality, common SNPs**.  
- Performance was efficient due to parallelized filtering and batching strategy.  
- The process is scalable across all chromosomes.  

---

## 📦 Output Files
Results stored on **DNAnexus**:  
https://ukbiobank.dnanexus.com/panx/projects/J2GxFgQJkgqVZ8qKgX8KXZGk/data/results/gemo/snp

---

## 📌 Notes
- Code is maintained in this repository under `preprocessing/gemo/snp/dragen_wgs/`.  
- Results can be integrated into downstream GWAS pipelines (e.g., LDAK, REGENIE).

