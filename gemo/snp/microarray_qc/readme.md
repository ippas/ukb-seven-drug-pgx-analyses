# Marker QC Filtering — Chromosome 21 (Autosomal)

The Marker-QC file (`ukb_snp_qc.txt`) was filtered for the autosomal chromosome with the smallest number of variants (chr21).  
Filtering criterion:

- `batch_qc` — all values equal to 1

The filtered data were then saved in `.tsv` format and used with PLINK and VCFtools to generate filtered `.bed`, `.bim`, `.fam`, and `.vcf` files.  
This was performed using Swiss Army Knife with the following command:

```bash
plink --bfile ukb22418_c21_b0_v2 --extract filtered_rs_id_list.txt --make-bed --out filtered_data
plink --bfile filtered_data --recode vcf --out filtered_data
```

**NOT USED**
