#!/bin/bash

# The file to include all variants should be 0 based (chr pos pos+1)

set -euo pipefail

export PATH="/opt/conda/envs/bcftools-env/bin:/opt/notebooks:$PATH"

INPUT_DIR="/mnt/project/Bulk/DRAGEN WGS/DRAGEN population level WGS variants, pVCF format [500k release]/chr21"
OUTPUT_DIR="/cluster/test_output_filtered_chr1"
BED_INCLUDE="/cluster/repeatmasker_plus1bp.bed"

MAX_JOBS=16
GROUP_SIZE=1000  # number of VCFs per group

batches=($(seq 1 2335))
TOTAL_BATCHES=${#batches[@]}
TOTAL_GROUPS=$(( (TOTAL_BATCHES + GROUP_SIZE - 1) / GROUP_SIZE ))

mkdir -p "$OUTPUT_DIR"

global_start=$(date +%s)

for (( group_idx=0; group_idx<TOTAL_GROUPS; group_idx++ )); do
    group_dir="${OUTPUT_DIR}/group_${group_idx}"
    mkdir -p "$group_dir"

    filtered_list=()

    echo "============================================="
    echo "[INFO] Starting group $group_idx"

    for (( i=0; i<GROUP_SIZE; i++ )); do
        batch_idx=$(( group_idx * GROUP_SIZE + i ))
        if (( batch_idx >= TOTAL_BATCHES )); then
            break
        fi

        batch="${batches[$batch_idx]}"
        input="${INPUT_DIR}/ukb24310_c21_b${batch}_v1.vcf.gz"
        filtered_vcf="${group_dir}/filtered_b${batch}.vcf.gz"

        if [[ ! -f "$input" ]]; then
            echo "[SKIP] Batch $batch — file missing"
            continue
        fi

        (
            echo "[INFO] Filtering batch $batch..."
            bcftools view -R "$BED_INCLUDE" -m2 -M2 -v snps "$input" -Oz -o "$filtered_vcf"
            echo "[INFO] Done: $filtered_vcf"
        ) &

        if (( $(jobs -r | wc -l) >= MAX_JOBS )); then
            wait -n
        fi

        filtered_list+=("$filtered_vcf")
    done

    wait
    echo "[INFO] All batches in group $group_idx filtered."

    concatenated_vcf="${OUTPUT_DIR}/group_${group_idx}.vcf.gz"
    echo "[INFO] Concatenating to: $concatenated_vcf"

    if (( ${#filtered_list[@]} > 0 )); then
        bcftools concat -Oz -o "$concatenated_vcf" "${filtered_list[@]}"
        bcftools index "$concatenated_vcf"
        echo "[INFO] Saved: $concatenated_vcf"
    else
        echo "[WARN] No files to concatenate in group $group_idx"
    fi

    echo "[INFO] Group $group_idx complete."
done

global_end=$(date +%s)
echo "All groups processed in $((global_end - global_start)) seconds."
