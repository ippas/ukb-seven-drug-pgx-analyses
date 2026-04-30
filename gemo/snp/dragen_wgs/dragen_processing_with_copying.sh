#!/bin/bash
set -euo pipefail

export PATH="/opt/conda/envs/bcftools-env/bin:/opt/notebooks:$PATH"

NS=490541
CHR=20
MIN_GT=$(awk -v ns="$NS" 'BEGIN { printf "%d", ns * 0.95 }')

INPUT_DIR="/mnt/project/Bulk/DRAGEN WGS/DRAGEN population level WGS variants, pVCF format [500k release]/chr${CHR}"
OUTPUT_DIR="/cluster/test_output"
RESULTS_DIR="/cluster/test_results"

THREADS=2
MAX_JOBS=12
GROUP_SIZE=100

batches=($(seq 1 3222))

TOTAL_BATCHES=${#batches[@]}
TOTAL_GROUPS=$(( (TOTAL_BATCHES + GROUP_SIZE - 1) / GROUP_SIZE ))

mkdir -p "$OUTPUT_DIR" "$RESULTS_DIR"

global_start=$(date +%s)

for (( group_idx=0; group_idx<TOTAL_GROUPS; group_idx++ )); do
    group_dir="${OUTPUT_DIR}/group_${group_idx}"
    mkdir -p "$group_dir"

    filtered_list=()
    raw_list=()

    echo "============================================="
    echo "Starting group: $group_idx"

    for (( i=0; i<GROUP_SIZE; i++ )); do
        
        while (( $(jobs -r | wc -l) >= MAX_JOBS )); do
            sleep 1
        done

        batch_idx=$(( group_idx * GROUP_SIZE + i ))
        
        if (( batch_idx >= TOTAL_BATCHES )); then
            break
        fi

        batch="${batches[$batch_idx]}"
        bulk_vcf="${INPUT_DIR}/ukb24310_c${CHR}_b${batch}_v1.vcf.gz"
        local_vcf="${group_dir}/ukb24310_c${CHR}_b${batch}_v1.vcf.gz"
        filtered_vcf="${group_dir}/filtered_b${batch}.vcf.gz"
        
        if [[ ! -f "$bulk_vcf" ]]; then
            echo "Skipping batch $batch: file not found."
            continue
        fi
        
        echo "Copying batch $batch to cluster..."
        cp "$bulk_vcf" "$local_vcf"
        raw_list+=("$local_vcf")
        
        (   
            
            echo "Filtering batch $batch"
            bcftools view -m2 -M2 -v snps --threads $THREADS "$local_vcf" -Ou \
            | bcftools view -T ^/cluster/chr20_padded.bed --threads $THREADS -Ou \
            | bcftools view -i "INFO/NS_GT >= $MIN_GT" --threads $THREADS -Ou \
            | bcftools +fill-tags -Ou - -- -t AF,HWE \
            | bcftools view -i "INFO/AF > 0.005 & INFO/AF < 0.995 & INFO/HWE > 0.01" --threads $THREADS -Oz -o "$filtered_vcf"
            
            echo "Batch $batch filtered. Deleting input..."
            rm -f "$local_vcf"
        ) &

        # if (( $(jobs -r | wc -l) >= MAX_JOBS )); then
        #     wait -n
        # fi

        filtered_list+=("$filtered_vcf")
    done

    wait
    echo "All batches in group $group_idx filtered."
    
    echo "Removing raw VCFs for group $group_idx..."
    rm -f "${raw_list[@]}"
    
    concatenated_vcf="${group_dir}/group_${group_idx}_concat.vcf.gz"
    echo "Concatenating VCFs for group $group_idx..."
    bcftools concat -Oz -o "$concatenated_vcf" "${filtered_list[@]}"
    
    
    plink_prefix="${OUTPUT_DIR}/plink_group_${group_idx}"
    
    echo "Converting to PLINK..."
    if plink --vcf "$concatenated_vcf" --make-bed --out "$plink_prefix"; then
        echo "Uploading PLINK files for group $group_idx..."
        
        dx upload "${plink_prefix}.bed" "${plink_prefix}.bim" "${plink_prefix}.fam" --destination="ifpan-abm-pgxpred:/results/gemo/snp/chr${CHR}_dragen_wgs/copying"
        dx upload "$concatenated_vcf" --destination="ifpan-abm-pgxpred:/results/gemo/snp/chr${CHR}_dragen_wgs/copying"
        
        rm "${filtered_list[@]}" "$concatenated_vcf"
        echo "Group $group_idx converted to PLINK and cleaned up."
    else
        echo "PLINK conversion failed for group $group_idx — files retained for debugging."
        exit 1
    fi

    echo "Group $group_idx processing complete."
done

global_end=$(date +%s)
echo "All groups processed in $((global_end - global_start)) seconds."