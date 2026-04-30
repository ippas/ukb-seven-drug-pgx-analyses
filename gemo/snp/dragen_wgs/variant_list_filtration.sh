#!/bin/bash
set -euo pipefail

export PATH="/opt/conda/envs/bcftools-env/bin:$PATH"

INPUT_DIR="/mnt/project/Bulk/DRAGEN WGS/DRAGEN population level WGS variants, pVCF format [500k release]/chr21"
REGIONS_FILE="/cluster/chr21_0based.bed"
OUTPUT="/cluster/final_filtered_chr21.vcf.gz"

MAX_JOBS=3
THREADS=2
GROUP_SIZE=100

TMP_DIR="/cluster/tmp_chr21_merge"
mkdir -p "$TMP_DIR"
ALL_VCFS="$TMP_DIR/all_inputs.txt"
FILTERED_LIST="${TMP_DIR}/filelist.txt"

> "$ALL_VCFS"
> "$FILTERED_LIST"

echo "[INFO] Collecting input files..."
for batch in $(seq 1 2335); do
    input="${INPUT_DIR}/ukb24310_c21_b${batch}_v1.vcf.gz"
    if [[ -f "$input" ]]; then
        echo "$input" >> "$ALL_VCFS"
    else
        echo "[SKIP] Batch $batch missing"
    fi
done

split -l "$GROUP_SIZE" "$ALL_VCFS" "$TMP_DIR/group_"

global_start=$(date +%s)

for group_file in "$TMP_DIR"/group_*; do
    (
        group_name=$(basename "$group_file")
        group_dir="$TMP_DIR/${group_name}_filtered"
        mkdir -p "$group_dir"
        mapfile -t files < "$group_file"

        echo "[INFO] Filtering ${#files[@]} files in $group_name"

        GROUP_JOBS=6
        group_filelist="$group_dir/filelist.txt"
        > "$group_filelist"

        for f in "${files[@]}"; do
            (
                fname=$(basename "$f")
                out_vcf="$group_dir/${fname%.vcf.gz}_filtered.vcf.gz"
                bcftools view -R "$REGIONS_FILE" -v snps -m2 -M2 --threads "$THREADS" \
                    -Oz -o "$out_vcf" "$f"
                echo "$out_vcf" >> "$group_filelist"
            ) &
            if (( $(jobs -r | wc -l) >= GROUP_JOBS )); then
                wait -n
            fi
        done
        wait

        if [[ -s "$group_filelist" ]]; then
            cat "$group_filelist" >> "$FILTERED_LIST"
        else
            echo "[WARN] No outputs in $group_filelist"
        fi

        echo "[DONE] $group_name"
    ) &

    if (( $(jobs -r | wc -l) >= MAX_JOBS )); then
        wait -n
    fi
done

wait

mapfile -t TMP_OUTPUTS < "$FILTERED_LIST"
echo "[INFO] Merging ${#TMP_OUTPUTS[@]} filtered files..."
bcftools concat -Oz -o "$OUTPUT" "${TMP_OUTPUTS[@]}"
bcftools index "$OUTPUT"

global_end=$(date +%s)
echo "[DONE] All batches processed in $((global_end - global_start)) seconds"
echo "Final output: $OUTPUT"