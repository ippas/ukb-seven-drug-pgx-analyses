#!/bin/bash
# batch_create_vcfs.sh - Process all gene activity score TSV files to create individual VCF files

echo "=== Batch VCF Generation for Pharmacogenes ==="

# Find all activity score TSV files
tsv_files=$(ls *_activity_scores.tsv 2>/dev/null)

if [ -z "$tsv_files" ]; then
    echo "No *_activity_scores.tsv files found in current directory"
    exit 1
fi

echo "Found TSV files:"
for file in $tsv_files; do
    echo "  - $file"
done
echo

# Process each TSV file
success_count=0
total_count=0

for tsv_file in $tsv_files; do
    total_count=$((total_count + 1))
    echo "Processing: $tsv_file"
    
    if python3 create_gene_vcf.py "$tsv_file"; then
        success_count=$((success_count + 1))
        echo "✓ Success: $tsv_file"
    else
        echo "✗ Failed: $tsv_file"
    fi
    echo
done

echo "=== Summary ==="
echo "Total files processed: $total_count"
echo "Successful: $success_count"
echo "Failed: $((total_count - success_count))"

# List created VCF files
echo
echo "Created VCF files:"
ls -la *_activity_scores.vcf 2>/dev/null || echo "No VCF files created"