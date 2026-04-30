set -euo pipefail

export PATH="/opt/conda/envs/bcftools-env/bin:$PATH"

NS=490541
MIN_GT=$(awk -v ns="$NS" 'BEGIN { printf "%d", ns * 0.95 }')

INPUT_DIR="/mnt/project/Bulk/DRAGEN WGS/DRAGEN population level WGS variants, pVCF format [500k release]/chr21"
OUTPUT_DIR="/cluster"
THREADS=2
MAX_JOBS=10
batches=($(seq 1 2336))

global_start=$(date +%s)

for batch in "${batches[@]}"; do
    (
        echo "============================================="
        echo "Starting batch: $batch"
        input="${INPUT_DIR}/ukb24310_c21_b${batch}_v1.vcf.gz"
        out="${OUTPUT_DIR}/final_b${batch}.vcf.gz"
        
        bcftools view -m2 -M2 -v snps --threads $THREADS "$input" -Ou \
        | bcftools view -T ^/opt/notebooks/ifpan-abm-pgxpred/preprocessing/gemo/snp/dragen_wgs/repeatmasker_plus1bp.bed --threads $THREADS -Ou \
        | bcftools view -i "INFO/NS_GT >= $MIN_GT" --threads $THREADS -Ou \
        | bcftools +fill-tags -Ou - -- -t AF \
        | bcftools view -i "INFO/AF > 0.005 & INFO/AF < 0.995" --threads $THREADS -Oz -o "$out"

        echo "Finished batch: $batch"
    ) &

    if (( $(jobs -r | wc -l) >= MAX_JOBS )); then
        wait -n
    fi
done
wait

global_end=$(date +%s)