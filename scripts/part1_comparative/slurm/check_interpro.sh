#!/bin/bash
#SBATCH --job-name=check_ips
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=00:30:00
#SBATCH --output=logs/check_ips_%j.out
#SBATCH --error=logs/check_ips_%j.err

set -euo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh


echo ""
echo "=== DUPLICATE SATIRLAR ==="
result=$(find $RESULTS/annotations/interpro -name "chunk_*.tsv" | \
  xargs -P$SLURM_CPUS_PER_TASK awk 'seen[$0]++{print FILENAME; nextfile}') 
[[ -z "$result" ]] && echo "  Yok" || echo "$result"

echo ""
echo "=== TAMAMLANDI ==="

