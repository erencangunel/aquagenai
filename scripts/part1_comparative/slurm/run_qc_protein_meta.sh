#!/bin/bash
# =====================================================================
# Protein meta table QC + annotation figures
# Cikis: $RESULTS/reports/qc/
# =====================================================================

#SBATCH --job-name=qc_protein_meta
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/qc_protein_meta_%j.out
#SBATCH --error=logs/qc_protein_meta_%j.err

set -euo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh

mkdir -p logs

echo "[qc] basliyor: $(date)"
${ML_ENV}/bin/python \
    ${AQUAGENAI_WORK_ROOT}/python/qc_protein_meta.py \
    --meta "$RESULTS/tables/protein_meta/protein_meta_table_v2.tsv.gz" \
    --out  "$RESULTS/reports/qc"
echo "[qc] bitti: $(date)"
