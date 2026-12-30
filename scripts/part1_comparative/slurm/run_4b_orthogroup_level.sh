#!/bin/bash
#SBATCH --job-name=4b_orthogroup
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=logs/4b_orthogroup_%j.out
#SBATCH --error=logs/4b_orthogroup_%j.err

set -euo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh
mkdir -p logs

# 800k protein -> protein_id index'i bellekte tutar; 48G yeterli olmali

${ML_ENV}/bin/python \
    ${AQUAGENAI_WORK_ROOT}/python/aggregate_4b_orthogroup_level.py
