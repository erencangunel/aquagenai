#!/bin/bash
#SBATCH --job-name=diamond_go
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=logs/diamond_go_%j.out
#SBATCH --error=logs/diamond_go_%j.err

set -euo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh
mkdir -p logs

${ML_ENV}/bin/python \
    ${AQUAGENAI_WORK_ROOT}/python/merge_diamond_go.py
