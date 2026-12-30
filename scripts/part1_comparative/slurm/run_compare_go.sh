#!/bin/bash
#SBATCH --job-name=compare_go
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:30:00
#SBATCH --output=logs/compare_go_%j.out
#SBATCH --error=logs/compare_go_%j.err

set -euo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh
mkdir -p logs

${ML_ENV}/bin/python \
    ${AQUAGENAI_WORK_ROOT}/python/compare_go_sources.py
