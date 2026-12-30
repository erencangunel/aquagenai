#!/bin/bash
#SBATCH --job-name=interpro_go
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=01:00:00
#SBATCH --output=logs/interpro_go_%j.out
#SBATCH --error=logs/interpro_go_%j.err

set -euo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh
mkdir -p logs

${ML_ENV}/bin/python \
    ${AQUAGENAI_WORK_ROOT}/python/merge_interpro_go.py
