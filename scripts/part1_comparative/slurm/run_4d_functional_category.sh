#!/bin/bash
#SBATCH --job-name=4d_functional
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=logs/4d_functional_%j.out
#SBATCH --error=logs/4d_functional_%j.err

set -euo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh
mkdir -p logs

${ML_ENV}/bin/python \
    ${AQUAGENAI_WORK_ROOT}/python/aggregate_4d_functional_category.py
