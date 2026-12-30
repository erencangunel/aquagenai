#!/bin/bash
#SBATCH --job-name=canonical_isoforms
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=logs/canonical_isoforms_%j.out
#SBATCH --error=logs/canonical_isoforms_%j.err

set -euo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh
mkdir -p logs

${ML_ENV}/bin/python \
    ${AQUAGENAI_WORK_ROOT}/python/select_canonical_isoforms.py
