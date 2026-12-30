#!/bin/bash
#SBATCH --job-name=dark_fam
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=16
#SBATCH --output=${AQUAGENAI_WORK_ROOT}/logs/dark_fam_%j.out
#SBATCH --error=${AQUAGENAI_WORK_ROOT}/logs/dark_fam_%j.err
set -eo pipefail
${ML_ENV}/bin/python ${AQUAGENAI_WORK_ROOT}/scripts/dark_fam.py
