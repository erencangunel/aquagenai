#!/bin/bash
#SBATCH --job-name=dark_measure
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --time=01:50:00
#SBATCH --cpus-per-task=32
#SBATCH --output=${AQUAGENAI_WORK_ROOT}/logs/dark_measure_%j.out
#SBATCH --error=${AQUAGENAI_WORK_ROOT}/logs/dark_measure_%j.err
set -eo pipefail
${ML_ENV}/bin/python ${AQUAGENAI_WORK_ROOT}/scripts/dark_measure.py
