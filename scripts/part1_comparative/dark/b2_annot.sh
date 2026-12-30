#!/bin/bash
#SBATCH --job-name=b2annot
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --cpus-per-task=32
#SBATCH --time=01:50:00
#SBATCH --output=${AQUAGENAI_WORK_ROOT}/logs/b2annot_%j.out
#SBATCH --error=${AQUAGENAI_WORK_ROOT}/logs/b2annot_%j.err
${ML_ENV}/bin/python ${AQUAGENAI_WORK_ROOT}/scripts/b2_annot.py
