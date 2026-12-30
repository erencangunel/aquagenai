#!/bin/bash
#SBATCH --job-name=pfam_gene
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --cpus-per-task=8
#SBATCH --time=02:00:00
#SBATCH --output=${AQUAGENAI_WORK_ROOT}/logs/pfam_gene_%j.out
#SBATCH --error=${AQUAGENAI_WORK_ROOT}/logs/pfam_gene_%j.err
set -eo pipefail
${ML_ENV}/bin/python ${AQUAGENAI_WORK_ROOT}/scripts/pfam_genelevel.py
