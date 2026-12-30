#!/bin/bash
#SBATCH --job-name=go_patch
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=01:00:00
#SBATCH --chdir=${AQUAGENAI_WORK_ROOT}
#SBATCH --output=${AQUAGENAI_WORK_ROOT}/logs/go_patch_%j.out
#SBATCH --error=${AQUAGENAI_WORK_ROOT}/logs/go_patch_%j.err
set -eo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh
module load $MINIFORGE_MODULE
conda activate $ML_ENV
python ${AQUAGENAI_WORK_ROOT}/python/patch_go_coverage.py
