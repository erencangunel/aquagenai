#!/bin/bash
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --cpus-per-task=4
#SBATCH --time=00:30:00
#SBATCH --job-name=hog_conv
#SBATCH --chdir=${AQUAGENAI_WORK_ROOT}/results
#SBATCH --output=${AQUAGENAI_WORK_ROOT}/logs/hog_conv_%j.out
#SBATCH --error=${AQUAGENAI_WORK_ROOT}/logs/hog_conv_%j.err
source ${CONDA_PROFILE}
conda activate ${ML_ENV}
python ${AQUAGENAI_WORK_ROOT}/scripts/hog_convergence.py
