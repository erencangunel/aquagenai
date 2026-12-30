#!/bin/bash
#SBATCH --job-name=4a_species
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=logs/4a_species_%j.out
#SBATCH --error=logs/4a_species_%j.err

set -euo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh
mkdir -p logs

# goatools yuklu olmali (GO Slim mapping icin)
${ML_ENV}/bin/python -c "import goatools" 2>/dev/null \
    || ${ML_ENV}/bin/pip install --quiet goatools

${ML_ENV}/bin/python \
    ${AQUAGENAI_WORK_ROOT}/python/aggregate_4a_species_level.py

