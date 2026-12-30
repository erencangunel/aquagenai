#!/bin/bash
#SBATCH --job-name=esm2pilot
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_GPU_PARTITION
#SBATCH --qos=YOUR_GPU_QOS_DEBUG
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=20
#SBATCH --time=02:00:00
#SBATCH --output=logs/embed_pilot_%j.out

set -euo pipefail
source slurm/env.sh
SPECIES_NAME="${1:-spotted_gar}"
python -u scripts/02_embed_esm2.py --species "$SPECIES_NAME"
