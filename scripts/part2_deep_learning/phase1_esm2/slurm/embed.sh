#!/bin/bash
#SBATCH --job-name=esm2emb
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_GPU_PARTITION
#SBATCH --qos=YOUR_GPU_QOS
#SBATCH --array=0-24
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=20
#SBATCH --time=04:00:00
#SBATCH --output=logs/embed_%A_%a.out
# ACC requires at least 20 CPUs per GPU and rejects --mem. 20 CPUs is about 160 GB.

set -euo pipefail
source slurm/env.sh
mapfile -t SPECIES < <(printf '%s\n' data/proteins_canonical/*.fa | xargs -n1 basename | sed 's/\.fa$//' | LC_ALL=C sort)
SPECIES_NAME="${SPECIES[$SLURM_ARRAY_TASK_ID]}"
python -u scripts/02_embed_esm2.py --species "$SPECIES_NAME"
