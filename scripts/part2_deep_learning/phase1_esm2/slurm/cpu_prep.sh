#!/bin/bash
#SBATCH --job-name=esm2prep
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_GPU_PARTITION
#SBATCH --qos=YOUR_GPU_QOS
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=20
#SBATCH --time=06:00:00
#SBATCH --output=logs/cpu_prep_%j.out
# A CPU-only request on the acc partition was placed at 2026-11-27.
# 20 CPUs plus one GPU is the shape this partition schedules.
# The script does not use the GPU. --mem is rejected on this cluster.

set -euo pipefail
source slurm/env.sh
python -u scripts/00_inspect.py
python -u scripts/01_build_index.py
python -u scripts/03_split.py
python -u scripts/04_make_labels.py
