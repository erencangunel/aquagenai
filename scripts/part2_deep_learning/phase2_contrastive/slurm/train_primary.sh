#!/bin/bash
#SBATCH --job-name=p2fit
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_GPU_PARTITION
#SBATCH --qos=YOUR_GPU_QOS_DEBUG
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=20
#SBATCH --time=02:00:00
#SBATCH --output=logs/train_primary_%j.out
# Seed-42 semantic sweep plus the BCE ablation. Each finished run is skipped.
set -euo pipefail
source slurm/env.sh
python scripts/15_train_semantic.py --config config.yaml --model P2_semantic_CL --seed 42 --lambda 0.05
python scripts/15_train_semantic.py --config config.yaml --model P2_semantic_CL --seed 42 --lambda 0.1
python scripts/15_train_semantic.py --config config.yaml --model P2_semantic_CL --seed 42 --lambda 0.25
python scripts/15_train_semantic.py --config config.yaml --model P2_semantic_BCE --seed 42 --lambda 0
