#!/bin/bash
#SBATCH --job-name=p2prep
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_GPU_PARTITION
#SBATCH --qos=YOUR_GPU_QOS_DEBUG
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=20
#SBATCH --time=01:30:00
#SBATCH --output=logs/prep_%j.out
# GPU is requested because the debug QoS will not start a CPU-only job for this account.
set -euo pipefail
source slurm/env.sh
python scripts/12_build_go_text.py --config config.yaml
python scripts/13_embed_go_text.py --config config.yaml
python scripts/14_prepare_dataset.py --config config.yaml
python scripts/15_train_semantic.py --config config.yaml --model P2_semantic_CL --seed 42 --lambda 0.1 --debug-overfit
