#!/bin/bash
#SBATCH --job-name=p2train
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_GPU_PARTITION
#SBATCH --qos=YOUR_GPU_QOS_DEBUG
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=20
#SBATCH --time=02:00:00
#SBATCH --output=logs/train_%j.out
set -euo pipefail
source slurm/env.sh
if [ "$#" -ne 3 ]; then
  echo "usage: sbatch slurm/train.sh MODEL SEED LAMBDA" >&2
  exit 1
fi
python scripts/15_train_semantic.py --config config.yaml --model "$1" --seed "$2" --lambda "$3"
