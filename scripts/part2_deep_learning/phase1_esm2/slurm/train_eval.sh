#!/bin/bash
#SBATCH --job-name=esm2train
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_GPU_PARTITION
#SBATCH --qos=YOUR_GPU_QOS
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=20
#SBATCH --time=48:00:00
#SBATCH --output=logs/train_eval_%j.out

set -euo pipefail
source slurm/env.sh
n_emb=$(find work/emb -name '*.npy' | wc -l)
if [ "$n_emb" -ne 25 ]; then
  echo "expected 25 embeddings, found $n_emb" >&2
  exit 1
fi
python -u scripts/05_train_mlp.py
python -u scripts/06_baselines.py
python -u scripts/07_thresholds.py
python -u scripts/08_predict_all.py
python -u scripts/09_evaluate.py
python -u scripts/10_figures.py
