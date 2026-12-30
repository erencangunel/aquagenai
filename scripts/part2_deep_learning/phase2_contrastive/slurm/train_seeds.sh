#!/bin/bash
#SBATCH --job-name=p2seed
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_GPU_PARTITION
#SBATCH --qos=YOUR_GPU_QOS_DEBUG
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=20
#SBATCH --time=02:00:00
#SBATCH --output=logs/train_seeds_%j.out
# Sensitivity only. The locked seed-42 model is not replaced.
set -euo pipefail
source slurm/env.sh
LAM="$(python -c "import json; print(json.load(open('work/models/locked_selection.json'))['lambda'])")"
for seed in 43 44; do
  python scripts/15_train_semantic.py --config config.yaml --model P2_semantic_CL --seed "$seed" --lambda "$LAM"
  python scripts/15_train_semantic.py --config config.yaml --model P2_semantic_BCE --seed "$seed" --lambda 0
  python scripts/15_train_semantic.py --config config.yaml --model P2_random_CL --seed "$seed" --lambda "$LAM"
done
python scripts/19_evaluate.py --config config.yaml --seeds-only
python scripts/22_report.py --config config.yaml
