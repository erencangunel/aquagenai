#!/bin/bash
#SBATCH --job-name=p2pred
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_GPU_PARTITION
#SBATCH --qos=YOUR_GPU_QOS_DEBUG
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=20
#SBATCH --time=02:00:00
#SBATCH --output=logs/predict_%j.out
# Validation thresholds, then proteome scores. Test labels are not read.
set -euo pipefail
source slurm/env.sh
python scripts/17_calibrate_thresholds.py --config config.yaml
for model in P2_semantic_CL P2_semantic_BCE P2_random_CL P2_shuffled_CL; do
  python scripts/18_predict_all.py --config config.yaml --model "$model" --seed 42
done
