#!/bin/bash
#SBATCH --job-name=p2ctrl
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_GPU_PARTITION
#SBATCH --qos=YOUR_GPU_QOS_DEBUG
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=20
#SBATCH --time=02:00:00
#SBATCH --output=logs/train_controls_%j.out
# Lock lambda on validation, then train the two text controls at that lambda.
set -euo pipefail
source slurm/env.sh
python scripts/16_select_models.py --config config.yaml
LAM="$(python -c "import json; print(json.load(open('work/models/locked_selection.json'))['lambda'])")"
echo "locked lambda=$LAM"
python scripts/15_train_semantic.py --config config.yaml --model P2_random_CL --seed 42 --lambda "$LAM"
python scripts/15_train_semantic.py --config config.yaml --model P2_shuffled_CL --seed 42 --lambda "$LAM"
