#!/bin/bash
#SBATCH --job-name=p2eval
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_GPU_PARTITION
#SBATCH --qos=YOUR_GPU_QOS_DEBUG
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=20
#SBATCH --time=02:00:00
#SBATCH --output=logs/eval_%j.out
set -euo pipefail
source slurm/env.sh
python scripts/19_evaluate.py --config config.yaml
python scripts/20_dark_analysis.py --config config.yaml --model P2_semantic_CL
python scripts/21_figures.py --config config.yaml
python scripts/22_report.py --config config.yaml
