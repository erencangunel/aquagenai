#!/bin/bash
#SBATCH --job-name=esm2stage
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_GPU_PARTITION
#SBATCH --qos=YOUR_GPU_QOS_DEBUG
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=20
#SBATCH --time=02:00:00
#SBATCH --output=logs/stage_%j.out

set -euo pipefail
source slurm/env.sh
if [ "$#" -lt 1 ]; then
  echo "pass the python command" >&2
  exit 1
fi
"$@"
