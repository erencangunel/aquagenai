#!/bin/bash
#SBATCH --job-name=p2qc
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_GPU_PARTITION
#SBATCH --qos=YOUR_GPU_QOS_DEBUG
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=20
#SBATCH --time=00:40:00
#SBATCH --output=logs/inspect_%j.out
# AÇIK SORU: the GPU account cannot schedule a CPU-only job on gpp (acc QoS is denied
# there). This QC does not use the GPU. The GPU request is only so the debug QoS
# will start. One the debug QoS job is allowed at a time.
set -euo pipefail
source slurm/env.sh
python scripts/11_inspect_phase1.py --config config.yaml
