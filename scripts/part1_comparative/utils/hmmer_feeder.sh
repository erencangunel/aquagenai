#!/bin/bash
#SBATCH --job-name=hmmer_feeder
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00
#SBATCH --output=logs/hmmer_feeder_%j.out
#SBATCH --error=logs/hmmer_feeder_%j.err
set -euo pipefail
cd ${AQUAGENAI_WORK_ROOT}/scripts
# wait until in-queue array elements drop enough to fit 148 HMMER tasks under MaxSubmitPU=366
while true; do
    INQ=$(squeue -u "$USER" -h -r -t pending,running -o '%i' | wc -l)
    echo "[feeder] in_queue=$INQ $(date +%H:%M:%S)"
    if [[ "$INQ" -le 210 ]]; then
        JH=$(sbatch --parsable --array=2140-2287%40 faz1_hmmer.sh)
        echo "[feeder] submitted hmmer=$JH"
        break
    fi
    sleep 120
done
