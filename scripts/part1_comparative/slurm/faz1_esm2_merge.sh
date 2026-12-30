#!/bin/bash
# =====================================================================
# FAZ 1 — ESM-2 MERGE
# =====================================================================
# Girdi : $RESULTS/embeddings/esm2/{species}/chunk_*.h5
# Cikis : $RESULTS/embeddings/esm2/{species}.h5
#
# HDF5 chunk dosyalarini tek tur dosyasinda birlestirir
# (ids + mean_pool datasets).
#
# Paralelizm : SLURM array — 20 tur
# Bagimlilik : faz1_esm2 (tum chunk'lar)
# =====================================================================

#SBATCH --job-name=faz1_esm2_merge
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --array=0-19
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:30:00
#SBATCH --output=logs/faz1_esm2_merge_%A_%a.out
#SBATCH --error=logs/faz1_esm2_merge_%A_%a.err

set -euo pipefail
source "${AQUAGENAI_WORK_ROOT}/config.sh"
conda activate "$ML_ENV"

SPECIES=$(get_species $SLURM_ARRAY_TASK_ID)
IN_DIR=$RESULTS/embeddings/esm2/$SPECIES
OUT=$RESULTS/embeddings/esm2/$SPECIES.h5

echo "[faz1_esm2_merge] species=$SPECIES"

python "$PYTHON_DIR/esm2_merge.py" \
    --inputs "$IN_DIR"/chunk_*.h5 \
    --output "$OUT"

echo "[faz1_esm2_merge] species=$SPECIES wrote=$OUT"
