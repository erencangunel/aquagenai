#!/bin/bash
# =====================================================================
# FAZ 1 — ESM-2 EMBEDDING (CPU, pretrained, fine-tune YOK)
# =====================================================================
# Girdi : manifest.tsv satirindaki chunk FASTA
# Cikis : $RESULTS/embeddings/esm2/{species}/chunk_{id}.h5
#
# fair-esm forward pass, per-protein mean-pool 1280-dim vektor.
# CPU'da en buyuk pahalama kalemi — chunk basina 1-3 saat.
#
# Paralelizm : SLURM array — manifest satiri basina 1 task
# Bagimlilik : faz1_chunk + faz1_manifest
# =====================================================================

#SBATCH --job-name=faz1_esm2
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=24:00:00
#SBATCH --output=logs/faz1_esm2_%A_%a.out
#SBATCH --error=logs/faz1_esm2_%A_%a.err

set -euo pipefail
source "${AQUAGENAI_WORK_ROOT}/config.sh"
conda activate "$ML_ENV"

MANIFEST=$RESULTS/manifests/chunks.tsv
LINE=$(awk -v t="$SLURM_ARRAY_TASK_ID" -F'\t' 'NR>1 && $1==t' "$MANIFEST")
[[ -z "$LINE" ]] && { echo "ERR: task_id=$SLURM_ARRAY_TASK_ID manifest'te yok"; exit 1; }

SPECIES=$(echo "$LINE" | cut -f2)
CID=$(echo "$LINE"     | cut -f3)
CHUNK=$(echo "$LINE"   | cut -f4)
OUT_DIR=$RESULTS/embeddings/esm2/$SPECIES
OUT=$OUT_DIR/chunk_${CID}.h5

mkdir -p "$OUT_DIR"
export HF_HOME=$HF_CACHE
export TORCH_HOME=$HF_CACHE
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK

echo "[faz1_esm2] species=$SPECIES chunk=$CID model=$ESM2_MODEL"

python "$PYTHON_DIR/esm2_embed.py" \
    --input      "$CHUNK" \
    --output     "$OUT" \
    --model      "$ESM2_MODEL" \
    --batch-size "$ESM2_BATCH" \
    --max-len    "$ESM2_MAX_LEN" \
    --pooling    mean \
    --dtype      float32 \
    --threads    "$SLURM_CPUS_PER_TASK"

echo "[faz1_esm2] species=$SPECIES chunk=$CID done"
