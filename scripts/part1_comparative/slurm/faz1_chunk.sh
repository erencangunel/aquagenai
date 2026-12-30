#!/bin/bash
# =====================================================================
# FAZ 1 — CHUNK PROTEOME
# =====================================================================
# Girdi : $RESULTS/proteins/{species}/protein.faa
# Cikis : $RESULTS/proteins/{species}/chunks/chunk_NNN.faa
#
# Amac  : buyuk proteome'u 500'erli parcalara bol.
#         InterProScan + eggNOG + ESM-2 bunlari paralel isleyecek.
#         Chunk sayisi = ceil(n_protein / CHUNK_SIZE) — tur basina degisir.
#
# Paralelizm : SLURM array — 20 tur
# Bagimlilik : faz0_decompress
# =====================================================================

#SBATCH --job-name=faz1_chunk
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --array=0-19
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=00:30:00
#SBATCH --output=logs/faz1_chunk_%A_%a.out
#SBATCH --error=logs/faz1_chunk_%A_%a.err

set -euo pipefail
source "${AQUAGENAI_WORK_ROOT}/config.sh"
conda activate "$BIO_ENV"

SPECIES=$(get_species $SLURM_ARRAY_TASK_ID)
FAA=$RESULTS/proteins/$SPECIES/protein.faa
CHUNK_DIR=$RESULTS/proteins/$SPECIES/chunks

rm -rf "$CHUNK_DIR"
mkdir -p "$CHUNK_DIR"

echo "[faz1_chunk] species=$SPECIES size=$CHUNK_SIZE"

seqkit split2 \
    --by-size "$CHUNK_SIZE" \
    --by-size-prefix "chunk_" \
    --extension ".faa" \
    --out-dir "$CHUNK_DIR" \
    "$FAA"

# seqkit split2 "chunk_001.faa, chunk_002.faa" uretir — zaten istedigimiz format
N=$(ls "$CHUNK_DIR"/chunk_*.faa | wc -l)
echo "[faz1_chunk] species=$SPECIES n_chunks=$N dir=$CHUNK_DIR"
