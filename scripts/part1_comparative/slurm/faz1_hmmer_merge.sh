#!/bin/bash
# =====================================================================
# FAZ 1 — HMMER MERGE
# =====================================================================
# Girdi : $RESULTS/annotations/hmmer/{species}/chunk_*.tbl
# Cikis : $RESULTS/annotations/hmmer/{species}.pfam.tbl
#
# Amac  : chunk'larin HMMER --domtblout ciktilarini tek tabloya birlestir.
#         Sonraki adim (aggregate_annotations.py) bu dosyayi okur.
#
# Paralelizm : SLURM array — 20 tur
# Bagimlilik : faz1_hmmer (tum chunk'lar)
# =====================================================================

#SBATCH --job-name=faz1_hmmer_merge
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --array=0-19
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:10:00
#SBATCH --output=logs/faz1_hmmer_merge_%A_%a.out
#SBATCH --error=logs/faz1_hmmer_merge_%A_%a.err

set -euo pipefail
source "${AQUAGENAI_WORK_ROOT}/config.sh"

SPECIES=$(get_species $SLURM_ARRAY_TASK_ID)
IN_DIR=$RESULTS/annotations/hmmer/$SPECIES
OUT=$RESULTS/annotations/hmmer/$SPECIES.pfam.tbl

echo "[faz1_hmmer_merge] species=$SPECIES"

# HMMER domtbl: '#' ile baslayan yorum satirlari var. Ilk chunk'in
# header'ini tutup, diger chunk'larin veri satirlarini ekliyoruz.
FIRST=$(ls "$IN_DIR"/chunk_*.tbl 2>/dev/null | head -n1 || true)
{
    head -n 3 "$FIRST"
    for f in "$IN_DIR"/chunk_*.tbl; do
        grep -v '^#' "$f" || true
    done
} > "$OUT"

N=$(grep -cv '^#' "$OUT" || true)
echo "[faz1_hmmer_merge] species=$SPECIES rows=$N wrote=$OUT"
