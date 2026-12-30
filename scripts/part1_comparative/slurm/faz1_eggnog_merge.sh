#!/bin/bash
# =====================================================================
# FAZ 1 — eggNOG MERGE
# =====================================================================
# Girdi : $RESULTS/annotations/eggnog/{species}/chunk_*.emapper.annotations
# Cikis : $RESULTS/annotations/eggnog/{species}.emapper.annotations
#
# eggNOG TSV formati:
#   ##   commented metadata
#   #query  ... (header satiri)
#   data rows
#
# Paralelizm : SLURM array — 20 tur
# Bagimlilik : faz1_eggnog (tum chunk'lar)
# =====================================================================

#SBATCH --job-name=faz1_eggnog_merge
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --array=0-19
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:10:00
#SBATCH --output=logs/faz1_eggnog_merge_%A_%a.out
#SBATCH --error=logs/faz1_eggnog_merge_%A_%a.err

set -euo pipefail
source "${AQUAGENAI_WORK_ROOT}/config.sh"

SPECIES=$(get_species $SLURM_ARRAY_TASK_ID)
IN_DIR=$RESULTS/annotations/eggnog/$SPECIES
OUT=$RESULTS/annotations/eggnog/$SPECIES.emapper.annotations

FIRST=$(ls "$IN_DIR"/chunk_*.emapper.annotations | head -n1 || true)
echo "[faz1_eggnog_merge] species=$SPECIES"

{
    grep -E '^##'      "$FIRST"            # metadata header
    grep -E '^#query'  "$FIRST"            # kolon basligi
    for f in "$IN_DIR"/chunk_*.emapper.annotations; do
        grep -vE '^#' "$f" || true          # veri satirlari
    done
} > "$OUT"

N=$(grep -cvE '^#' "$OUT" || true)
echo "[faz1_eggnog_merge] species=$SPECIES rows=$N wrote=$OUT"
