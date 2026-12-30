#!/bin/bash
# =====================================================================
# FAZ 1 — INTERPROSCAN MERGE
# =====================================================================
# Girdi : $RESULTS/annotations/interpro/{species}/chunk_*.tsv
# Cikis : $RESULTS/annotations/interpro/{species}.tsv
#
# IPS TSV header'siz; sadece concat yeterli.
#
# Paralelizm : SLURM array — 20 tur
# Bagimlilik : faz1_interproscan (tum chunk'lar)
# =====================================================================

#SBATCH --job-name=faz1_ips_merge
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --array=0-19
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:10:00
#SBATCH --output=logs/faz1_ips_merge_%A_%a.out
#SBATCH --error=logs/faz1_ips_merge_%A_%a.err

set -euo pipefail
source "${AQUAGENAI_WORK_ROOT}/config.sh"

SPECIES=$(get_species $SLURM_ARRAY_TASK_ID)
IN_DIR=$RESULTS/annotations/interpro/$SPECIES
OUT=$RESULTS/annotations/interpro/$SPECIES.tsv

echo "[faz1_ips_merge] species=$SPECIES"
cat "$IN_DIR"/chunk_*.tsv > "$OUT"
echo "[faz1_ips_merge] species=$SPECIES rows=$(wc -l < $OUT) wrote=$OUT"
