#!/bin/bash
# =====================================================================
# FAZ 1 — eggNOG-mapper
# =====================================================================
# Girdi : manifest.tsv satirindaki chunk FASTA
# Cikis : $RESULTS/annotations/eggnog/{species}/chunk_{id}.emapper.annotations
#
# ORTHOLOG-BAZLI GO + COG + PFAM + KEGG aktarimi. --go_evidence non-electronic
# ile IEA atanlari disliyoruz (gold standard bulasimini onlemek icin).
#
# NOT: Conda ENV DEGIL — HPC module load kullaniyoruz.
#
# Paralelizm : SLURM array — manifest satiri basina 1 task
# Bagimlilik : faz1_chunk + faz1_manifest
# =====================================================================

#SBATCH --job-name=faz1_eggnog
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=08:00:00
#SBATCH --output=logs/faz1_eggnog_%A_%a.out
#SBATCH --error=logs/faz1_eggnog_%A_%a.err

set -euo pipefail
source "${AQUAGENAI_WORK_ROOT}/config.sh"

# conda DEGIL, module load
source /etc/profile.d/modules.sh 2>/dev/null || true
module load miniforge/24.3.0-0
module load "$EGGNOG_MODULE"

MANIFEST=$RESULTS/manifests/chunks.tsv
LINE=$(awk -v t="$SLURM_ARRAY_TASK_ID" -F'\t' 'NR>1 && $1==t' "$MANIFEST")
[[ -z "$LINE" ]] && { echo "ERR: task_id=$SLURM_ARRAY_TASK_ID manifest'te yok"; exit 1; }

SPECIES=$(echo "$LINE" | cut -f2)
CID=$(echo "$LINE"     | cut -f3)
CHUNK=$(echo "$LINE"   | cut -f4)
OUT_DIR=$RESULTS/annotations/eggnog/$SPECIES
PREFIX=chunk_${CID}
TMP=$SCRATCH/eggnog/$SPECIES/$PREFIX

mkdir -p "$OUT_DIR" "$TMP"
echo "[faz1_eggnog] species=$SPECIES chunk=$CID (module: $EGGNOG_MODULE)"
which emapper.py

emapper.py \
    -i "$CHUNK" \
    --data_dir "$EGGNOG_DATA" \
    --output "$PREFIX" \
    --output_dir "$OUT_DIR" \
    --tax_scope 7898 \
    --go_evidence non-electronic \
    --target_orthologs all \
    --cpu $SLURM_CPUS_PER_TASK \
    --temp_dir "$TMP" \
    --override

rm -rf "$TMP"
echo "[faz1_eggnog] species=$SPECIES chunk=$CID done"
