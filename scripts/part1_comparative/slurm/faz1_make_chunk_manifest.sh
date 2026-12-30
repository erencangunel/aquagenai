#!/bin/bash
# =====================================================================
# FAZ 1 — MAKE CHUNK MANIFEST
# =====================================================================
# Girdi : $RESULTS/proteins/{species}/chunks/chunk_NNN.faa  (her tur)
# Cikis : $RESULTS/manifests/chunks.tsv
#
#         Format (tab-ayrilmis, bir satir = bir (tur, chunk) isi):
#
#           task_id  species                  chunk_id  chunk_path
#           0        atlantic_bluefin_tuna    001       /.../chunk_001.faa
#           1        atlantic_bluefin_tuna    002       /.../chunk_002.faa
#           ...
#           N        yellowfin_tuna           053       /.../chunk_053.faa
#
# Her heavy tool (HMMER / IPS / eggNOG / ESM-2) bu manifest'i okur,
# SLURM_ARRAY_TASK_ID'ye karsilik gelen satirdan species + chunk alir.
#
# Paralelizm : tek job (hizli)
# Bagimlilik : faz1_chunk (tum 20 tur bitmis olmali)
# =====================================================================

#SBATCH --job-name=faz1_manifest
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:05:00
#SBATCH --output=logs/faz1_manifest_%j.out
#SBATCH --error=logs/faz1_manifest_%j.err

set -euo pipefail
source "${AQUAGENAI_WORK_ROOT}/config.sh"

MANIFEST=$RESULTS/manifests/chunks.tsv
mkdir -p "$(dirname $MANIFEST)"

{
    printf "task_id\tspecies\tchunk_id\tchunk_path\n"
    TASK=0
    while IFS= read -r SPECIES; do
        [[ -z "$SPECIES" ]] && continue
        for CHUNK in "$RESULTS/proteins/$SPECIES/chunks"/chunk_*.faa; do
            [[ ! -f "$CHUNK" ]] && continue
            CID=$(basename "$CHUNK" .faa | sed 's/^chunk_//')
            printf "%d\t%s\t%s\t%s\n" "$TASK" "$SPECIES" "$CID" "$CHUNK"
            TASK=$((TASK + 1))
        done
    done < "$SPECIES_FILE"
} > "$MANIFEST"

N=$(($(wc -l < "$MANIFEST") - 1))
echo "[faz1_manifest] wrote $MANIFEST (n_tasks=$N)"
echo "[faz1_manifest] heavy tool'lar icin array boyu: --array=0-$((N-1))"
