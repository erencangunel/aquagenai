#!/bin/bash
# =====================================================================
# FAZ 1 — HMMER (Pfam)
# =====================================================================
# Girdi : manifest.tsv satirindaki chunk FASTA
# Cikis : $RESULTS/annotations/hmmer/{species}/chunk_{id}.tbl
#
# Aktarim: Pfam ID'leri -> Pfam2GO mapping ile GO'ya cevrilir (FAZ 3'te).
#
# Paralelizm : SLURM array — manifest satiri basina 1 task
#              --array=0-$((N-1))  (run_faz1.sh otomatik hesaplar)
# Bagimlilik : faz1_chunk + faz1_manifest
# =====================================================================

#SBATCH --job-name=faz1_hmmer
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=02:00:00
#SBATCH --output=logs/faz1_hmmer_%A_%a.out
#SBATCH --error=logs/faz1_hmmer_%A_%a.err

set -euo pipefail

source "${AQUAGENAI_WORK_ROOT}/config.sh"
module load $MINIFORGE_MODULE
conda activate "$BIO_ENV"

MANIFEST=$RESULTS/manifests/chunks.tsv
LINE=$(awk -v t="$SLURM_ARRAY_TASK_ID" -F'\t' 'NR>1 && $1==t' "$MANIFEST")
[[ -z "$LINE" ]] && { echo "ERR: task_id=$SLURM_ARRAY_TASK_ID manifest'te yok"; exit 1; }

SPECIES=$(echo "$LINE"  | cut -f2)
CID=$(echo "$LINE"      | cut -f3)
CHUNK=$(echo "$LINE"    | cut -f4)
OUT_DIR=$RESULTS/annotations/hmmer/$SPECIES
OUT=$OUT_DIR/chunk_${CID}.tbl

mkdir -p "$OUT_DIR"
echo "[faz1_hmmer] species=$SPECIES chunk=$CID"

hmmscan \
    --cpu $SLURM_CPUS_PER_TASK \
    --domtblout "$OUT" \
    --cut_ga \
    --noali \
    "$PFAM" "$CHUNK" \
    > /dev/null

echo "[faz1_hmmer] species=$SPECIES chunk=$CID done"
