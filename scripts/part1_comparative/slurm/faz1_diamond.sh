#!/bin/bash
# =====================================================================
# FAZ 1 — DIAMOND (Swiss-Prot)
# =====================================================================
# Girdi : $RESULTS/proteins/{species}/protein.faa   (tum proteome)
# Cikis : $RESULTS/annotations/diamond/{species}.swissprot.tsv
#
# DIAMOND hizli — chunking gereksiz. Best-hit GOA aktarimi icin kullanilir.
#
# Paralelizm : SLURM array — 20 tur
# Bagimlilik : faz0_decompress
# =====================================================================

#SBATCH --job-name=faz1_diamond
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --array=0-19
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=01:30:00
#SBATCH --output=logs/faz1_diamond_%A_%a.out
#SBATCH --error=logs/faz1_diamond_%A_%a.err

set -euo pipefail
source "${AQUAGENAI_WORK_ROOT}/config.sh"
conda activate "$BIO_ENV"

SPECIES=$(get_species $SLURM_ARRAY_TASK_ID)
FAA=$RESULTS/proteins/$SPECIES/protein.faa
OUT=$RESULTS/annotations/diamond/$SPECIES.swissprot.tsv

mkdir -p "$(dirname $OUT)"
echo "[faz1_diamond] species=$SPECIES"

diamond blastp \
    --query "$FAA" \
    --db    "$SWISSPROT_DMND" \
    --out   "$OUT" \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle \
    --evalue 1e-5 \
    --max-target-seqs 5 \
    --more-sensitive \
    --threads $SLURM_CPUS_PER_TASK

echo "[faz1_diamond] species=$SPECIES rows=$(wc -l < $OUT) done"
