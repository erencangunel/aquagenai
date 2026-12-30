#!/bin/bash
# =====================================================================
# FAZ 0 — DECOMPRESS
# =====================================================================
# Girdi : $GENOMES_DIR/{species}/*_protein.faa.gz
# Cikis : $RESULTS/proteins/{species}/protein.faa     (temizlenmis)
#
# Islem : gunzip + stop codon (*) sil + selenocysteine (U→X) cevir.
#         Tek canonical protein.faa uretir — tum sonraki adimlar
#         bu dosyadan besleniyor.
#
# Paralelizm : SLURM array — 20 tur, her task bir tur
# =====================================================================

#SBATCH --job-name=faz0_decompress
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --array=0-19
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=00:30:00
#SBATCH --output=logs/faz0_decompress_%A_%a.out
#SBATCH --error=logs/faz0_decompress_%A_%a.err

set -euo pipefail
source "${AQUAGENAI_WORK_ROOT}/config.sh"
conda activate "$BIO_ENV"

SPECIES=$(get_species $SLURM_ARRAY_TASK_ID)
INPUT_GZ=$(get_protein_gz "$SPECIES")
OUT_DIR=$RESULTS/proteins/$SPECIES
OUT_FAA=$OUT_DIR/protein.faa

mkdir -p "$OUT_DIR"
echo "[faz0_decompress] species=$SPECIES input=$INPUT_GZ"

seqkit seq --remove-gaps "$INPUT_GZ" \
  | seqkit replace -s -p '\*' -r '' \
  | seqkit replace -s -p 'U' -r 'X' \
  > "$OUT_FAA"

N_SEQ=$(seqkit stats -T "$OUT_FAA" | awk 'NR==2 {print $4}')
echo "[faz0_decompress] species=$SPECIES n_seqs=$N_SEQ wrote=$OUT_FAA"
