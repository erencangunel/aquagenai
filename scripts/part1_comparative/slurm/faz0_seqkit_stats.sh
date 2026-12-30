#!/bin/bash
# =====================================================================
# FAZ 0 — SEQKIT STATS
# =====================================================================
# Girdi : $RESULTS/proteins/{species}/protein.faa
# Cikis : $RESULTS/qc/seqkit/{species}.stats.tsv
#
# Amac  : temel protein seti istatistikleri (sayi, uzunluk, N50, GC).
#         Feature engineering'de length dagilimi icin lazim.
#
# Paralelizm : SLURM array — 20 tur
# Bagimlilik : faz0_decompress
# =====================================================================

#SBATCH --job-name=faz0_seqkit
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --array=0-19
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=00:15:00
#SBATCH --output=logs/faz0_seqkit_%A_%a.out
#SBATCH --error=logs/faz0_seqkit_%A_%a.err

set -euo pipefail
source "${AQUAGENAI_WORK_ROOT}/config.sh"
conda activate "$BIO_ENV"

SPECIES=$(get_species $SLURM_ARRAY_TASK_ID)
FAA=$RESULTS/proteins/$SPECIES/protein.faa
OUT=$RESULTS/qc/seqkit/$SPECIES.stats.tsv

mkdir -p "$(dirname $OUT)"
echo "[faz0_seqkit] species=$SPECIES"
seqkit stats -a -T -j $SLURM_CPUS_PER_TASK "$FAA" > "$OUT"
echo "[faz0_seqkit] species=$SPECIES done"
