#!/bin/bash
# =====================================================================
# FAZ 1 — DeepTMHMM
# =====================================================================
# Girdi : $RESULTS/proteins/{species}/protein.faa
# Cikis : $RESULTS/annotations/deeptmhmm/{species}/
#           predicted_topologies.3line  - protein basina topoloji string
#           TMRs.gff3                   - TM bolgeleri GFF3 format
#           deeptmhmm_results.md        - ozet rapor
#
# BIYOLOJI:
#   DeepTMHMM 5 sinif tahmin eder:
#     - Signal peptide (S)
#     - Transmembrane (M / m)
#     - Inside (I)
#     - Outside (O)
#     - Beta-barrel (B)
#   Bu klasik TMHMM'den daha iyi: hem alfa hem beta TM tespiti +
#   sinyal peptiti birlikte. Okaryot/prokaryot farketmez (organism flag yok).
#
# YAPI:
#   Singularity container HPC'de calisiyor (internet gerekmiyor).
#   $DEEPTMHMM_SIF config.sh icinde tanimli olmali.
#
# Paralelizm : SLURM array — 20 tur
# Bagimlilik : faz0_decompress + DeepTMHMM .sif imaj
# =====================================================================

#SBATCH --job-name=faz1_deeptmhmm
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --array=0-19
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=logs/faz1_deeptmhmm_%A_%a.out
#SBATCH --error=logs/faz1_deeptmhmm_%A_%a.err

set -euo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh
module load singularity 2>/dev/null || true

SPECIES=$(get_species $SLURM_ARRAY_TASK_ID)
FAA=$RESULTS/proteins/$SPECIES/protein.faa
OUT_DIR=$RESULTS/annotations/deeptmhmm/$SPECIES
SIF=${DEEPTMHMM_SIF:-${AQUAGENAI_DATA_ROOT}/containers/deeptmhmm.sif}

mkdir -p "$OUT_DIR"
echo "[faz1_deeptmhmm] species=$SPECIES proteins=$(grep -c '>' $FAA)"
echo "[faz1_deeptmhmm] sif=$SIF"

[[ ! -f "$SIF" ]] && { echo "ERR: $SIF yok"; exit 1; }

# Singularity bind: input + output dizinleri
singularity run \
    --bind "$(dirname $FAA)":/input:ro \
    --bind "$OUT_DIR":/output \
    "$SIF" \
    --fasta /input/$(basename $FAA) \
    --output-dir /output

# Dogrulama
if [[ -f "$OUT_DIR/predicted_topologies.3line" ]]; then
    n=$(grep -c '^>' "$OUT_DIR/predicted_topologies.3line")
    echo "[faz1_deeptmhmm] species=$SPECIES predictions=$n done"
else
    echo "[faz1_deeptmhmm] ERR: predicted_topologies.3line yok"
    exit 1
fi
