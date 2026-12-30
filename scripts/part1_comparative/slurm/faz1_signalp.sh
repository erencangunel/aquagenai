#!/bin/bash
# =====================================================================
# FAZ 1 — SignalP 6.0
# =====================================================================
# Girdi : $RESULTS/proteins/{species}/protein.faa  (tum proteome)
# Cikis : $RESULTS/annotations/signalp/{species}/
#           prediction_results.txt   - protein basina sinif + olasilik
#           processed_entries.fasta  - sinyal peptiti islenmis sequence
#           region_plot/...          - bolge tahminleri
#
# BIYOLOJI:
#   --organism eukarya  → BALIK = OKARYOT, bu sart. "other" prokaryot icin.
#                         Eukarya: Sec/SPI tek tip sinyal peptiti (default)
#                         "Other" Sec/SPI + Tat + lipoprotein (bakteri/arkea)
#   --mode fast         → 808k protein icin slow mode infeasible (saatler).
#                         Fast mode da yuksek dogruluk veriyor (~%99 AUC).
#   --format none       → grafiksel cikti uretme (disk tasarrufu, hizli)
#   --write_procs       → paralel protein isleme
#
# Paralelizm : SLURM array — 20 tur
# Bagimlilik : faz0_decompress
# =====================================================================

#SBATCH --job-name=faz1_signalp
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --array=0-19
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/faz1_signalp_%A_%a.out
#SBATCH --error=logs/faz1_signalp_%A_%a.err

set -euo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh
module load "$MINIFORGE_MODULE"
set +u
conda activate "$ML_ENV"
set -u

SPECIES=$(get_species $SLURM_ARRAY_TASK_ID)
FAA=$RESULTS/proteins/$SPECIES/protein.faa
OUT_DIR=$RESULTS/annotations/signalp/$SPECIES

mkdir -p "$OUT_DIR"
echo "[faz1_signalp] species=$SPECIES proteins=$(grep -c '>' $FAA)"
which signalp6

signalp6 \
    --fastafile "$FAA" \
    --output_dir "$OUT_DIR" \
    --organism eukarya \
    --mode fast \
    --format none \
    --write_procs $SLURM_CPUS_PER_TASK \
    --torch_num_threads $SLURM_CPUS_PER_TASK

# Cikti satir sayisi
if [[ -f "$OUT_DIR/prediction_results.txt" ]]; then
    n=$(grep -vc '^#' "$OUT_DIR/prediction_results.txt")
    echo "[faz1_signalp] species=$SPECIES predictions=$n done"
else
    echo "[faz1_signalp] ERR: prediction_results.txt yok"
    exit 1
fi
