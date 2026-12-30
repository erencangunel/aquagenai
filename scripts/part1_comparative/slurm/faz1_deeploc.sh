#!/bin/bash
# =====================================================================
# FAZ 1 — DeepLoc 2.1
# =====================================================================
# Girdi : $RESULTS/proteins/{species}/protein.faa
# Cikis : $RESULTS/annotations/deeploc/{species}/
#           results_*.csv  - protein basina 10 sinif olasilik + sinyal tahmini
#
# BIYOLOJI:
#   DeepLoc 2.1 OKARYOT-ozel — balik icin tam dogru tool.
#   10 subselluler sinif:
#     Cytoplasm, Nucleus, Extracellular, Cell membrane, Mitochondrion,
#     Plastid, Endoplasmic reticulum, Lysosome/Vacuole, Golgi apparatus,
#     Peroxisome
#   Bir protein birden fazla lokasyonda olabilir (multi-label).
#
# MODEL:
#   --model Accurate  → ESM2-tabanli, daha yuksek dogruluk, yavas
#   --model Fast      → ProtT5-tabanli, hizli ama biraz daha az dogru
#   808k protein icin Fast tercih edilebilir; Accurate isteniyorsa GPU sart.
#
# CIHAZ:
#   GPU varsa: --device gpu  (ESM2 uzerinde 10-50x hizlanma)
#   CPU only: --device cpu   (default, yavas ama calisir)
#
# Paralelizm : SLURM array — 20 tur
# Bagimlilik : faz0_decompress + DeepLoc kurulu (pip install deeploc2)
# =====================================================================

#SBATCH --job-name=faz1_deeploc
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --array=0-19
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/faz1_deeploc_%A_%a.out
#SBATCH --error=logs/faz1_deeploc_%A_%a.err

set -euo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh
module load "$MINIFORGE_MODULE"
set +u
conda activate ${ML_ENV}
set -u

SPECIES=$(get_species $SLURM_ARRAY_TASK_ID)
FAA=$RESULTS/proteins/$SPECIES/protein.faa
OUT_DIR=$RESULTS/annotations/deeploc/$SPECIES

mkdir -p "$OUT_DIR"
echo "[faz1_deeploc] species=$SPECIES proteins=$(grep -c '>' $FAA)"
which deeploc2

# CPU thread sayisini PyTorch'a bildir
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK

deeploc2 \
    --fasta "$FAA" \
    --output "$OUT_DIR" \
    --model Fast \
    --device cpu

# Cikti csv adi degisken (timestamp), bul
RESULT=$(ls "$OUT_DIR"/results_*.csv 2>/dev/null | head -1)
if [[ -n "$RESULT" ]]; then
    n=$(awk -F',' 'NR>1' "$RESULT" | wc -l)
    echo "[faz1_deeploc] species=$SPECIES predictions=$n done -> $RESULT"
else
    echo "[faz1_deeploc] ERR: results_*.csv yok"
    exit 1
fi
