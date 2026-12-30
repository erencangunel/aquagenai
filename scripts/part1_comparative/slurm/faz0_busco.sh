#!/bin/bash
# =====================================================================
# FAZ 0 — BUSCO (actinopterygii_odb10, protein modu)
# =====================================================================
# Girdi : $RESULTS/proteins/{species}/protein.faa
# Cikis : $RESULTS/qc/busco/{species}/short_summary.*.txt
#
# Amac  : anotasyon tablosunda "hangi tur gold standard'a ne kadar
#         yakin" metriği cikarmak + kalitesiz proteomeleri filtrelemek.
#
# Paralelizm : SLURM array — 20 tur
# Bagimlilik : faz0_decompress tamamlandıktan sonra
# =====================================================================

#SBATCH --job-name=faz0_busco
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --array=0-19
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=06:00:00
#SBATCH --output=logs/faz0_busco_%A_%a.out
#SBATCH --error=logs/faz0_busco_%A_%a.err

set -euo pipefail
source "${AQUAGENAI_WORK_ROOT}/config.sh"
conda activate "$BIO_ENV"

SPECIES=$(get_species $SLURM_ARRAY_TASK_ID)
FAA=$RESULTS/proteins/$SPECIES/protein.faa
OUT_DIR=$RESULTS/qc/busco/$SPECIES

mkdir -p "$(dirname $OUT_DIR)"
rm -rf "$OUT_DIR"

echo "[faz0_busco] species=$SPECIES lineage=$BUSCO_LINEAGE"

busco \
    --in  "$FAA" \
    --out_path "$(dirname $OUT_DIR)" \
    --out       "$(basename $OUT_DIR)" \
    --lineage_dataset "$BUSCO_LINEAGE" \
    --mode protein \
    --cpu  $SLURM_CPUS_PER_TASK \
    --offline \
    --force

# BUSCO default: short_summary.specific.*.txt — isimlendirmeyi sadelestir
cp "$OUT_DIR"/short_summary.specific.*.txt "$OUT_DIR/short_summary.txt"
echo "[faz0_busco] species=$SPECIES done"
