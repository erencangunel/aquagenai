#!/bin/bash
# =====================================================================
# FAZ 2 — PARSE UniProt GOA
# =====================================================================
# Girdi : $GOA_UNIPROT   (goa_uniprot_all.gaf.gz, ~25GB compressed)
# Cikis : $RESULTS/labels/goa_uniprot.parquet
#
# DIAMOND best-hit'ler UniProt accession'ina eslendikten sonra bu tablo
# ile GO terimi aktarilir. Chunked okuma — bellek tasmasin.
#
# Paralelizm : tek job (buyuk dosya, IO-bound)
# =====================================================================

#SBATCH --job-name=faz2_goa
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=02:00:00
#SBATCH --output=logs/faz2_goa_%j.out
#SBATCH --error=logs/faz2_goa_%j.err

set -euo pipefail
source "${AQUAGENAI_WORK_ROOT}/config.sh"
conda activate "$ML_ENV"

OUT=$RESULTS/labels/goa_uniprot.parquet
mkdir -p "$(dirname $OUT)"

echo "[faz2_goa] parsing $GOA_UNIPROT (buyuk dosya, sabirli ol)"

python "$PYTHON_DIR/parse_goa.py" \
    --input  "$GOA_UNIPROT" \
    --output "$OUT" \
    --evidence-keep "['EXP','IDA','IPI','IMP','IGI','IEP','TAS','IC']"

echo "[faz2_goa] wrote $OUT"
