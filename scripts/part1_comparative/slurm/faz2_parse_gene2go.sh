#!/bin/bash
# =====================================================================
# FAZ 2 — PARSE gene2go
# =====================================================================
# Girdi : $GENE2GO   (NCBI gene2go.gz, tum organizmalar)
# Cikis : $RESULTS/labels/gene2go.parquet
#
# Experimental/curated evidence satirlarini filtrele (EXP, IDA, IMP, ...).
# IEA (electronic) disarida birakilir — gold standard saflıgı icin.
#
# Paralelizm : tek job
# =====================================================================

#SBATCH --job-name=faz2_gene2go
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:30:00
#SBATCH --output=logs/faz2_gene2go_%j.out
#SBATCH --error=logs/faz2_gene2go_%j.err

set -euo pipefail
source "${AQUAGENAI_WORK_ROOT}/config.sh"
conda activate "$ML_ENV"

OUT=$RESULTS/labels/gene2go.parquet
mkdir -p "$(dirname $OUT)"

echo "[faz2_gene2go] parsing $GENE2GO"

python "$PYTHON_DIR/parse_gene2go.py" \
    --input  "$GENE2GO" \
    --output "$OUT" \
    --evidence-keep "['EXP','IDA','IPI','IMP','IGI','IEP','TAS','IC']"

echo "[faz2_gene2go] wrote $OUT"
