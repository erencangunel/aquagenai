#!/bin/bash
#SBATCH --job-name=faz2_meta
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=12:00:00
#SBATCH --chdir=${AQUAGENAI_WORK_ROOT}
#SBATCH --output=${AQUAGENAI_WORK_ROOT}/logs/faz2_meta_%j.out
#SBATCH --error=${AQUAGENAI_WORK_ROOT}/logs/faz2_meta_%j.err

set -euo pipefail
set -x

echo "[faz2_meta] hostname=$(hostname)"
echo "[faz2_meta] pwd=$(pwd)"
echo "[faz2_meta] start=$(date)"

source "${AQUAGENAI_WORK_ROOT}/config.sh"
module load "$MINIFORGE_MODULE"
conda activate "$BIO_ENV"

if ! python -c "import pandas" >/dev/null 2>&1; then
    echo "[faz2_meta] BIO_ENV icinde pandas yok; ML_ENV deneniyor: $ML_ENV"
    conda activate "$ML_ENV"
fi

python -c "import pandas" >/dev/null 2>&1 || {
    echo "[faz2_meta] ERR: pandas bulunamadi. BIO_ENV veya ML_ENV icine pandas kurulu olmali." >&2
    exit 1
}

SCRIPT="$PYTHON_DIR/build_protein_meta_table_specieswise.py"
OUT_DIR="$RESULTS/tables/protein_meta"
PFAM_DAT="$INTERPRO_HOME/data/pfam/37.0/pfam_a.dat"
# Mapping dosyasi OUT_DIR DISINDA — Python script out_dir'i siliyor
PFAM_MAP="$RESULTS/tables/pfam_id2name.tsv"

mkdir -p "$OUT_DIR" "$RESULTS/tables" "$RESULTS/reports" "$LOGS"

# Pfam ID -> Name mapping olustur
if [[ -f "$PFAM_DAT" && ! -s "$PFAM_MAP" ]]; then
    echo "[faz2_meta] Pfam mapping olusturuluyor: $PFAM_MAP"
    awk '
      /^#=GF ID/ { id=$3 }
      /^#=GF AC/ { ac=$3; sub(/\..*/,"",ac); print ac"\t"id }
    ' "$PFAM_DAT" > "$PFAM_MAP"
    echo "[faz2_meta] $(wc -l < $PFAM_MAP) kayit"
fi

echo "[faz2_meta] script=$SCRIPT"
echo "[faz2_meta] results=$RESULTS"

python "$SCRIPT" \
    --results "$RESULTS" \
    --proteins-dir "$RESULTS/proteins" \
    --eggnog-dir "$RESULTS/annotations/eggnog" \
    --diamond-dir "$RESULTS/annotations/diamond" \
    --interpro-dir "$RESULTS/annotations/interpro" \
    --out-dir "$OUT_DIR" \
    --pfam-map "$PFAM_MAP"

echo "[faz2_meta] done=$(date)"
echo "[faz2_meta] ana tablo: $OUT_DIR/protein_meta_table.tsv.gz"
echo "[faz2_meta] ozet: $RESULTS/reports/annotation_summary_by_species.tsv"
