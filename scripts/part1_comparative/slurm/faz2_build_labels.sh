#!/bin/bash
# =====================================================================
# FAZ 2 — BUILD GOLD STANDARD LABELS
# =====================================================================
# Girdi : gene2go.parquet          (FAZ 2 parse)
#         goa_uniprot.parquet      (FAZ 2 parse)
#         diamond/{species}.swissprot.tsv  (FAZ 1 DIAMOND)
#         genomes/{species}/*_genomic.gff.gz   (protein -> GeneID mapping)
#         go-basic.obo                         (ontology — ileride ancestor propagation)
# Cikis : $RESULTS/labels/gold_standard.parquet
#         (protein_id, species, gene_id, uniprot, go_terms, n_terms)
#
# Iki yoldan etiket cikarma:
#   1. GFF attribute'larinda GeneID varsa: gene2go'dan direkt
#   2. Yoksa: DIAMOND best-hit UniProt ID -> GOA'dan aktarim
# Az ornekli GO terimleri (<min_per_term) elenir.
#
# Paralelizm : tek job (python icinde tum turleri doner)
# Bagimlilik : FAZ 1 DIAMOND (tum 20 tur)  + FAZ 2 parse
# =====================================================================

#SBATCH --job-name=faz2_labels
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=01:00:00
#SBATCH --output=logs/faz2_labels_%j.out
#SBATCH --error=logs/faz2_labels_%j.err

set -euo pipefail
source "${AQUAGENAI_WORK_ROOT}/config.sh"
conda activate "$ML_ENV"

OUT=$RESULTS/labels/gold_standard.parquet
mkdir -p "$(dirname $OUT)"

# Tur listesini Python'un kabul edecegi liste string'ine cevir
SPECIES_PY=$(awk 'NF{printf "%s\"%s\"", (NR>1?",":""), $0} END{print ""}' "$SPECIES_FILE")
SPECIES_PY="[$SPECIES_PY]"

echo "[faz2_labels] building gold standard for $(wc -l < $SPECIES_FILE) species"

python "$PYTHON_DIR/build_labels.py" \
    --gene2go    "$RESULTS/labels/gene2go.parquet" \
    --goa        "$RESULTS/labels/goa_uniprot.parquet" \
    --diamond-dir "$RESULTS/annotations/diamond" \
    --genomes-dir "$GENOMES_DIR" \
    --species    "$SPECIES_PY" \
    --go-obo     "$GO_OBO" \
    --min-per-term 30 \
    --output     "$OUT"

echo "[faz2_labels] wrote $OUT"
