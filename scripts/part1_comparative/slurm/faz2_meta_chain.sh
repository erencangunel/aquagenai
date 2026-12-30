#!/bin/bash
#SBATCH --job-name=faz2_meta_chain
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=01:30:00
#SBATCH --output=logs/faz2_meta_chain_%j.out
#SBATCH --error=logs/faz2_meta_chain_%j.err

set -eo pipefail
set -x
source ${AQUAGENAI_WORK_ROOT}/config.sh
mkdir -p logs
PY=${ML_ENV}/bin/python
PYDIR=${AQUAGENAI_WORK_ROOT}/python
D=$RESULTS/tables/protein_meta

# yanlış v3->base symlink'i kaldır (varsa)
[[ -L $D/protein_meta_table_v3.tsv.gz ]] && rm -f $D/protein_meta_table_v3.tsv.gz

echo "[chain] === base -> v2 (signalp) ==="
$PY $PYDIR/signalp.py
echo "[chain] === v2 -> v3 (gene_id) ==="
$PY $PYDIR/merge_gene_id_to_meta.py
echo "[chain] === v3 -> v4 (eggnog) ==="
$PY $PYDIR/merge_eggnog_to_meta.py
echo "[chain] === v4 -> v5 (interpro_go) ==="
$PY $PYDIR/merge_interpro_go.py
echo "[chain] === v5 -> v6 (go_patch) ==="
$PY $PYDIR/patch_go_coverage.py

echo "[chain] === DONE, kolon kontrolü ==="
for v in v2 v3 v4 v5 v6; do
  n=$(zcat $D/protein_meta_table_$v.tsv.gz | head -1 | tr '\t' '\n' | wc -l)
  echo "[chain] $v kolon sayısı: $n"
done
echo "[chain] v6 gene/signal kolonları:"
zcat $D/protein_meta_table_v6.tsv.gz | head -1 | tr '\t' '\n' | grep -niE "gene_id|gene_symbol|product|signal" || echo "  EKSIK!"
