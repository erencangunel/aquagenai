#!/bin/bash
#SBATCH --job-name=check_ips
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=00:30:00
#SBATCH --output=logs/check_ips_%j.out
#SBATCH --error=logs/check_ips_%j.err

set -euo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh

echo "=== TOPLAM ==="
expected=$(awk 'NR>1' $RESULTS/manifests/chunks.tsv | wc -l)
actual=$(find $RESULTS/annotations/interpro -name "chunk_*.tsv" | wc -l)
echo "Beklenen: $expected  Mevcut: $actual"

echo ""
echo "=== EKSIK CHUNK'LAR ==="
missing=0
while IFS=$'\t' read -r tid sp cid chunk _; do
    [[ "$tid" == "task_id" ]] && continue
    tsv="$RESULTS/annotations/interpro/$sp/chunk_${cid}.tsv"
    if [[ ! -f "$tsv" ]]; then
        echo "  EKSIK task=$tid $sp/chunk_$cid"
        ((missing++)) || true
    fi
done < $RESULTS/manifests/chunks.tsv
[[ $missing -eq 0 ]] && echo "  Yok"

echo ""
echo "=== BOŞ DOSYALAR ==="
empty=$(find $RESULTS/annotations/interpro -name "chunk_*.tsv" -empty)
[[ -z "$empty" ]] && echo "  Yok" || echo "$empty"

echo ""
echo "=== BOZUK SATIRLAR (<11 kolon) ==="
result=$(find $RESULTS/annotations/interpro -name "chunk_*.tsv" | \
  xargs -P$SLURM_CPUS_PER_TASK awk -F'\t' 'NF<11{print FILENAME; nextfile}')
[[ -z "$result" ]] && echo "  Yok" || echo "$result"

echo ""
echo "=== DUPLICATE SATIRLAR ==="
result=$(find $RESULTS/annotations/interpro -name "chunk_*.tsv" | \
  xargs -P$SLURM_CPUS_PER_TASK awk 'seen[$0]++{print FILENAME; nextfile}')
[[ -z "$result" ]] && echo "  Yok" || echo "$result"

echo ""
echo "=== TAMAMLANDI ==="
