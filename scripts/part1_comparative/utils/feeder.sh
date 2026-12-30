#!/bin/bash
#SBATCH --job-name=feeder
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:10:00
#SBATCH --output=logs/feeder_%j.out
#SBATCH --error=logs/feeder_%j.err
set -uo pipefail
cd ${AQUAGENAI_WORK_ROOT}/scripts
# eksikleri gönder
OUT=$(bash resubmit_missing.sh 2>/dev/null)
echo "$OUT"
# toplam eksik kaldı mı?
REM=$(echo "$OUT" | grep -oE 'eksik=[0-9]+' | grep -oE '[0-9]+' | paste -sd+ - | bc)
echo "TOPLAM_EKSIK=$REM"
if [[ "${REM:-0}" -gt 0 ]]; then
  # 8 dk sonra kendini tekrar çalıştır
  sbatch --begin=now+8minutes feeder.sh >/dev/null 2>&1 && echo "RESCHEDULED"
else
  echo "TUM ANNOTATION BITTI — feeder duruyor"
fi
