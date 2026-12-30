#!/bin/bash
#SBATCH --job-name=clean_temp
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:15:00
#SBATCH --output=logs/clean_temp_%j.out
#SBATCH --error=logs/clean_temp_%j.err
set -x
T=${AQUAGENAI_WORK_ROOT}/scripts/temp
echo "SİLMEDEN ÖNCE:"; du -sh $T
# sadece IPS scratch desenindeki dizinleri sil (güvenlik: {node}_{tarih}_{zaman}_{rand})
find $T -maxdepth 1 -mindepth 1 -type d -regextype posix-extended \
  -regex '.*/gs[0-9]+r[0-9]+b[0-9]+_202[0-9]+_[0-9]+_[a-z0-9]+' -exec rm -rf {} +
echo "SİLDİKTEN SONRA:"; du -sh $T; ls $T | wc -l
