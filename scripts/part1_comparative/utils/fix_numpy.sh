#!/bin/bash
#SBATCH --job-name=fix_numpy
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS_DEBUG
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=00:15:00
#SBATCH --output=logs/fix_numpy_%j.out
#SBATCH --error=logs/fix_numpy_%j.err
set -x
source ${AQUAGENAI_WORK_ROOT}/config.sh
BIO=${BIO_ENV}/lib/python3.11/site-packages
ML=${ML_ENV}/lib/python3.11/site-packages
# yarım numpy'ı temizle, temiz kopya
rm -rf $BIO/numpy
cp -a $ML/numpy $BIO/
cp -a $ML/numpy.libs $BIO/ 2>/dev/null || true
cp -a $ML/numpy-1.26.4.dist-info $BIO/
echo "=== dist-info kontrol ==="
ls -d $BIO/numpy-*.dist-info
# import testi (compute node)
module load "$MINIFORGE_MODULE"
conda activate "$BIO_ENV"
python -c "import numpy; print('numpy', numpy.__version__); import scipy; print('scipy', scipy.__version__); from scipy.optimize import curve_fit; print('scipy.optimize OK')"
echo "=== orthofinder --help ==="
orthofinder --help 2>&1 | head -3
