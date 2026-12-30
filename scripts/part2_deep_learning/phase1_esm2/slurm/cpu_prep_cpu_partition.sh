#!/bin/bash
# Next full run only. Submit this from an esm_annot tree on the CPU-capable account.
# Use this variant when the account may submit to a CPU partition; the GPU-only account cannot.
# Do not pass --mem. GPP assigns memory from the CPU count.
#SBATCH --job-name=esm2prep23
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --cpus-per-task=16
#SBATCH --time=06:00:00
#SBATCH --output=logs/cpu_prep_cpu_%j.out

set -euo pipefail
ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
cd "$ROOT"
# aquagenai-ml has pandas, pyarrow, and scikit-learn. goatools is not in that
# env. Put a goatools install on PYTHONPATH before the next full run.
# The the GPU account env.sh path is not readable from this account.
ML=${ML_ENV}
if [ ! -x "$ML/bin/python" ]; then
  echo "missing $ML/bin/python" >&2
  exit 1
fi
export PATH="$ML/bin:$PATH"
export PYTHONPATH="$ROOT/pydeps${PYTHONPATH:+:$PYTHONPATH}"
python -c "import goatools, sklearn, pandas, pyarrow" || {
  echo "the CPU-capable account prep needs goatools on PYTHONPATH ($ROOT/pydeps) plus aquagenai-ml" >&2
  exit 1
}
export PYTHONUNBUFFERED=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-16}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-16}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK:-16}"
export MPLBACKEND=Agg
mkdir -p "$ROOT/logs" "$ROOT/work/index" "$ROOT/work/split" "$ROOT/work/labels" "$ROOT/results"
python -u scripts/00_inspect.py
python -u scripts/01_build_index.py
python -u scripts/03_split.py
python -u scripts/04_make_labels.py
