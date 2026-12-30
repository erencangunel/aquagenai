#!/bin/bash
# Shared environment for jobs submitted from the esm_annot directory.
# Memory on ACC is 8 GB per requested CPU. Do not pass --mem.

ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
cd "$ROOT"
# The cluster blocks outbound downloads, so this job uses the existing project
# env (torch 2.6+cu124, fair-esm 2.0.0). Extra pure-Python packages live in pydeps.
GPU_ENV="${GPU_ENV:?set GPU_ENV (see config.example.yaml: software.gpu_env)}"
if [ ! -x "$GPU_ENV/bin/python" ]; then
  echo "missing $GPU_ENV/bin/python" >&2
  exit 1
fi
export PATH="$GPU_ENV/bin:$PATH"
export PYTHONPATH="$ROOT/pydeps${PYTHONPATH:+:$PYTHONPATH}"
export TORCH_HOME="$ROOT/.cache/torch"
export XDG_CACHE_HOME="$ROOT/.cache"
export MPLBACKEND=Agg
export PYTHONUNBUFFERED=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
mkdir -p "$TORCH_HOME" "$ROOT/logs" "$ROOT/work" "$ROOT/results" \
  "$ROOT/work/emb" "$ROOT/work/preds" "$ROOT/work/models" \
  "$ROOT/work/labels" "$ROOT/work/index" "$ROOT/work/split" \
  "$ROOT/results/figures"
