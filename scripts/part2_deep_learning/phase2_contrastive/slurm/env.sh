#!/bin/bash
# Phase 2 environment. Reads Phase 1; writes only under this Phase 2 tree.
# ACC memory is 8 GB per requested CPU. Do not pass --mem.

ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
cd "$ROOT"
GPU_ENV="${GPU_ENV:?set GPU_ENV (see config.example.yaml: software.gpu_env)}"
if [ ! -x "$GPU_ENV/bin/python" ]; then
  echo "missing $GPU_ENV/bin/python" >&2
  exit 1
fi
export PATH="$GPU_ENV/bin:$PATH"
export PYTHONPATH="$ROOT/scripts${PYTHONPATH:+:$PYTHONPATH}"
export XDG_CACHE_HOME="$ROOT/.cache"
export HF_HOME="$ROOT/.cache/huggingface"
export TRANSFORMERS_OFFLINE="${TRANSFORMERS_OFFLINE:-1}"
export HF_HUB_OFFLINE="${HF_HUB_OFFLINE:-1}"
export MPLBACKEND=Agg
export PYTHONUNBUFFERED=1
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-8}"
export MKL_NUM_THREADS="$OMP_NUM_THREADS"
export OPENBLAS_NUM_THREADS="$OMP_NUM_THREADS"
mkdir -p "$ROOT/logs" "$ROOT/work/manifests" "$ROOT/work/text" "$ROOT/work/labels" \
  "$ROOT/work/models" "$ROOT/work/predictions" "$ROOT/work/scores" "$ROOT/results/figures" \
  "$HF_HOME"
