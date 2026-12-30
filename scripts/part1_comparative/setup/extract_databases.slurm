#!/bin/bash
#SBATCH --job-name=extract_dbs
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --output=${AQUAGENAI_DATA_ROOT}/logs/extract_dbs_%j.out
#SBATCH --error=${AQUAGENAI_DATA_ROOT}/logs/extract_dbs_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --partition=long

DB_DIR="${AQUAGENAI_DATA_ROOT}/databases"
mkdir -p ${AQUAGENAI_DATA_ROOT}/logs

# ── 1. eggNOG: gunzip eggnog.db.gz ───────────────────────────────────
echo "[$(date)] eggNOG: extracting eggnog.db.gz..."
cd "$DB_DIR/eggnog"

if [ -f eggnog.db ]; then
    echo "[SKIP] eggnog.db already exists."
else
    gunzip -v eggnog.db.gz
    echo "[OK] eggnog.db ready."
fi

# ── 2. InterProScan: extract tar.gz ──────────────────────────────────
echo "[$(date)] InterProScan: extracting tar.gz..."
cd "$DB_DIR/interproscan"

if [ -d interproscan-5.68-100.0 ]; then
    echo "[SKIP] interproscan-5.68-100.0 already extracted."
else
    tar -xzf interproscan-5.68-100.0-64-bit.tar.gz
    echo "[OK] interproscan-5.68-100.0 ready."
fi

echo "[$(date)] Done."
