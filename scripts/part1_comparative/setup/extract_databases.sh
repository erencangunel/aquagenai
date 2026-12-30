#!/bin/bash
#SBATCH --job-name=extract_dbs
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=12:00:00
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null

DB_DIR="${AQUAGENAI_DATA_ROOT}/databases"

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
