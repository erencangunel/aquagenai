#!/bin/bash
# =====================================================================
# FAZ 1 — INTERPROSCAN
# =====================================================================
# Girdi : manifest.tsv satirindaki chunk FASTA
# Cikis : $RESULTS/annotations/interpro/{species}/chunk_{id}.tsv
#
# Uygulamalar: Pfam, SMART, PANTHER, SUPERFAMILY, Gene3D, CDD, PRINTS,
#              ProSiteProfiles. --goterms ile GO aktarimi zaten cikiyor.
#
# NOT: InterProScan pipeline icinde en YAVAS tool. Chunk basina
#      1-4 saat mumkun. --disable-precalc HPC'de internet yoksa sart.
#
# Paralelizm : SLURM array — manifest satiri basina 1 task
# Bagimlilik : faz1_chunk + faz1_manifest
# =====================================================================

#SBATCH --job-name=faz1_ips
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00
#SBATCH --output=logs/faz1_ips_%A_%a.out
#SBATCH --error=logs/faz1_ips_%A_%a.err

set -euo pipefail
source "${AQUAGENAI_WORK_ROOT}/config.sh"
module load $MINIFORGE_MODULE
conda activate "$BIO_ENV"

MANIFEST=$RESULTS/manifests/chunks.tsv
LINE=$(awk -v t="$SLURM_ARRAY_TASK_ID" -F'\t' 'NR>1 && $1==t' "$MANIFEST")
[[ -z "$LINE" ]] && { echo "ERR: task_id=$SLURM_ARRAY_TASK_ID manifest'te yok"; exit 1; }

SPECIES=$(echo "$LINE" | cut -f2)
CID=$(echo "$LINE"     | cut -f3)
CHUNK=$(echo "$LINE"   | cut -f4)
OUT_DIR=$RESULTS/annotations/interpro/$SPECIES
OUT=$OUT_DIR/chunk_${CID}.tsv
TMP=$SCRATCH/ips/$SPECIES/chunk_${CID}

mkdir -p "$OUT_DIR" "$TMP"
echo "[faz1_ips] species=$SPECIES chunk=$CID"

"$INTERPRO_HOME/interproscan.sh" \
    -i "$CHUNK" \
    -f tsv \
    -o "$OUT" \
    -appl "Pfam,SMART,PANTHER,SUPERFAMILY,Gene3D,CDD,PRINTS,ProSiteProfiles,ProSitePatterns,MobiDBLite,Coils"
    -cpu $SLURM_CPUS_PER_TASK \
    -T "$TMP" \
    --goterms --pathways --disable-precalc --iprlookup

rm -rf "$TMP"
echo "[faz1_ips] species=$SPECIES chunk=$CID rows=$(wc -l < $OUT) done"
