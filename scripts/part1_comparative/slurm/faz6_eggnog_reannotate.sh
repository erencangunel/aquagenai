#!/bin/bash
#SBATCH --job-name=eggnog_reannot
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=logs/eggnog_reannot_%j.out
#SBATCH --error=logs/eggnog_reannot_%j.err

# eggNOG re-annotation: DIAMOND atla, sadece GO atamasini tekrar yap.
# --go_evidence all → IEA dahil tum GO kaniti → %60-80 coverage bekleniyor.
# Seed orthologs (DIAMOND sonuclari) zaten chunk'larda mevcut.

set -euo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh
mkdir -p logs

CHUNK_DIR=$RESULTS/annotations/eggnog
OUT_DIR=$RESULTS/annotations/eggnog_all
mkdir -p "$OUT_DIR"

module load "$MINIFORGE_MODULE"
set +u
conda activate "${EGGNOG_ENV:-$BIO_ENV}"
set -u
module load "$EGGNOG_MODULE"

echo "[reannot] === eggNOG RE-ANNOTATION START $(date) ==="
echo "[reannot] emapper: $(emapper.py --version 2>&1 | head -1 || true)"
echo ""

SPECIES=(
    atlantic_bluefin_tuna
    banded_archerfish
    barramundi_perch
    blue_tilapia
    boesemans_rainbowfish
    brown_marbled_grouper
    chinese_sucker
    common_dab
    copperband_butterflyfish
    cuckoo_wrasse
    european_flounder
    giant_grouper
    mexican_tetra
    northern_pike
    pacific_halibut
    rainbow_trout
    red_bellied_piranha
    southern_bluefin_tuna
    yellowfin_seabream
    yellowfin_tuna
)

for sp in "${SPECIES[@]}"; do
    echo "[reannot] === $sp ==="

    sp_chunk_dir="$CHUNK_DIR/$sp"
    merged_seeds="$OUT_DIR/${sp}.emapper.seed_orthologs"
    sp_out="$OUT_DIR/$sp"

    # 1. Chunk seed_orthologs'lari birlestir (header'i bir kez al)
    if [[ ! -f "$merged_seeds" ]]; then
        echo "[reannot] seed_orthologs merge ediliyor..."
        first=1
        for f in "$sp_chunk_dir"/chunk_*.faa.emapper.seed_orthologs; do
            if [[ $first -eq 1 ]]; then
                cat "$f" > "$merged_seeds"
                first=0
            else
                grep -v '^#' "$f" >> "$merged_seeds"
            fi
        done
        n_seeds=$(grep -v '^#' "$merged_seeds" | wc -l)
        echo "[reannot] $n_seeds seed ortholog birlestirildi"
    else
        echo "[reannot] merged seed_orthologs mevcut, atlandi"
    fi

    # 2. Re-annotate (DIAMOND yok, sadece GO atama)
    echo "[reannot] annotation baslatiliyor (go_evidence=all)..."
    emapper.py \
        --annotate_hits_table "$merged_seeds" \
        --data_dir "$EGGNOG_DATA" \
        --output "$sp" \
        --output_dir "$OUT_DIR" \
        --go_evidence all \
        --target_orthologs all \
        --tax_scope 7898 \
        --cpu "$SLURM_CPUS_PER_TASK" \
        --override

    # GO coverage hizli kontrol
    ann="$OUT_DIR/${sp}.emapper.annotations"
    if [[ -f "$ann" ]]; then
        total=$(grep -v '^#' "$ann" | wc -l)
        with_go=$(grep -v '^#' "$ann" | awk -F'\t' '$10 != "-" && $10 != ""' | wc -l)
        pct=$(awk "BEGIN{printf \"%.0f\", 100*$with_go/$total}")
        echo "[reannot] $sp: GO=$with_go/$total (%$pct)"
    fi
    echo ""
done

echo "[reannot] === DONE $(date) ==="
echo ""
echo "[reannot] SIRADAKI ADIM:"
echo "[reannot]   python merge_eggnog_to_meta.py   (v4 meta tablosunu guncelle)"
echo "[reannot]   Script'te EGGNOG_DIR'i eggnog_all olarak degistir."
