#!/bin/bash
# =====================================================================
# FAZ 1.5 — Protein → Gene Mapping (NCBI RefSeq formati)
# =====================================================================
# Girdi : $GENOMES/{species}/GCF_*_translated_cds.faa.gz
# Cikis : $RESULTS/tables/protein_gene_map/{species}.tsv
#
# NCBI translated_cds header format:
#   >lcl|NC_xxx_prot_XP_xxxxxxxx_1 [gene=SYMBOL] [db_xref=GeneID:NNNN]
#       [protein=...] [protein_id=XP_xxxxxxxx.N] [location=...]
#
# Cikti TSV kolonlari:
#   protein_id    gene_id    gene_symbol    protein_length    product
#
# Versiyon eki (.1, .2) silinir.
# gene_id = NCBI Gene ID (numerik) — isoformlari ayni gen altinda toplar
# =====================================================================

#SBATCH --job-name=faz1_5_protein_gene_map
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=00:30:00
#SBATCH --output=logs/faz1_5_protein_gene_map_%j.out
#SBATCH --error=logs/faz1_5_protein_gene_map_%j.err

set -euo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh

OUT_DIR=$RESULTS/tables/protein_gene_map
mkdir -p "$OUT_DIR" logs

# $GENOMES set degilse fallback
GENOMES_DIR="${GENOMES:-${AQUAGENAI_DATA_ROOT}/genomes}"

SPECIES_LIST="${AQUAGENAI_WORK_ROOT}/species.txt"
if [[ ! -f "$SPECIES_LIST" ]]; then
    echo "[map] ERR: $SPECIES_LIST yok"
    exit 1
fi

total_proteins=0
total_with_gene=0
total_unique_genes=0

while IFS= read -r species; do
    [[ -z "$species" ]] && continue

    # NCBI translated_cds dosyasini bul
    src=$(ls "$GENOMES_DIR/$species/"*_translated_cds.faa.gz 2>/dev/null | head -1)

    if [[ -z "$src" ]]; then
        echo "[map] WARN: $species icin translated_cds bulunamadi: $GENOMES_DIR/$species/"
        continue
    fi

    out="$OUT_DIR/$species.tsv"
    echo "[map] $species  ←  $(basename $src)"

    zcat "$src" | awk '
        BEGIN {
            OFS = "\t"
            print "protein_id", "gene_id", "gene_symbol", "protein_length", "product"
        }
        /^>/ {
            if (pid != "") {
                print pid, gid, gsym, len, prod
            }
            pid = ""; gid = ""; gsym = ""; len = 0; prod = ""

            line = $0

            # [protein_id=XP_xxxxxx.N]
            if (match(line, /\[protein_id=[^]]+\]/)) {
                pid = substr(line, RSTART+12, RLENGTH-13)
                sub(/\.[0-9]+$/, "", pid)
            }

            # [db_xref=GeneID:NNN]  → numerik gen ID
            if (match(line, /\[db_xref=GeneID:[0-9]+\]/)) {
                gid = substr(line, RSTART+16, RLENGTH-17)
            }

            # [gene=SYMBOL]
            if (match(line, /\[gene=[^]]+\]/)) {
                gsym = substr(line, RSTART+6, RLENGTH-7)
            }

            # [protein=PRODUCT NAME]  (boslukla bitirebilir, RLENGTH degisken)
            if (match(line, /\[protein=[^]]+\]/)) {
                prod = substr(line, RSTART+9, RLENGTH-10)
            }

            next
        }
        {
            gsub(/\*/, "")
            len += length($0)
        }
        END {
            if (pid != "") {
                print pid, gid, gsym, len, prod
            }
        }
    ' > "$out"

    n=$(($(wc -l < "$out") - 1))
    n_with_gene=$(awk -F'\t' 'NR>1 && $2!="" {c++} END {print c+0}' "$out")
    n_unique_genes=$(awk -F'\t' 'NR>1 && $2!="" {print $2}' "$out" | sort -u | wc -l)

    echo "[map]   protein=$n  gene_id'li=$n_with_gene  unique_genes=$n_unique_genes  isoform/gene=$(awk -v p=$n_with_gene -v g=$n_unique_genes 'BEGIN{if(g>0) printf "%.2f", p/g; else print "0"}')"

    total_proteins=$((total_proteins + n))
    total_with_gene=$((total_with_gene + n_with_gene))
    total_unique_genes=$((total_unique_genes + n_unique_genes))

done < "$SPECIES_LIST"

echo ""
echo "[map] === GENEL OZET ==="
echo "[map]   Toplam protein     : $total_proteins"
echo "[map]   gene_id atanmis    : $total_with_gene"
echo "[map]   Eksik gene_id      : $((total_proteins - total_with_gene))"
echo "[map]   Toplam unique gen  : $total_unique_genes"
echo "[map] Output dir: $OUT_DIR"
