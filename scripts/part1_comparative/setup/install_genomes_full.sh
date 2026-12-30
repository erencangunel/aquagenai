#!/bin/bash
# =====================================================================
# AQUAGENAI - Teleost Genome Downloader
# JUST RUN:  bash install_genomes_full.sh
# TOTAL SIZE: ~60 GB (20 genomes)
# Re-runnable: wget -c resumes incomplete downloads.
# =====================================================================

set -euo pipefail

DEFAULT_BASE="${AQUAGENAI_DATA_ROOT}"
GENOMES_DIR="${AQUAGENAI_GENOMES_DIR:-$DEFAULT_BASE/genomes}"
PARALLEL="${AQUAGENAI_PARALLEL_DL:-4}"


echo "=============================================================="
echo "AQUAGENAI - Teleost genome download"
echo "Target directory: $GENOMES_DIR"
echo "Parallel species: $PARALLEL"
echo "Date:             $(date)"
echo "=============================================================="

mkdir -p "$GENOMES_DIR"

# ── Genome table ──
# species_slug | assembly_accession | assembly_name | common_name
GENOMES=(
    "yellowfin_tuna|GCF_914725855.1|fThuAlb1.1|Thunnus albacares"
    "banded_archerfish|GCF_017976425.1|fToxJac2.pri|Toxotes jaculatrix"
    "boesemans_rainbowfish|GCF_017639745.1|fMelBoe1.pri|Melanotaenia boesemani"
    "mexican_tetra|GCF_023375975.1|AstMex3_surface|Astyanax mexicanus"
    "pacific_halibut|GCF_022539355.2|HSTE1.2|Hippoglossus stenolepis"
    "red_bellied_piranha|GCF_015220715.1|fPygNat1.pri|Pygocentrus nattereri"
    "copperband_butterflyfish|GCF_017976325.1|fCheRos1.pri|Chelmon rostratus"
    "southern_bluefin_tuna|GCF_910596095.1|fThuMac1.1|Thunnus maccoyii"
    "rainbow_trout|GCF_013265735.2|USDA_OmykA_1.1|Oncorhynchus mykiss"
    "barramundi_perch|GCF_001640805.2|TLL_Latcal_v3|Lates calcarifer"
    "yellowfin_seabream|GCF_904848185.1|fAcaLat1.1|Acanthopagrus latus"
    "chinese_sucker|GCF_019703515.2|UBuf_Myxa_2|Myxocyprinus asiaticus"
    "brown_marbled_grouper|GCF_011397635.1|E.fuscoguttatus.final_Chr_v1|Epinephelus fuscoguttatus"
    "giant_grouper|GCF_041903045.1|ASM4190304v1|Epinephelus lanceolatus"
    "northern_pike|GCF_011004845.1|fEsoLuc1.pri|Esox lucius"
    "blue_tilapia|GCF_013358895.1|ZZ_aureus|Oreochromis aureus"
    "european_flounder|GCF_949316205.1|fPlaFle2.1|Platichthys flesus"
    "common_dab|GCF_963576545.1|fLimLim1.1|Limanda limanda"
    "cuckoo_wrasse|GCF_963584025.1|fLabMix1.1|Labrus mixtus"
    "atlantic_bluefin_tuna|GCF_963924715.1|fThuThy2.1|Thunnus thynnus"
)

build_ftp_prefix() {
    local acc="$1"
    local name="$2"
    local num="${acc#GCF_}"
    num="${num%%.*}"
    local a="${num:0:3}" b="${num:3:3}" c="${num:6:3}"
    echo "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/${a}/${b}/${c}/${acc}_${name}"
}

download_one() {
    local slug="$1" acc="$2" name="$3" common="$4"
    local prefix="${acc}_${name}"
    local ftp_prefix
    ftp_prefix="$(build_ftp_prefix "$acc" "$name")"
    local dest="$GENOMES_DIR/$slug"
    mkdir -p "$dest"
    cd "$dest"

    echo "  [${slug}]  ${common}  (${acc})"

    for suffix in genomic.fna.gz protein.faa.gz genomic.gff.gz cds_from_genomic.fna.gz; do
        local fname="${prefix}_${suffix}"
        if [ -f "$fname" ] && [ -s "$fname" ]; then
            if gzip -t "$fname" 2>/dev/null; then
                continue
            fi
            rm -f "$fname"
        fi
        wget -q -c --tries=5 --waitretry=10 --timeout=60 \
             "${ftp_prefix}/${fname}" \
             || echo "    WARN: failed to download ${fname}"
    done

    # Additional files
    wget -q -c --tries=3 "${ftp_prefix}/md5checksums.txt" || true
    wget -q -c --tries=3 "${ftp_prefix}/${prefix}_assembly_report.txt" || true
    wget -q -c --tries=3 "${ftp_prefix}/${prefix}_assembly_stats.txt" || true
    wget -q -c --tries=3 "${ftp_prefix}/${prefix}_feature_count.txt.gz" || true
    wget -q -c --tries=3 "${ftp_prefix}/${prefix}_translated_cds.faa.gz" || true

    echo "    [${slug}] done."
}

export -f download_one build_ftp_prefix
export GENOMES_DIR

if command -v parallel >/dev/null 2>&1; then
    echo ">>> Running with GNU parallel (-j $PARALLEL)"
    # set +e around parallel to prevent one failed download from killing the whole script
    set +e
    printf '%s\n' "${GENOMES[@]}" | \
        parallel -j "$PARALLEL" --colsep '\|' download_one {1} {2} {3} {4}
    set -e
else
    echo ">>> GNU parallel not available, running sequentially"
    for row in "${GENOMES[@]}"; do
        IFS='|' read -r slug acc name common <<<"$row"
        download_one "$slug" "$acc" "$name" "$common"
    done
fi

# ── MD5 verification ──
echo ""
echo ">>> Verifying MD5 checksums"
verification_errors=0
for row in "${GENOMES[@]}"; do
    IFS='|' read -r slug acc name _ <<<"$row"
    local_dir="$GENOMES_DIR/$slug"
    md5file="$local_dir/md5checksums.txt"
    prefix="${acc}_${name}"
    if [ ! -f "$md5file" ]; then
        echo "    [${slug}] no md5checksums.txt, skipping"
        continue
    fi
    ( cd "$local_dir" && \
      grep -E "${prefix}_(genomic\.fna\.gz|protein\.faa\.gz|genomic\.gff\.gz|cds_from_genomic\.fna\.gz)$" md5checksums.txt \
      | sed 's|\./||' \
      | md5sum -c --quiet 2>&1 ) \
      || { echo "    [${slug}] MD5 FAILED"; verification_errors=$((verification_errors+1)); }
done

# ── Summary ──
echo ""
echo "=============================================================="
echo "GENOME DOWNLOAD SUMMARY"
echo "=============================================================="
total_size=$(du -sh "$GENOMES_DIR" 2>/dev/null | cut -f1)
species_count=$(find "$GENOMES_DIR" -maxdepth 1 -mindepth 1 -type d | wc -l)
file_count=$(find "$GENOMES_DIR" -type f -name "*.gz" | wc -l)

echo "Species directories: $species_count / 20 expected"
echo "Compressed files:    $file_count / 80 expected (4 per species)"
echo "Total size:          $total_size"

if [ "$verification_errors" -gt 0 ]; then
    echo "WARNING: $verification_errors species had MD5 errors. Re-run the script."
else
    echo "All downloaded files passed MD5 verification."
fi

echo ""
echo "export AQUAGENAI_GENOMES_DIR=$GENOMES_DIR"
echo "=============================================================="
