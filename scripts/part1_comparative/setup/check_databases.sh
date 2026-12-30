#!/bin/bash
# =====================================================================
# check_databases.sh — Hangi veritabanları kuruldu, hangisi eksik?
# Kullanım: bash check_databases.sh
# =====================================================================

DB_DIR="${AQUAGENAI_DB_DIR:-${AQUAGENAI_DATA_ROOT}/databases}"
MODEL_DIR="${AQUAGENAI_MODEL_DIR:-${AQUAGENAI_DATA_ROOT}/models}"
IPR_VERSION="${AQUAGENAI_IPR_VERSION:-5.68-100.0}"
PANTHER_VERSION="${AQUAGENAI_PANTHER_VERSION:-18.0}"

GREEN='\033[0;32m'
RED='\033[0;31m'
YELLOW='\033[1;33m'
NC='\033[0m'

ok()   { echo -e "  ${GREEN}[OK]${NC}    $1"; }
fail() { echo -e "  ${RED}[MISSING]${NC} $1"; FAILED=$((FAILED+1)); }
warn() { echo -e "  ${YELLOW}[WARN]${NC}  $1"; }

FAILED=0

echo "=============================================================="
echo "AquaGenAI — Database Installation Check"
echo "DB_DIR:    $DB_DIR"
echo "MODEL_DIR: $MODEL_DIR"
echo "Date:      $(date)"
echo "=============================================================="

# ── 1. Pfam ──────────────────────────────────────────────────────
echo ""
echo "[ 1/16 ] Pfam"
[ -f "$DB_DIR/pfam/Pfam-A.hmm.h3m" ] \
    && ok "Pfam-A.hmm.h3m (hmmpress tamamlandı)" \
    || fail "Pfam-A.hmm.h3m yok → Pfam kurulmamış/hmmpress çalışmamış"
[ -f "$DB_DIR/pfam/Pfam-A.hmm" ]     && ok "Pfam-A.hmm" || warn "Pfam-A.hmm yok (gz henüz açılmamış olabilir)"

# ── 2. Pfam2GO ───────────────────────────────────────────────────
echo ""
echo "[ 2/16 ] Pfam2GO + InterPro2GO + EC2GO"
[ -f "$DB_DIR/pfam2go/pfam2go" ]     && ok "pfam2go"     || fail "pfam2go yok"
[ -f "$DB_DIR/pfam2go/interpro2go" ] && ok "interpro2go" || fail "interpro2go yok"
[ -f "$DB_DIR/pfam2go/ec2go" ]       && ok "ec2go"       || fail "ec2go yok"

# ── 3. Rfam ──────────────────────────────────────────────────────
echo ""
echo "[ 3/16 ] Rfam"
[ -f "$DB_DIR/rfam/Rfam.cm.i1m" ] \
    && ok "Rfam.cm.i1m (cmpress tamamlandı)" \
    || fail "Rfam.cm.i1m yok → Rfam kurulmamış/cmpress çalışmamış"
[ -f "$DB_DIR/rfam/Rfam.cm" ] && ok "Rfam.cm" || warn "Rfam.cm yok"

# ── 4. Swiss-Prot / DIAMOND ──────────────────────────────────────
echo ""
echo "[ 4/16 ] Swiss-Prot + DIAMOND"
[ -f "$DB_DIR/uniprot/swissprot.dmnd" ] \
    && ok "swissprot.dmnd (diamond makedb tamamlandı)" \
    || fail "swissprot.dmnd yok → Swiss-Prot kurulmamış"
[ -f "$DB_DIR/uniprot/uniprot_sprot.fasta.gz" ] && ok "uniprot_sprot.fasta.gz" || warn "uniprot_sprot.fasta.gz yok"

# ── 5. eggNOG ────────────────────────────────────────────────────
echo ""
echo "[ 5/16 ] eggNOG (~50 GB — en büyük)"
[ -f "$DB_DIR/eggnog/eggnog.db" ] \
    && ok "eggnog.db" \
    || fail "eggnog.db yok → eggNOG kurulmamış (en uzun süren adım)"
[ -f "$DB_DIR/eggnog/eggnog_proteins.dmnd" ] && ok "eggnog_proteins.dmnd" || warn "eggnog_proteins.dmnd yok"

# ── 6. GO ────────────────────────────────────────────────────────
echo ""
echo "[ 6/16 ] GO Ontology"
[ -f "$DB_DIR/go/go-basic.obo" ] && ok "go-basic.obo" || fail "go-basic.obo yok"
[ -f "$DB_DIR/go/go.obo" ]       && ok "go.obo"       || fail "go.obo yok"

# ── 7. NCBI ──────────────────────────────────────────────────────
echo ""
echo "[ 7/16 ] NCBI mapping files"
for f in gene2go.gz gene2refseq.gz gene_info.gz gene2ensembl.gz gene_orthologs.gz gene2pubmed.gz; do
    [ -f "$DB_DIR/ncbi/$f" ] && ok "$f" || fail "ncbi/$f yok"
done

# ── 8. Taxonomy ──────────────────────────────────────────────────
echo ""
echo "[ 8/16 ] NCBI Taxonomy"
[ -f "$DB_DIR/taxonomy/names.dmp" ]  && ok "names.dmp"  || fail "names.dmp yok → taxdump açılmamış"
[ -f "$DB_DIR/taxonomy/nodes.dmp" ]  && ok "nodes.dmp"  || fail "nodes.dmp yok"
[ -f "$HOME/.taxonkit/names.dmp" ]   && ok "~/.taxonkit/names.dmp kopyalandı" || warn "~/.taxonkit/names.dmp yok"

# ── 9. ESM-2 modelleri ───────────────────────────────────────────
echo ""
echo "[ 9/16 ] ESM-2 HuggingFace modelleri"
HF="$MODEL_DIR/huggingface/hub"
for model_slug in "models--facebook--esm2_t33_650M_UR50D" "models--facebook--esm2_t12_35M_UR50D" "models--facebook--esm2_t6_8M_UR50D"; do
    [ -d "$HF/$model_slug" ] \
        && ok "$model_slug" \
        || warn "$model_slug yok (HuggingFace ağ erişimi gerektiriyor)"
done

# ── 10. BUSCO ────────────────────────────────────────────────────
echo ""
echo "[10/16 ] BUSCO lineage datasets"
for lineage in actinopterygii_odb12 vertebrata_odb12 eukaryota_odb12 metazoa_odb12; do
    if [ -d "$DB_DIR/busco/busco_downloads/lineages/$lineage" ] || \
       [ -d "$DB_DIR/busco/$lineage" ]; then
        ok "$lineage"
    else
        fail "busco lineage/$lineage yok"
    fi
done

# ── 11. InterProScan ─────────────────────────────────────────────
echo ""
echo "[11/16 ] InterProScan (~25 GB)"
[ -d "$DB_DIR/interproscan/interproscan-${IPR_VERSION}" ] \
    && ok "interproscan-${IPR_VERSION}/ dizini var" \
    || fail "interproscan-${IPR_VERSION}/ yok → tar.gz açılmamış"
[ -d "$DB_DIR/interproscan/interproscan-${IPR_VERSION}/data/panther/${PANTHER_VERSION}" ] \
    && ok "Panther ${PANTHER_VERSION} verisi var" \
    || warn "Panther ${PANTHER_VERSION} verisi yok"

# ── 12. OrthoDB ──────────────────────────────────────────────────
echo ""
echo "[12/16 ] OrthoDB v11"
[ -f "$DB_DIR/orthodb/Vertebrata.fa" ] \
    && ok "Vertebrata.fa (gunzip tamamlandı)" \
    || fail "Vertebrata.fa yok → OrthoDB kurulmamış"
[ -f "$DB_DIR/orthodb/odb11v0_genes.tab.gz" ] && ok "odb11v0_genes.tab.gz" || warn "odb11v0_genes.tab.gz yok"

# ── 13. Dfam ─────────────────────────────────────────────────────
echo ""
echo "[13/16 ] Dfam"
[ -f "$DB_DIR/dfam/dfam39_full.0.h5" ] \
    && ok "dfam39_full.0.h5 (FamDB root)" \
    || fail "dfam39_full.0.h5 yok → Dfam kurulmamış"
[ -f "$DB_DIR/dfam/dfam39_full.12.h5" ] \
    && ok "dfam39_full.12.h5 (FamDB Vertebrata)" \
    || fail "dfam39_full.12.h5 yok → Dfam Vertebrata partition eksik"

# ── 14. miRBase + KEGG + SnpEff ──────────────────────────────────
echo ""
echo "[14/16 ] miRBase + KEGG + SnpEff"
[ -f "$DB_DIR/mirbase/mature.fa" ]  && ok "miRBase mature.fa"  || warn "miRBase mature.fa yok (site bazen erişimi kesiyor)"
[ -f "$DB_DIR/mirbase/hairpin.fa" ] && ok "miRBase hairpin.fa" || warn "miRBase hairpin.fa yok"

KEGG_COUNT=$(ls "$DB_DIR/kegg/"*.rds 2>/dev/null | wc -l)
if [ "$KEGG_COUNT" -gt 0 ]; then
    ok "KEGG cache: $KEGG_COUNT tür dosyası var"
else
    warn "KEGG cache yok (R/clusterProfiler ile elle kurulmalı)"
fi

for _snpeff_genome in GRCz11.115 USDA_OmykA_1.1 fEsoLuc1.115 Ssal_v3.115 ASM223467v1; do
    [ -f "$DB_DIR/snpeff/data/${_snpeff_genome}/snpEffectPredictor.bin" ] \
        && ok "SnpEff: ${_snpeff_genome}" \
        || warn "SnpEff: ${_snpeff_genome} yok"
done

# ── 15. UniProt GOA ──────────────────────────────────────────────
echo ""
echo "[15/16 ] UniProt GOA ek dosyalar"
[ -f "$DB_DIR/uniprot/danio_rerio.gaf.gz" ] && ok "danio_rerio.gaf.gz" || warn "danio_rerio.gaf.gz yok (opsiyonel)"

# ── 16. Pfam2GO JSON lookup ──────────────────────────────────────
echo ""
echo "[16/16 ] Pfam2GO Python lookup table"
[ -f "$DB_DIR/pfam2go/pfam2go_mapping.json" ] \
    && ok "pfam2go_mapping.json" \
    || fail "pfam2go_mapping.json yok → son adım çalışmamış"

# ── idmapping ────────────────────────────────────────────────────
echo ""
echo "[ + ]   idmapping (step 4'te indirilir)"
[ -f "$DB_DIR/idmapping/idmapping_selected.tab.gz" ] \
    && ok "idmapping_selected.tab.gz" \
    || warn "idmapping_selected.tab.gz yok (büyük dosya, bazen atlanıyor)"

# ── Özet ─────────────────────────────────────────────────────────
echo ""
echo "=============================================================="
if [ "$FAILED" -eq 0 ]; then
    echo -e "${GREEN}TÜM ZORUNLU VERITABANLARI KURULU.${NC}"
else
    echo -e "${RED}$FAILED ZORUNLU ADIM EKSİK.${NC}"
    echo ""
    echo "Eksik adımlar için scripti tekrar çalıştırın:"
    echo "  bash install_databases_full.sh"
    echo ""
    echo "Script set -euo pipefail kullandığı için ilk hatada durmuştur."
    echo "Hatanın tam yerini bulmak için scripti şu şekilde çalıştırın:"
    echo "  bash -x install_databases_full.sh 2>&1 | tee install_log.txt"
    echo "  grep -E '(ERROR|FAIL|error|No such|Cannot)' install_log.txt"
fi
echo "=============================================================="
