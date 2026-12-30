#!/bin/bash
# =====================================================================
# verify_databases.sh — Kurulu DB'lerin bütünlüğünü doğrula
# Yöntemler:
#   1. Dosya boyutu (0 byte veya şüpheli küçük mü?)
#   2. gzip -t (gz dosyalar bozuk mu?)
#   3. Tool smoke test (hmmer, diamond, cmpress çıktıları geçerli mi?)
# =====================================================================

DB_DIR="${AQUAGENAI_DB_DIR:-${AQUAGENAI_DATA_ROOT}/databases}"
THREADS="${AQUAGENAI_THREADS:-4}"

GREEN='\033[0;32m'
RED='\033[0;31m'
YELLOW='\033[1;33m'
NC='\033[0m'

PASS=0; FAIL=0; WARN=0

ok()   { echo -e "  ${GREEN}[OK]${NC}   $1"; PASS=$((PASS+1)); }
fail() { echo -e "  ${RED}[FAIL]${NC} $1"; FAIL=$((FAIL+1)); }
warn() { echo -e "  ${YELLOW}[WARN]${NC} $1"; WARN=$((WARN+1)); }

# minimum boyut (bytes) kontrolü
check_size() {
    local file="$1" min_bytes="$2" label="$3"
    if [ ! -f "$file" ]; then
        fail "$label — dosya yok: $file"
        return
    fi
    local size
    size=$(stat -c%s "$file" 2>/dev/null || echo 0)
    if [ "$size" -lt "$min_bytes" ]; then
        fail "$label — boyut şüpheli küçük: ${size} bytes (beklenen >=${min_bytes})"
    else
        ok "$label — $(numfmt --to=iec $size)"
    fi
}

# gz bütünlük testi
check_gz() {
    local file="$1" label="$2"
    if [ ! -f "$file" ]; then
        fail "$label — yok"
        return
    fi
    if gzip -t "$file" 2>/dev/null; then
        ok "$label — gzip OK ($(numfmt --to=iec $(stat -c%s "$file")))"
    else
        fail "$label — GZ BOZUK (yarıda kesilmiş indirme)"
    fi
}

echo "=============================================================="
echo "AquaGenAI — Database Integrity Verification"
echo "DB_DIR: $DB_DIR"
echo "Date:   $(date)"
echo "=============================================================="

# ── 1. Pfam ──────────────────────────────────────────────────────
echo ""
echo "[ 1 ] Pfam"
check_size "$DB_DIR/pfam/Pfam-A.hmm"     50000000  "Pfam-A.hmm (>50 MB)"
check_size "$DB_DIR/pfam/Pfam-A.hmm.h3m" 10000000  "Pfam-A.hmm.h3m (>10 MB)"
check_size "$DB_DIR/pfam/Pfam-A.hmm.h3i" 100000    "Pfam-A.hmm.h3i"
check_size "$DB_DIR/pfam/Pfam-A.hmm.h3f" 100000    "Pfam-A.hmm.h3f"
check_size "$DB_DIR/pfam/Pfam-A.hmm.h3p" 100000    "Pfam-A.hmm.h3p"

# hmmstat smoke test (hızlı, DB'yi gerçekten okur)
echo "  Smoke test: hmmstat..."
if command -v hmmstat &>/dev/null; then
    COUNT=$(hmmstat "$DB_DIR/pfam/Pfam-A.hmm" 2>/dev/null | grep -c "^[0-9]" || echo 0)
    if [ "$COUNT" -gt 10000 ]; then
        ok "hmmstat: $COUNT Pfam profili okundu"
    else
        fail "hmmstat: sadece $COUNT profil (beklenen ~20000+)"
    fi
else
    warn "hmmstat bulunamadı, smoke test atlandı"
fi

# ── 2. Pfam2GO ───────────────────────────────────────────────────
echo ""
echo "[ 2 ] Pfam2GO mappings"
check_size "$DB_DIR/pfam2go/pfam2go"     50000  "pfam2go (>50 KB)"
check_size "$DB_DIR/pfam2go/interpro2go" 50000  "interpro2go (>50 KB)"
check_size "$DB_DIR/pfam2go/ec2go"       10000  "ec2go (>10 KB)"

# satır sayısı kontrolü
if [ -f "$DB_DIR/pfam2go/pfam2go" ]; then
    LINES=$(grep -vc "^!" "$DB_DIR/pfam2go/pfam2go" 2>/dev/null || echo 0)
    [ "$LINES" -gt 10000 ] && ok "pfam2go: $LINES mapping satırı" || fail "pfam2go: sadece $LINES satır"
fi

# ── 3. Rfam ──────────────────────────────────────────────────────
echo ""
echo "[ 3 ] Rfam"
check_size "$DB_DIR/rfam/Rfam.cm"      10000000 "Rfam.cm (>10 MB)"
check_size "$DB_DIR/rfam/Rfam.cm.i1m"  5000000  "Rfam.cm.i1m (>5 MB)"

if command -v cmstat &>/dev/null; then
    COUNT=$(cmstat "$DB_DIR/rfam/Rfam.cm" 2>/dev/null | grep -c "^[0-9]" || echo 0)
    if [ "$COUNT" -gt 3000 ]; then
        ok "cmstat: $COUNT Rfam modeli okundu"
    else
        fail "cmstat: sadece $COUNT model (beklenen ~4000+)"
    fi
else
    warn "cmstat bulunamadı (infernal kurulu mu?)"
fi

# ── 4. Swiss-Prot / DIAMOND ──────────────────────────────────────
echo ""
echo "[ 4 ] Swiss-Prot + DIAMOND"
check_size "$DB_DIR/uniprot/swissprot.dmnd"          400000000 "swissprot.dmnd (>400 MB)"
check_size "$DB_DIR/uniprot/uniprot_sprot.fasta.gz"  80000000  "uniprot_sprot.fasta.gz (>80 MB)"

if command -v diamond &>/dev/null; then
    if diamond dbinfo -d "$DB_DIR/uniprot/swissprot.dmnd" &>/dev/null; then
        INFO=$(diamond dbinfo -d "$DB_DIR/uniprot/swissprot.dmnd" 2>/dev/null | grep -i "sequences\|letters" | head -2)
        ok "diamond dbinfo OK"
        echo "    $INFO"
    else
        fail "diamond dbinfo başarısız — DB bozuk olabilir"
    fi
else
    warn "diamond bulunamadı"
fi

check_gz "$DB_DIR/uniprot/uniprot_sprot.fasta.gz" "uniprot_sprot.fasta.gz gzip"

# ── 6. GO Ontology ───────────────────────────────────────────────
echo ""
echo "[ 6 ] GO Ontology"
check_size "$DB_DIR/go/go-basic.obo" 3000000  "go-basic.obo (>3 MB)"
check_size "$DB_DIR/go/go.obo"       5000000  "go.obo (>5 MB)"

if [ -f "$DB_DIR/go/go-basic.obo" ]; then
    TERMS=$(grep -c "^id: GO:" "$DB_DIR/go/go-basic.obo" 2>/dev/null || echo 0)
    [ "$TERMS" -gt 40000 ] && ok "go-basic.obo: $TERMS GO terimi" || fail "go-basic.obo: sadece $TERMS terim"
fi

# ── 7. NCBI mapping files ─────────────────────────────────────────
echo ""
echo "[ 7 ] NCBI mapping files"
check_gz "$DB_DIR/ncbi/gene2go.gz"        "gene2go.gz"
check_gz "$DB_DIR/ncbi/gene_info.gz"      "gene_info.gz"
check_gz "$DB_DIR/ncbi/gene2refseq.gz"    "gene2refseq.gz"
check_gz "$DB_DIR/ncbi/gene2ensembl.gz"   "gene2ensembl.gz"
check_gz "$DB_DIR/ncbi/gene_orthologs.gz" "gene_orthologs.gz"
check_gz "$DB_DIR/ncbi/gene2pubmed.gz"    "gene2pubmed.gz"

check_size "$DB_DIR/ncbi/gene2go.gz"     100000000 "gene2go.gz (>100 MB)"
check_size "$DB_DIR/ncbi/gene_info.gz"   500000000 "gene_info.gz (>500 MB)"

# ── 8. NCBI Taxonomy ──────────────────────────────────────────────
echo ""
echo "[ 8 ] NCBI Taxonomy"
check_size "$DB_DIR/taxonomy/names.dmp"  50000000 "names.dmp (>50 MB)"
check_size "$DB_DIR/taxonomy/nodes.dmp"  30000000 "nodes.dmp (>30 MB)"
check_gz   "$DB_DIR/taxonomy/taxdump.tar.gz" "taxdump.tar.gz"

if command -v taxonkit &>/dev/null; then
    COUNT=$(echo "9606" | taxonkit lineage --data-dir "$DB_DIR/taxonomy" 2>/dev/null | wc -l)
    [ "$COUNT" -gt 0 ] && ok "taxonkit lineage OK (Homo sapiens testi geçti)" || warn "taxonkit testi başarısız"
else
    warn "taxonkit bulunamadı"
fi

# ── 11. InterProScan ──────────────────────────────────────────────
echo ""
echo "[11 ] InterProScan"
IPR_VERSION="${AQUAGENAI_IPR_VERSION:-5.68-100.0}"
IPR_HOME="$DB_DIR/interproscan/interproscan-${IPR_VERSION}"

check_size "$IPR_HOME/interproscan.sh" 1000 "interproscan.sh"

# data dizin boyutu (yaklaşık)
if [ -d "$IPR_HOME/data" ]; then
    DATA_SIZE=$(du -sb "$IPR_HOME/data" 2>/dev/null | cut -f1 || echo 0)
    [ "$DATA_SIZE" -gt 5000000000 ] \
        && ok "IPR data/: $(numfmt --to=iec $DATA_SIZE)" \
        || warn "IPR data/: $(numfmt --to=iec $DATA_SIZE) — beklenen >5 GB"
fi

# ── Dfam FamDB ────────────────────────────────────────────────────
echo ""
echo "[ D ] Dfam FamDB"
check_size "$DB_DIR/dfam/dfam39_full.0.h5"  10000000   "dfam39_full.0.h5 root (>10 MB)"
check_size "$DB_DIR/dfam/dfam39_full.12.h5" 5000000000 "dfam39_full.12.h5 Vertebrata (>5 GB)"

# ── idmapping ─────────────────────────────────────────────────────
echo ""
echo "[ + ] idmapping"
check_gz   "$DB_DIR/idmapping/idmapping_selected.tab.gz" "idmapping_selected.tab.gz gzip"
check_size "$DB_DIR/idmapping/idmapping_selected.tab.gz" 3000000000 "idmapping_selected.tab.gz (>3 GB)"

# ── ÖZET ──────────────────────────────────────────────────────────
echo ""
echo "=============================================================="
echo -e "Sonuç: ${GREEN}$PASS OK${NC}  ${RED}$FAIL FAIL${NC}  ${YELLOW}$WARN WARN${NC}"
if [ "$FAIL" -gt 0 ]; then
    echo -e "${RED}FAIL olan DB'ler bozuk veya eksik — yeniden indirilmeli.${NC}"
    echo "  Yarıda kalan indirmeler için: wget -c <url>"
fi
echo "=============================================================="
