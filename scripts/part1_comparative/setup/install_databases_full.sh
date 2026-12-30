#!/bin/bash
# =====================================================================
# AQUAGENAI - Complete Database & Resource Setup
#
# TOTAL SIZE: ~160 GB
# Re-runnable: wget -c resumes interrupted downloads.
# =====================================================================

set -euo pipefail

# ── IPR_VERSION global scope (fix: was only defined inside step 11) ──
IPR_VERSION="${AQUAGENAI_IPR_VERSION:-5.68-100.0}"
PANTHER_VERSION="${AQUAGENAI_PANTHER_VERSION:-18.0}"

# ── Auto-detect conda environment ──
if ! command -v conda &>/dev/null; then
    echo "ERROR: conda not found. Install conda/mamba first."
    echo "       Then run: mamba env create -f aquagenai-bio.yml"
    exit 1
fi

CONDA_ENV_NAME="aquagenai-bio"
if [[ "${CONDA_DEFAULT_ENV:-}" != "$CONDA_ENV_NAME" ]]; then
    echo ""
    echo "WARNING: conda env '$CONDA_ENV_NAME' is not active."
    echo "Attempting to activate it automatically..."
    echo ""
    eval "$(conda shell.bash hook 2>/dev/null)"
    conda activate "$CONDA_ENV_NAME" 2>/dev/null || {
        echo "ERROR: Could not activate '$CONDA_ENV_NAME'."
        echo "Please run first:"
        echo "  mamba env create -f aquagenai-bio.yml"
        echo "  conda activate $CONDA_ENV_NAME"
        echo "  bash install_databases_full.sh"
        exit 1
    }
    echo "OK: conda env '$CONDA_ENV_NAME' activated."
fi

# ── Auto-detect paths (no env vars needed) ──
DEFAULT_BASE="${AQUAGENAI_DATA_ROOT}"
DB_DIR    → ${AQUAGENAI_DATA_ROOT}/databases
MODEL_DIR → ${AQUAGENAI_DATA_ROOT}/models
THREADS="${AQUAGENAI_THREADS:-8}"


echo "=============================================================="
echo "AQUAGENAI - Complete Database Setup"
echo "=============================================================="
echo "Conda env:      $CONDA_DEFAULT_ENV"
echo "DB dir:         $DB_DIR"
echo "Model dir:      $MODEL_DIR"
echo "Threads:        $THREADS"
echo "Date:           $(date)"
echo "=============================================================="

# Create ALL directories upfront
mkdir -p "$DB_DIR"/{pfam,rfam,uniprot,eggnog,go,ncbi,kegg,busco,interproscan,orthodb,dfam,taxonomy,snpeff,mirbase,pfam2go,idmapping}
mkdir -p "$MODEL_DIR"/huggingface

STEP=0
TOTAL_STEPS=16

step() {
    STEP=$((STEP + 1))
    echo ""
    echo "=============================================================="
    echo ">>> [$STEP/$TOTAL_STEPS] $1"
    echo "=============================================================="
}

# =====================================================================
# 1. Pfam (~2 GB)
# =====================================================================
step "Pfam protein domain database (~2 GB)"
cd "$DB_DIR/pfam"

if [ ! -f Pfam-A.hmm.h3m ]; then
    wget -c https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz
    wget -c https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.dat.gz
    wget -c https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/active_site.dat.gz
    wget -c https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.fasta.gz
    wget -c https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.full.gz  || true
    wget -c https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.seed.gz || true
    wget -c https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-C.gz      || true
    wget -c https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/relnotes.txt
    wget -c https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/userman.txt || true
    gunzip -kf Pfam-A.hmm.gz
    gunzip -kf Pfam-A.hmm.dat.gz
    gunzip -kf active_site.dat.gz
    hmmpress Pfam-A.hmm
    echo "    [OK] Pfam done."
else
    echo "    [SKIP] Pfam already installed."
fi

# =====================================================================
# 2. Pfam2GO mapping (~1 MB) — CRITICAL for pipeline
#    Maps Pfam domains → GO terms (needed for HMMER → GO transfer)
# =====================================================================
step "Pfam2GO mapping file (~1 MB)"
cd "$DB_DIR/pfam2go"

wget -c -O pfam2go http://current.geneontology.org/ontology/external2go/pfam2go
wget -c -O interpro2go http://current.geneontology.org/ontology/external2go/interpro2go
wget -c -O ec2go http://current.geneontology.org/ontology/external2go/ec2go
wget -c -O kegg2go http://current.geneontology.org/ontology/external2go/kegg2go || true
wget -c -O uniprotkb_kw2go http://current.geneontology.org/ontology/external2go/uniprotkb_kw2go || true

echo "    [OK] Pfam2GO + InterPro2GO + EC2GO done."

# =====================================================================
# 3. Rfam (~2 GB)
# =====================================================================
step "Rfam ncRNA database (~2 GB)"
cd "$DB_DIR/rfam"

if [ ! -f Rfam.cm.i1m ]; then
    wget -c https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/Rfam.cm.gz
    wget -c https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/Rfam.clanin
    wget -c https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/database_files/family.txt.gz || true
    gunzip -f Rfam.cm.gz
    cmpress Rfam.cm
    echo "    [OK] Rfam done."
else
    echo "    [SKIP] Rfam already installed."
fi

# =====================================================================
# 4. Swiss-Prot + TrEMBL subset + DIAMOND index (~2 GB)
# =====================================================================
step "Swiss-Prot + DIAMOND index (~2 GB)"
cd "$DB_DIR/uniprot"

if [ ! -f swissprot.dmnd ]; then
    wget -c https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz
    wget -c https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.dat.gz
    wget -c https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/reldate.txt
    wget -c https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/idmapping/idmapping_selected.tab.gz \
        -O "$DB_DIR/idmapping/idmapping_selected.tab.gz" || true
    diamond makedb --in uniprot_sprot.fasta.gz -d swissprot --threads "$THREADS"
    echo "    [OK] Swiss-Prot DIAMOND DB done."
else
    echo "    [SKIP] Swiss-Prot already installed."
fi

# =====================================================================
# 5. eggNOG databases (~50 GB) — LARGEST + SLOWEST
# =====================================================================
step "eggNOG databases (~50 GB — this will take hours)"

if [ ! -f "$DB_DIR/eggnog/eggnog.db" ]; then
    # Check download_eggnog_data.py is available
    if ! command -v download_eggnog_data.py &>/dev/null; then
        echo "    [WARN] download_eggnog_data.py not found in PATH."
        echo "           Make sure aquagenai-bio env is active and eggnog-mapper is installed."
    else
        download_eggnog_data.py -y --data_dir "$DB_DIR/eggnog" -M -P -H -d 2759
        download_eggnog_data.py -y --data_dir "$DB_DIR/eggnog" -d 7898 || true  # Actinopterygii
        download_eggnog_data.py -y --data_dir "$DB_DIR/eggnog" -d 7742 || true  # Vertebrata
        echo "    [OK] eggNOG done."
    fi
else
    echo "    [SKIP] eggNOG already installed."
fi

# =====================================================================
# 6. Gene Ontology files (~50 MB)
# =====================================================================
step "GO ontology files (~50 MB)"
cd "$DB_DIR/go"

wget -c -O go-basic.obo http://purl.obolibrary.org/obo/go/go-basic.obo
wget -c -O go.obo       http://purl.obolibrary.org/obo/go.obo
wget -c -O go.owl       http://purl.obolibrary.org/obo/go.owl || true
wget -c -O goslim_generic.obo http://current.geneontology.org/ontology/subsets/goslim_generic.obo
wget -c -O goslim_agr.obo     http://current.geneontology.org/ontology/subsets/goslim_agr.obo

# GO annotation files (GAF)
wget -c -O goa_uniprot_all.gaf.gz https://ftp.ebi.ac.uk/pub/databases/GO/goa/UNIPROT/goa_uniprot_all.gaf.gz || true
echo "    [OK] GO ontology done."

# =====================================================================
# 7. NCBI gene2go + gene2refseq + gene_info + orthologs (~3 GB)
#    CRITICAL: These files connect GeneIDs to GO terms and protein IDs
# =====================================================================
step "NCBI mapping files (~3 GB)"
cd "$DB_DIR/ncbi"

wget -c https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz
wget -c https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2refseq.gz
wget -c https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_info.gz
wget -c https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2ensembl.gz
wget -c https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_orthologs.gz
wget -c https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2pubmed.gz
wget -c https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2accession.gz || true
wget -c https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_group.gz || true
wget -c https://ftp.ncbi.nlm.nih.gov/gene/DATA/mim2gene_medgen || true
echo "    [OK] NCBI mapping files done (kept gzipped)."

# =====================================================================
# 8. NCBI Taxonomy (~500 MB)
# =====================================================================
step "NCBI Taxonomy (~500 MB)"
cd "$DB_DIR/taxonomy"

wget -c https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
wget -c https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/accession2taxid/prot.accession2taxid.gz
tar -xzf taxdump.tar.gz
mkdir -p "$HOME/.taxonkit"
cp -f names.dmp nodes.dmp delnodes.dmp merged.dmp "$HOME/.taxonkit/" || true
echo "    [OK] NCBI Taxonomy done."

# =====================================================================
# 9. HuggingFace protein language models (~5 GB)
#    ESM-2 models for protein embeddings (offline use)
# =====================================================================
step "ESM-2 protein language models (~5 GB)"

export HF_HOME="$MODEL_DIR/huggingface"

python3 - <<'PYTHON'
import os, sys
os.environ["HF_HOME"] = os.environ.get("MODEL_DIR", "") + "/huggingface"

try:
    from transformers import AutoModel, AutoTokenizer
except ImportError:
    print("    [WARN] transformers not installed, skipping ESM-2 download")
    sys.exit(0)

models = [
    "facebook/esm2_t33_650M_UR50D",   # Main model (650M params)
    "facebook/esm2_t12_35M_UR50D",    # Lightweight fallback (35M params)
    "facebook/esm2_t6_8M_UR50D",      # Ultra-light for testing (8M params)
]
for m in models:
    try:
        print(f"    Downloading tokenizer: {m}")
        AutoTokenizer.from_pretrained(m)
        print(f"    Downloading model:     {m}")
        AutoModel.from_pretrained(m)
        print(f"    [OK] {m}")
    except Exception as e:
        print(f"    [WARN] Failed to download {m}: {e}")
        continue

print("    [OK] HuggingFace models done.")
PYTHON

# =====================================================================
# 10. BUSCO lineage datasets (~2 GB)
# =====================================================================
step "BUSCO lineages (~2 GB)"
cd "$DB_DIR/busco"

for lineage in actinopterygii_odb10 vertebrata_odb10 eukaryota_odb10 metazoa_odb10; do
    if [ ! -d "$DB_DIR/busco/$lineage" ]; then
        busco --download actinopterygii_odb10 --download_path "$DB_DIR/busco"

    fi
done
echo "    [OK] BUSCO lineages done."

# =====================================================================
# 11. InterProScan data (~25 GB) — SECOND LARGEST
# =====================================================================
step "InterProScan data (~25 GB — this will take a while)"
cd "$DB_DIR/interproscan"

if [ ! -d "interproscan-${IPR_VERSION}" ]; then
    wget -c "https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/${IPR_VERSION}/interproscan-${IPR_VERSION}-64-bit.tar.gz"
    wget -c "https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/${IPR_VERSION}/interproscan-${IPR_VERSION}-64-bit.tar.gz.md5"
    md5sum -c "interproscan-${IPR_VERSION}-64-bit.tar.gz.md5" || echo "    [WARN] MD5 mismatch"
    tar -xzf "interproscan-${IPR_VERSION}-64-bit.tar.gz"
    ( cd "interproscan-${IPR_VERSION}" && python3 setup.py interproscan.properties ) || true
fi

# Panther data
if [ ! -d "interproscan-${IPR_VERSION}/data/panther/${PANTHER_VERSION}" ]; then
    cd "interproscan-${IPR_VERSION}/data"
    wget -c "https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/data/panther-data-${PANTHER_VERSION}.tar.gz" || true
    tar -xzf "panther-data-${PANTHER_VERSION}.tar.gz" -C panther/ 2>/dev/null || true
fi
echo "    [OK] InterProScan data done."

echo ""
echo "    NOTE: Set this variable in job scripts:"
echo "    export INTERPROSCAN_HOME=$DB_DIR/interproscan/interproscan-${IPR_VERSION}"

# =====================================================================
# 12. OrthoDB v12.2 (~15 GB)
#     NOTE: OrthoDB v11 flat file URLs (data.orthodb.org/download/odb11v0_*)
#     are defunct as of 2025. Switched to v12.2.
#     Vertebrata.fa.gz switched from partitioned_odb11 → partitioned_odb12.
# =====================================================================
step "OrthoDB v12.2 (~15 GB)"
cd "$DB_DIR/orthodb"

ODB_BASE="https://data.orthodb.org/current/download/odb_data_dump"

if [ ! -f Vertebrata.fa ]; then
    wget -c "${ODB_BASE}/odb12v2_OGs.tab.gz"
    wget -c "${ODB_BASE}/odb12v2_OG2genes.tab.gz"
    wget -c "${ODB_BASE}/odb12v2_levels.tab.gz"
    wget -c "${ODB_BASE}/odb12v2_level2species.tab.gz"
    wget -c "${ODB_BASE}/odb12v2_species.tab.gz"
    wget -c "${ODB_BASE}/odb12v2_genes.tab.gz"
    wget -c "${ODB_BASE}/odb12v2_OG_xrefs.tab.gz" || true
    wget -c -O Vertebrata.fa.gz https://bioinf.uni-greifswald.de/bioinf/partitioned_odb12/Vertebrata.fa.gz
    gunzip -f Vertebrata.fa.gz
fi
echo "    [OK] OrthoDB v12.2 done."

# =====================================================================
# 13. Dfam 3.9 — FamDB format (~11 GB: root + Vertebrata partition)
#     NOTE: Dfam_curatedonly.h5.gz no longer exists (deprecated since 3.8).
#     New format: FamDB partitions. Partition 0 = root (curated metadata),
#     Partition 12 = Vertebrata. RepeatMasker 4.1.8+ reads FamDB directly.
# =====================================================================
step "Dfam 3.9 FamDB — root + Vertebrata partition (~11 GB)"
cd "$DB_DIR/dfam"

DFAM_BASE="https://www.dfam.org/releases/current/families/FamDB"

if [ ! -f dfam39_full.0.h5 ]; then
    wget -c "${DFAM_BASE}/dfam39_full.0.h5.gz"
    wget -c "${DFAM_BASE}/dfam39_full.0.h5.gz.md5"
    md5sum -c dfam39_full.0.h5.gz.md5 || echo "    [WARN] root partition MD5 mismatch"
    gunzip -f dfam39_full.0.h5.gz
fi

if [ ! -f dfam39_full.12.h5 ]; then
    wget -c "${DFAM_BASE}/dfam39_full.12.h5.gz"
    wget -c "${DFAM_BASE}/dfam39_full.12.h5.gz.md5"
    md5sum -c dfam39_full.12.h5.gz.md5 || echo "    [WARN] vertebrata partition MD5 mismatch"
    gunzip -f dfam39_full.12.h5.gz
fi

# Install into RepeatMasker Libraries/famdb/ dir
RM_LIBS="$(python3 -c "
import subprocess, pathlib
try:
    p = subprocess.check_output(['which','RepeatMasker']).decode().strip()
    print(pathlib.Path(p).resolve().parent.parent / 'share' / 'RepeatMasker' / 'Libraries')
except: pass
" 2>/dev/null || echo "")"

if [ -n "$RM_LIBS" ] && [ -d "$RM_LIBS" ]; then
    mkdir -p "$RM_LIBS/famdb"
    cp -f dfam39_full.0.h5  "$RM_LIBS/famdb/dfam39_full.0.h5"
    cp -f dfam39_full.12.h5 "$RM_LIBS/famdb/dfam39_full.12.h5"
    echo "    FamDB partitions copied to RepeatMasker Libraries/famdb/"
fi
echo "    [OK] Dfam 3.9 FamDB done."

# =====================================================================
# 14. miRBase + KEGG cache
# =====================================================================
step "miRBase, KEGG cache, additional resources (~200 MB)"

cd "$DB_DIR/mirbase"
wget -c https://www.mirbase.org/download/mature.fa  || true
wget -c https://www.mirbase.org/download/hairpin.fa || true
wget -c https://www.mirbase.org/download/miRNA.dat  || true

# KEGG pathway cache via R
# NOTE: This requires aquagenai-r env with clusterProfiler installed.
#       If aquagenai-r is not active, this step will be skipped gracefully.
KEGG_DIR="$DB_DIR/kegg"
mkdir -p "$KEGG_DIR"
export KEGG_CACHE_DIR="$KEGG_DIR"

if command -v Rscript &>/dev/null; then
    Rscript - <<'RSCRIPT' || echo "    [WARN] R KEGG download failed — run this step manually in aquagenai-r env"
suppressMessages(library(clusterProfiler))
org_codes <- c("dre","ola","ssa","omy","tru","tng","oni","eluc","lcal")
out_dir <- Sys.getenv("KEGG_CACHE_DIR")
for (org in org_codes) {
    tryCatch({
        dl <- clusterProfiler::download_KEGG(org, keggType="KEGG", keyType="kegg")
        saveRDS(dl, file.path(out_dir, paste0("kegg_",org,".rds")))
        cat(paste0("    ",org," cached.\n"))
    }, error = function(e) {
        cat(paste0("    WARN: KEGG failed for ",org,"\n"))
    })
}
RSCRIPT
else
    echo "    [WARN] Rscript not found. Run KEGG cache step manually in aquagenai-r env."
fi

# SnpEff teleost databases
SNPEFF_DIR="$DB_DIR/snpeff"
mkdir -p "$SNPEFF_DIR"
for genome in GRCz11.105 ASM223467v1 fSalSal1.1 USDA_OmykA_1.1 fEsoLuc1.pri; do
    snpEff -dataDir "$SNPEFF_DIR" download -v "$genome" 2>/dev/null || true
done

echo "    [OK] miRBase + KEGG + SnpEff done."

# =====================================================================
# 15. UniProt GOA (Gene Ontology Annotation) — extra gold standard
# =====================================================================
step "UniProt GOA (extra gold standard files, ~500 MB)"
cd "$DB_DIR/uniprot"

wget -c https://ftp.ebi.ac.uk/pub/databases/GO/goa/proteomes/danio_rerio.gaf.gz || true
wget -c https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/docs/keywlist.txt || true

echo "    [OK] UniProt GOA extra files done."

# =====================================================================
# 16. Pre-compute Pfam2GO Python lookup table
# =====================================================================
step "Building Pfam2GO Python lookup table"

python3 - <<'PYTHON'
import os, json
from collections import defaultdict

db_dir = os.environ.get("AQUAGENAI_DB_DIR", "${AQUAGENAI_DATA_ROOT}/databases")
pfam2go_file = os.path.join(db_dir, "pfam2go", "pfam2go")

if not os.path.exists(pfam2go_file):
    print("    [WARN] pfam2go file not found, skipping")
    exit(0)

mapping = defaultdict(set)
with open(pfam2go_file) as f:
    for line in f:
        if line.startswith("!"):
            continue
        # Format: Pfam:PF00001 7tm_1 > GO:G protein-coupled receptor activity ; GO:0004930
        parts = line.strip().split(";")
        if len(parts) < 2:
            continue
        go_id = parts[-1].strip()
        pfam_part = line.split(">")[0].strip()
        pfam_acc = pfam_part.split()[0].replace("Pfam:", "")
        mapping[pfam_acc].add(go_id)

mapping_json = {k: sorted(v) for k, v in mapping.items()}

outfile = os.path.join(db_dir, "pfam2go", "pfam2go_mapping.json")
with open(outfile, "w") as f:
    json.dump(mapping_json, f, indent=2)

print(f"    [OK] Pfam2GO mapping: {len(mapping_json)} Pfam entries → GO terms")
print(f"    Saved: {outfile}")
PYTHON

# =====================================================================
# SUMMARY
# =====================================================================
echo ""
echo "=============================================================="
echo "DATABASE SETUP COMPLETE"
echo "=============================================================="

echo ""
echo "Directory layout:"
echo "  $DB_DIR/"
echo "  ├── pfam/           (~2 GB)    - HMMER domain scan"
echo "  ├── pfam2go/         (~1 MB)   - Pfam→GO, InterPro→GO mappings"
echo "  ├── rfam/           (~2 GB)    - Infernal ncRNA scan"
echo "  ├── uniprot/        (~2 GB)    - Swiss-Prot + DIAMOND DB + GOA"
echo "  ├── idmapping/      (~5 GB)    - UniProt ID mapping"
echo "  ├── eggnog/         (~50 GB)   - eggNOG-mapper (Eukaryota + Vertebrata)"
echo "  ├── go/             (~50 MB)   - GO ontology OBO/OWL files"
echo "  ├── ncbi/           (~3 GB)    - gene2go, gene2refseq, gene_info"
echo "  ├── taxonomy/       (~500 MB)  - NCBI taxdump"
echo "  ├── busco/          (~2 GB)    - BUSCO lineages"
echo "  ├── interproscan/   (~25 GB)   - InterProScan + Panther data"
echo "  ├── orthodb/        (~10 GB)   - OrthoDB v11"
echo "  ├── dfam/           (~3 GB)    - RepeatMasker curated library"
echo "  ├── mirbase/        (~100 MB)  - miRBase"
echo "  ├── kegg/           (~100 MB)  - KEGG pathway cache"
echo "  └── snpeff/         (~1 GB)    - SnpEff per-species DBs"
echo ""
echo "  $MODEL_DIR/"
echo "  └── huggingface/    (~5 GB)    - ESM-2 (650M + 35M + 8M)"
echo ""
echo "TOTAL: ~160 GB"
echo ""
echo "Environment variables for compute nodes:"
echo "  export AQUAGENAI_DB_DIR=$DB_DIR"
echo "  export AQUAGENAI_MODEL_DIR=$MODEL_DIR"
echo "  export HF_HOME=$MODEL_DIR/huggingface"
echo "  export HF_HUB_OFFLINE=1"
echo "  export TRANSFORMERS_OFFLINE=1"
echo "  export EGGNOG_DATA_DIR=$DB_DIR/eggnog"
echo "  export BUSCO_DOWNLOAD_PATH=$DB_DIR/busco"
echo "  export INTERPROSCAN_HOME=$DB_DIR/interproscan/interproscan-${IPR_VERSION}"
echo "=============================================================="
