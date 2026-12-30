#!/bin/bash
# =====================================================================
# missing_databases.sh
# Installs only the missing databases:
#   [1] eggNOG        (~50 GB)
#   [2] BUSCO lineages (~2 GB)
#   [3] OrthoDB v12.2 (~10 GB)
#   [4] Dfam FamDB    (~11 GB)
#   [5] SnpEff teleost genome DBs (~3-8 GB)
#   [+] pfam2go JSON lookup table (seconds)
#
# =====================================================================

set -euo pipefail

# ── Activate conda environment ────────────────────────────────────────
module load miniforge/24.3.0-0
module load eggnog-mapper/2.1.12
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate ${BIO_ENV}

# ── Config ────────────────────────────────────────────────────────────
DB_DIR="${AQUAGENAI_DB_DIR:-${AQUAGENAI_DATA_ROOT}/databases}"
MODEL_DIR="${AQUAGENAI_MODEL_DIR:-${AQUAGENAI_DATA_ROOT}/models}"
THREADS="${AQUAGENAI_THREADS:-8}"

echo "=============================================================="
echo "AquaGenAI — Missing Database Installation"
echo "DB_DIR:  $DB_DIR"
echo "ENV:     $CONDA_DEFAULT_ENV"
echo "Date:    $(date)"
echo "=============================================================="

# =====================================================================
# [1] eggNOG (~50 GB) — longest step, consider running as a SLURM job
# =====================================================================
echo ""
echo ">>> [1/5] eggNOG databases (~50 GB)"

if [ -f "$DB_DIR/eggnog/eggnog.db" ]; then
    echo "    [SKIP] eggnog.db already exists."
else
    mkdir -p "$DB_DIR/eggnog"
    echo "    Downloading (may take several hours)..."
    download_eggnog_data.py -y --data_dir "$DB_DIR/eggnog" -M -P -H -d 2759
    download_eggnog_data.py -y --data_dir "$DB_DIR/eggnog" -d 7898 || true  # Actinopterygii
    download_eggnog_data.py -y --data_dir "$DB_DIR/eggnog" -d 7742 || true  # Vertebrata
    echo "    [OK] eggNOG done."
fi

# =====================================================================
# [2] BUSCO lineages (~2 GB)
# =====================================================================
echo ""
echo ">>> [2/5] BUSCO lineage datasets (~2 GB)"

BUSCO_DOWNLOAD_PATH="$DB_DIR/busco"
mkdir -p "$BUSCO_DOWNLOAD_PATH"

for lineage in actinopterygii_odb12 vertebrata_odb12 eukaryota_odb12 metazoa_odb12; do
    if [ -d "$BUSCO_DOWNLOAD_PATH/busco_downloads/lineages/$lineage" ] || \
       [ -d "$BUSCO_DOWNLOAD_PATH/$lineage" ]; then
        echo "    [SKIP] $lineage already exists."
    else
        echo "    Downloading: $lineage"
        busco --download "$lineage" --download_path "$BUSCO_DOWNLOAD_PATH" || \
            echo "    [WARN] Could not download $lineage, continuing..."
    fi
done
echo "    [OK] BUSCO done."

# =====================================================================
# [3] OrthoDB v12.2 (~10 GB)
# =====================================================================
echo ""
echo ">>> [3/5] OrthoDB v12.2 (~10 GB)"
mkdir -p "$DB_DIR/orthodb"
cd "$DB_DIR/orthodb"

if [ -f Vertebrata.fa ]; then
    echo "    [SKIP] Vertebrata.fa already exists."
else
    ODB_BASE="https://data.orthodb.org/current/download/odb_data_dump"
    wget -c --user-agent="Mozilla/5.0" "${ODB_BASE}/odb12v2_OGs.tab.gz"
    wget -c --user-agent="Mozilla/5.0" "${ODB_BASE}/odb12v2_OG2genes.tab.gz"
    wget -c --user-agent="Mozilla/5.0" "${ODB_BASE}/odb12v2_levels.tab.gz"
    wget -c --user-agent="Mozilla/5.0" "${ODB_BASE}/odb12v2_level2species.tab.gz"
    wget -c --user-agent="Mozilla/5.0" "${ODB_BASE}/odb12v2_species.tab.gz"
    wget -c --user-agent="Mozilla/5.0" "${ODB_BASE}/odb12v2_genes.tab.gz"
    wget -c --user-agent="Mozilla/5.0" "${ODB_BASE}/odb12v2_OG_xrefs.tab.gz" || true
    wget -c --user-agent="Mozilla/5.0" -O Vertebrata.fa.gz https://bioinf.uni-greifswald.de/bioinf/partitioned_odb12/Vertebrata.fa.gz
    gunzip -f Vertebrata.fa.gz
    echo "    [OK] OrthoDB done."
fi

# =====================================================================
# [4] Dfam FamDB (~11 GB) — used by RepeatMasker
# =====================================================================
echo ""
echo ">>> [4/5] Dfam FamDB (~11 GB)"
mkdir -p "$DB_DIR/dfam"
cd "$DB_DIR/dfam"

if [ -f dfam39_full.0.h5 ] && [ -f dfam39_full.12.h5 ]; then
    echo "    [SKIP] Dfam FamDB already exists."
else
    DFAM_BASE="https://www.dfam.org/releases/current/families/FamDB"

    if [ ! -f dfam39_full.0.h5 ]; then
        echo "    Downloading: partition 0 (root, ~17 MB)..."
        wget -c "${DFAM_BASE}/dfam39_full.0.h5.gz"
        wget -c "${DFAM_BASE}/dfam39_full.0.h5.gz.md5"
        md5sum -c dfam39_full.0.h5.gz.md5 || echo "    [WARN] root partition MD5 mismatch"
        gunzip -f dfam39_full.0.h5.gz
    fi

    if [ ! -f dfam39_full.12.h5 ]; then
        echo "    Downloading: partition 12 (Vertebrata, ~10 GB)..."
        wget -c "${DFAM_BASE}/dfam39_full.12.h5.gz"
        wget -c "${DFAM_BASE}/dfam39_full.12.h5.gz.md5"
        md5sum -c dfam39_full.12.h5.gz.md5 || echo "    [WARN] Vertebrata partition MD5 mismatch"
        gunzip -f dfam39_full.12.h5.gz
    fi

    # Copy to RepeatMasker Libraries/famdb/ if RepeatMasker is installed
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
        echo "    Copied FamDB → $RM_LIBS/famdb/"
    fi
    echo "    [OK] Dfam done."
fi

# =====================================================================
# [5] SnpEff teleost genome databases (~3-8 GB)
# =====================================================================
echo ""
echo ">>> [5/5] SnpEff teleost genome databases"
SNPEFF_DIR="$DB_DIR/snpeff"
mkdir -p "$SNPEFF_DIR"

SNPEFF_GENOMES=(
    "GRCz11.115"       # Danio rerio      (zebrafish — reference species)
    "USDA_OmykA_1.1"   # Oncorhynchus mykiss (rainbow trout)
    "fEsoLuc1.115"     # Esox lucius      (northern pike)
    "Ssal_v3.115"      # Salmo salar      (Atlantic salmon)
    "ASM223467v1"      # Oryzias latipes  (medaka)
)

SNPEFF_CMD=""
if   command -v snpEff  &>/dev/null; then SNPEFF_CMD="snpEff"
elif command -v snpeff  &>/dev/null; then SNPEFF_CMD="snpeff"
fi

if [ -z "$SNPEFF_CMD" ]; then
    echo "    [WARN] snpEff command not found — is aquagenai-bio env active?"
    echo "    conda activate ${BIO_ENV} && which snpEff"
else
    for genome in "${SNPEFF_GENOMES[@]}"; do
        SENTINEL="$SNPEFF_DIR/data/${genome}/snpEffectPredictor.bin"
        if [ -f "$SENTINEL" ]; then
            echo "    [SKIP] $genome already exists."
        else
            echo "    Downloading: $genome"
            $SNPEFF_CMD -dataDir "$SNPEFF_DIR" download -v "$genome" || \
                echo "    [WARN] Could not download $genome (may not have a pre-built DB), continuing..."
        fi
    done
    echo "    [OK] SnpEff done."
fi

# =====================================================================
# [6] ESM-2 HuggingFace models (~5 GB)
# =====================================================================
echo ""
echo ">>> [6/6] ESM-2 HuggingFace models (~5 GB)"

HF_CACHE="$MODEL_DIR/huggingface"
mkdir -p "$HF_CACHE"
export HF_HOME="$HF_CACHE"

"${ML_ENV}/bin/python3" - <<PYTHON
import os
from huggingface_hub import snapshot_download

hf_cache = os.environ["HF_HOME"]
models = [
    "facebook/esm2_t33_650M_UR50D",
    "facebook/esm2_t12_35M_UR50D",
    "facebook/esm2_t6_8M_UR50D",
]

for model_id in models:
    slug = "models--" + model_id.replace("/", "--")
    dest = os.path.join(hf_cache, "hub", slug)
    if os.path.isdir(dest):
        print(f"    [SKIP] {model_id} already exists.")
        continue
    print(f"    Downloading: {model_id}")
    try:
        snapshot_download(repo_id=model_id, cache_dir=os.path.join(hf_cache, "hub"))
        print(f"    [OK] {model_id}")
    except Exception as e:
        print(f"    [WARN] {model_id} failed: {e}")
PYTHON

echo "    [OK] ESM-2 done."

# =====================================================================
# [+] Pfam2GO Python lookup table (seconds)
# =====================================================================
echo ""
echo ">>> [+] Pfam2GO Python lookup table"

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

print(f"    [OK] {len(mapping_json)} Pfam entries written → {outfile}")
PYTHON


echo "=============================================================="
echo "Done."


