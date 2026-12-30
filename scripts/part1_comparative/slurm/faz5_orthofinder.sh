#!/bin/bash
# =====================================================================
# FAZ 5 — OrthoFinder (20 teleost + 1 outgroup, canonical isoform input)
# =====================================================================
#
# OUTGROUP: spotted_gar (Lepisosteus oculatus, GCF_000242695.1)
#   - Holostei, teleostlarin en yakin yasayan non-teleost akrabasi
#   - 3R WGD yasamamis → teleost-spesifik paralog ayrimi icin kritik
#   - STRIDE rooting yerine outgroup ile dogru koklendirme
# =====================================================================
#
# BIYOLOJIK GEREKCELER (her parametre niye boyle):
#
# 1) INPUT = canonical isoform (her gen 1 protein)
#    Sebep: Tum isoformlari verirsen OrthoFinder her isoform'u ayri protein
#    sayar; orthogroup'lar sisirilir, gen sayilari yanlis cikar (CAFE5,
#    expansion analizi → tamamen bozulur). Bu yuzden onceki adimda her
#    (species, gene_id) icin EN UZUN isoform secildi.
#    INPUT: $RESULTS/proteins_canonical/{species}.fa
#
# 2) -S diamond
#    Sebep: BLAST'tan ~80x hizli, sensitivity kayb yok (OrthoFinder paper
#    benchmark). 510k x 510k = 260 milyar pairwise → BLAST ile haftalar,
#    DIAMOND ile saatler.
#
# 3) -M msa (tree-based orthology — KRITIK)
#    Sebep: Default 'dendroblast' BLAST score'lardan tree approximate eder,
#    hizli ama daha az dogru. 'msa' her OG icin gercek MAFFT alignment +
#    FastTree gen agaci yapar. In-paralog vs out-paralog ayrimi cok daha
#    saglikli. Salmonid 4R WGD paraloglarinin (rainbow_trout) dogru
#    yorumlanmasi, ortholog vs co-ortholog ayrimi icin kritik.
#
# 4) -A mafft + -T fasttree (msa modunda)
#    Sebep: 510k protein → muhtemelen 25k+ orthogroup → 25k MSA + 25k tree.
#    IQ-TREE her tree icin 2-5 dk = 80-200 saat. FastTree ile dakikalar.
#    Modern kalite/hiz dengesi icin standart.
#
# 5) Outgroup yok (sadece 20 teleost)
#    NOT: Tum turler Actinopterygii. Outgroup olarak gar (Lepisosteus) veya
#    coelacanth eklenebilirdi → daha guvenilir rooting. STRIDE algoritmasi
#    duplikasyon eventlerinden tur agacini koklendirecek (genelde guvenilir).
#    Eger ileride outgroup eklenirse: $RESULTS/proteins_canonical/'a yeni
#    .fa eklemek + bu scripti tekrar calistirmak yeterli.
#
# 6) HOG output (default acik)
#    Sebep: N0.tsv → root-level Hierarchical Orthogroup. Modern standart.
#    Klasik Orthogroups.tsv yerine bunu downstream analizlerde (CAFE5, dN/dS)
#    kullanacagiz.
#
# 7) Workspace clean-start
#    Sebep: Ayni input ile tekrar calistirilirsa OrthoFinder otomatik
#    "Results_<DATE>" acar. Eger workspace varsa hata verir, manuel
#    silmek lazim. Asla output silme — tum HOG ID'leri her run'da degisir.
#    Resume: orthofinder -b <WorkingDirectory> -t 64 -a 16
#
# Kaynak ihtiyaci tahmini (510k canonical protein, 20 species, -M msa):
#   CPU saat : ~64 core x 36 saat = ~2,300 CPU saat
#   Bellek   : ~150 GB peak (tree inference)
#   Disk     : ~50 GB intermediate + 10 GB output
# =====================================================================

#SBATCH --job-name=faz5_orthofinder
#SBATCH --partition=YOUR_CPU_PARTITION
#SBATCH --qos=YOUR_CPU_QOS
#SBATCH --account=YOUR_SLURM_ACCOUNT
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --mem=320G
#SBATCH --time=30:00:00
#SBATCH --output=logs/faz5_orthofinder_%j.out
#SBATCH --error=logs/faz5_orthofinder_%j.err

set -euo pipefail
source ${AQUAGENAI_WORK_ROOT}/config.sh
mkdir -p logs

# ---------------------------------------------------------------------
# Yol tanimlari
# ---------------------------------------------------------------------
INPUT_DIR=$RESULTS/proteins_canonical
OUTPUT_PARENT=$RESULTS/orthofinder
WORK_DIR=$OUTPUT_PARENT/run

# ---------------------------------------------------------------------
# Conda env (OrthoFinder kurulu)
# ---------------------------------------------------------------------
module load "$MINIFORGE_MODULE"
set +u
# OrthoFinder env: config.sh'da $ORTHOFINDER_ENV tanimlanmis olmali, yoksa BIO_ENV dene
conda activate "${ORTHOFINDER_ENV:-$BIO_ENV}"
set -u

echo "[ortho] === ORTHOFINDER FAZ 5 ==="
echo "[ortho] tarih       : $(date)"
echo "[ortho] node        : ${SLURMD_NODENAME:-?}"
echo "[ortho] cpu         : $SLURM_CPUS_PER_TASK"
echo "[ortho] orthofinder : $(orthofinder --help 2>&1 | head -2 | tail -1 || true)"
echo "[ortho] diamond     : $(diamond --version 2>&1 | head -1 || true)"
echo "[ortho] mafft       : $(mafft --version 2>&1 | head -1 || true)"
echo ""

# ---------------------------------------------------------------------
# PRE-FLIGHT KONTROLLER (biyolojik sanity check)
# ---------------------------------------------------------------------
echo "[ortho] pre-flight kontrolleri..."

if [[ ! -d "$INPUT_DIR" ]]; then
    echo "[ortho] ERR: $INPUT_DIR yok. Once canonical isoform secimini calistir."
    exit 1
fi

n_files=$(ls "$INPUT_DIR"/*.fa 2>/dev/null | wc -l)
# 20 teleost + 1 outgroup (spotted_gar) = 21 bekleniyor
EXPECTED_N=21
if [[ "$n_files" -ne "$EXPECTED_N" ]]; then
    echo "[ortho] ERR: $INPUT_DIR'de $EXPECTED_N .fa dosyasi bekleniyor, $n_files bulundu."
    ls "$INPUT_DIR"/*.fa
    exit 1
fi

echo "[ortho] $n_files canonical FASTA dosyasi:"
total_seq=0
for f in "$INPUT_DIR"/*.fa; do
    sp=$(basename "$f" .fa)
    n=$(grep -c '^>' "$f")
    total_seq=$((total_seq + n))
    flag=""
    [[ "$n" -lt 15000 || "$n" -gt 60000 ]] && flag="  ← anormal, kontrol et"
    printf "[ortho]   %-30s  %6d%s\n" "$sp" "$n" "$flag"
done
echo "[ortho] toplam canonical protein: $total_seq"

# Tipik teleost: 18-30k gen → 20 teleost + gar = ~530k bekleniyor
if [[ "$total_seq" -lt 350000 || "$total_seq" -gt 800000 ]]; then
    echo "[ortho] WARN: total $total_seq beklenen aralikta degil (350k-800k)"
fi

# Header sadeligi kontrolu (OrthoFinder duplicate header'da fail eder)
echo "[ortho] header unique kontrolu..."
for f in "$INPUT_DIR"/*.fa; do
    n_h=$(grep -c '^>' "$f")
    n_u=$(grep '^>' "$f" | awk '{print $1}' | sort -u | wc -l)
    if [[ "$n_h" -ne "$n_u" ]]; then
        echo "[ortho] ERR: $(basename $f) icinde duplicate header ($n_h vs $n_u unique)"
        exit 1
    fi
done
echo "[ortho] OK — tum header'lar unique"

# ---------------------------------------------------------------------
# WORK_DIR hazirligi
# ---------------------------------------------------------------------
if [[ -d "$WORK_DIR" ]]; then
    echo ""
    echo "[ortho] WARN: $WORK_DIR zaten var."
    echo "[ortho] Mevcut Results_* klasorleri:"
    ls -d "$WORK_DIR"/output/Results_* 2>/dev/null || echo "  (yok)"
    echo "[ortho] Devam icin: ya manuel sil, ya da resume:"
    echo "[ortho]   orthofinder -b $WORK_DIR/output/Results_*/WorkingDirectory -t 64 -a 16"
    exit 1
fi

mkdir -p "$WORK_DIR"

# Symlink olustur (input klasorunu kopyalamak yerine)
SYMLINK_DIR="$WORK_DIR/input"
mkdir -p "$SYMLINK_DIR"
for f in "$INPUT_DIR"/*.fa; do
    ln -sf "$(readlink -f $f)" "$SYMLINK_DIR/"
done
echo "[ortho] symlink hazirlandi: $SYMLINK_DIR -> $INPUT_DIR"
echo ""

# ---------------------------------------------------------------------
# ORTHOFINDER CALISTIRMA
# ---------------------------------------------------------------------
echo "[ortho] === ORTHOFINDER START $(date) ==="
echo ""

orthofinder \
    -f "$SYMLINK_DIR" \
    -o "$WORK_DIR/output" \
    -t "$SLURM_CPUS_PER_TASK" \
    -a 32 \
    -S diamond \
    -M msa \
    -A mafft \
    -T fasttree \
    -n teleost20

echo ""
echo "[ortho] === ORTHOFINDER DONE $(date) ==="

# ---------------------------------------------------------------------
# POST-RUN OZET
# ---------------------------------------------------------------------
RESULTS_DIR=$(ls -d "$WORK_DIR/output/Results_"* 2>/dev/null | head -1)

if [[ -z "$RESULTS_DIR" ]]; then
    echo "[ortho] ERR: output Results_* klasoru bulunamadi."
    exit 1
fi

echo ""
echo "[ortho] === SONUC OZET ==="
echo "[ortho] output dir : $RESULTS_DIR"

STATS_FILE="$RESULTS_DIR/Comparative_Genomics_Statistics/Statistics_PerSpecies.tsv"
if [[ -f "$STATS_FILE" ]]; then
    echo ""
    echo "[ortho] Statistics_PerSpecies.tsv (ilk 20 satir):"
    head -20 "$STATS_FILE"
fi

N0_FILE="$RESULTS_DIR/Phylogenetic_Hierarchical_Orthogroups/N0.tsv"
if [[ -f "$N0_FILE" ]]; then
    n_hog=$(($(wc -l < "$N0_FILE") - 1))
    echo ""
    echo "[ortho] N0 HOG sayisi (CAFE5 input): $n_hog"
fi

SCO_FILE="$RESULTS_DIR/Orthogroups/Orthogroups_SingleCopyOrthologues.txt"
if [[ -f "$SCO_FILE" ]]; then
    n_sco=$(wc -l < "$SCO_FILE")
    echo "[ortho] Single-copy ortholog (SCO) sayisi: $n_sco"
    echo "[ortho]   → species tree concatenated alignment icin kullanilacak"
fi

SPECIES_TREE="$RESULTS_DIR/Species_Tree/SpeciesTree_rooted.txt"
if [[ -f "$SPECIES_TREE" ]]; then
    echo ""
    echo "[ortho] STAG species tree:"
    cat "$SPECIES_TREE"
fi

echo ""
echo "[ortho] SIRADAKI ADIMLAR:"
echo "[ortho]   1) Statistics_PerSpecies'i kontrol et: '% in orthogroups' >= 95 olmali"
echo "[ortho]   2) Species tree topology bekleneni mi (3 tuna clade, flatfish clade, ...)"
echo "[ortho]   3) SCO MSA'lari concatenate → IQ-TREE concatenated species tree"
echo "[ortho]   4) Ultrametric (TreePL) → CAFE5 input"
