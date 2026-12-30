# =====================================================================
# common.smk — paylasilan sabitler ve helper fonksiyonlar
# =====================================================================

from pathlib import Path

# ---------------------------------------------------------------------
# Yol sabitleri
# ---------------------------------------------------------------------
WORK_ROOT   = Path(config["paths"]["work_root"])
DATA_ROOT   = Path(config["paths"]["data_root"])
GENOMES_DIR = Path(config["paths"]["genomes_dir"])
RESOURCES   = Path(config["paths"]["resources"])
RESULTS     = Path(config["paths"]["results"])
BENCH       = Path(config["paths"]["benchmarks"])
LOGS        = Path(config["paths"]["logs"])
SCRATCH     = Path(config["paths"]["scratch"])

# ---------------------------------------------------------------------
# Tur listesi
# ---------------------------------------------------------------------
SPECIES = config["species"]

# ---------------------------------------------------------------------
# Env isimleri / modul isimleri
# ---------------------------------------------------------------------
BIO_ENV    = config["conda_envs"]["bio"]
ML_ENV     = config["conda_envs"]["ml"]
EGGNOG_MOD = config["envmodules"]["eggnog_mapper"]

# ---------------------------------------------------------------------
# Tur dir'i icinde dosya kesfi
# ---------------------------------------------------------------------
def _one(pattern: str, species: str) -> str:
    hits = sorted((GENOMES_DIR / species).glob(pattern))
    if len(hits) != 1:
        raise ValueError(
            f"{species}: '{pattern}' icin 1 dosya bekleniyor, {len(hits)} bulundu. "
            f"Dir: {GENOMES_DIR / species}"
        )
    return str(hits[0])

def protein_gz(species: str) -> str:
    return _one("*_protein.faa.gz", species)

def genomic_gz(species: str) -> str:
    return _one("*_genomic.fna.gz", species)

def gff_gz(species: str) -> str:
    return _one("*_genomic.gff.gz", species)

# ---------------------------------------------------------------------
# Chunking helper: checkpoint sonrasi chunk dosyalarini bulur
# ---------------------------------------------------------------------
def chunks_for(species: str) -> list[str]:
    """Resolve after `checkpoints.chunk_proteome` completes."""
    ck = checkpoints.chunk_proteome.get(species=species).output[0]
    # output[0] = results/proteins/{species}/chunks  (dir)
    chunk_dir = Path(ck)
    return sorted(p.stem.split("_")[-1] for p in chunk_dir.glob("chunk_*.faa"))

def chunk_files(species: str, tool: str, ext: str) -> list[str]:
    """Build the list of per-chunk output files for aggregation."""
    ids = chunks_for(species)
    return [str(RESULTS / f"annotations/{tool}/{species}/chunk_{i}.{ext}") for i in ids]
