source ${CONDA_PROFILE}

export WORK_ROOT=${AQUAGENAI_WORK_ROOT}
export DATA_ROOT=${AQUAGENAI_DATA_ROOT}
export GENOMES_DIR=$DATA_ROOT/genomes
export RESOURCES=$DATA_ROOT/databases
export RESULTS=$WORK_ROOT/results
export LOGS=$WORK_ROOT/logs
export BENCH=$WORK_ROOT/benchmarks
export SCRATCH=${SCRATCH_ROOT}    
export PYTHON_DIR=$WORK_ROOT/python   # python helper'lar

mkdir -p $RESULTS $LOGS $BENCH $SCRATCH   


export PFAM=$RESOURCES/pfam/Pfam-A.hmm
export PFAM2GO=$RESOURCES/pfam/pfam2go.txt
export SWISSPROT_DMND=$RESOURCES/uniprot/swissprot.dmnd
export EGGNOG_DATA=${EGGNOG_DATA_DIR}
export INTERPRO_HOME=$RESOURCES/interproscan/interproscan-5.68-100.0
export GENE2GO=$RESOURCES/ncbi/gene2go.gz
export GOA_UNIPROT=$RESOURCES/uniprot/goa_uniprot_all.gaf.gz
export GO_OBO=$RESOURCES/go/go-basic.obo
export BUSCO_LINEAGE=$RESOURCES/busco/lineages/actinopterygii_odb12
export HF_CACHE=$DATA_ROOT/models/huggingface


export BIO_ENV=${BIO_ENV}
export ML_ENV=${ML_ENV}
export EGGNOG_MODULE=eggnog-mapper/2.1.12
export MINIFORGE_MODULE=miniforge/24.3.0-0
# ---------------------------------------------------------------------
# Chunking + ESM-2
# ---------------------------------------------------------------------
export CHUNK_SIZE=500
export ESM2_MODEL=esm2_t33_650M_UR50D
export ESM2_BATCH=4
export ESM2_MAX_LEN=1022

# ---------------------------------------------------------------------
# Species helper
# ---------------------------------------------------------------------
export SPECIES_FILE=$WORK_ROOT/species.txt

# $1 = index (0-bazli), returns species name
get_species() {
    sed -n "$(( $1 + 1 ))p" "$SPECIES_FILE"
}

# $1 = species, returns glob match for protein.faa.gz
get_protein_gz() {
    local sp=$1
    local hits=( "$GENOMES_DIR/$sp"/*_protein.faa.gz )
    [[ ${#hits[@]} -ne 1 ]] && { echo "ERR: $sp icin 1 protein.faa.gz beklenir, ${#hits[@]} bulundu" >&2; exit 1; }
    echo "${hits[0]}"
}

get_gff_gz() {
    local sp=$1
    local hits=( "$GENOMES_DIR/$sp"/*_genomic.gff.gz )
    [[ ${#hits[@]} -ne 1 ]] && { echo "ERR: $sp icin 1 gff.gz beklenir" >&2; exit 1; }
    echo "${hits[0]}"
}

# ---------------------------------------------------------------------
# Ortak SLURM defaults — scriptler SBATCH header'inda override edebilir
# ---------------------------------------------------------------------
export SBATCH_ACCOUNT=YOUR_SLURM_ACCOUNT
export SBATCH_PARTITION_SHORT=short
export SBATCH_PARTITION_MEDIUM=medium
export SBATCH_PARTITION_LONG=long
