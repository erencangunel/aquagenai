# =====================================================================
# 05_gold.smk — FAZ 2: Gold standard labels
# =====================================================================
# Iki kaynak:
#   1. NCBI gene2go      → GeneID -> GO (tur-ozel, experimental evidence)
#   2. UniProt GOA       → UniProt -> GO (DIAMOND best-hit ile aktar)
# Her proteine: GO set'i + evidence code + kaynak.
# =====================================================================

rule parse_gene2go:
    input:
        gene2go = config["databases"]["gene2go"],
    output:
        parquet = RESULTS / "labels/gene2go.parquet",
    params:
        evidence = config["gold_standard"]["evidence_keep"],
    log:
        LOGS / "gold/parse_gene2go.log",
    benchmark:
        BENCH / "gold/parse_gene2go.tsv"
    conda:
        ML_ENV
    threads: 2
    shell:
        r"""
        mkdir -p $(dirname {output.parquet})
        python workflow/scripts/parse_gene2go.py \
            --input {input.gene2go} \
            --output {output.parquet} \
            --evidence-keep "{params.evidence}" \
            > {log} 2>&1
        """

rule parse_goa_uniprot:
    input:
        gaf = config["databases"]["goa_uniprot"],
    output:
        parquet = RESULTS / "labels/goa_uniprot.parquet",
    params:
        evidence = config["gold_standard"]["evidence_keep"],
    log:
        LOGS / "gold/parse_goa.log",
    benchmark:
        BENCH / "gold/parse_goa.tsv"
    conda:
        ML_ENV
    threads: 2
    shell:
        r"""
        mkdir -p $(dirname {output.parquet})
        python workflow/scripts/parse_goa.py \
            --input {input.gaf} \
            --output {output.parquet} \
            --evidence-keep "{params.evidence}" \
            > {log} 2>&1
        """

rule build_labels:
    input:
        gene2go   = RESULTS / "labels/gene2go.parquet",
        goa       = RESULTS / "labels/goa_uniprot.parquet",
        diamond   = expand(RESULTS / "annotations/diamond/{species}.swissprot.tsv", species=SPECIES),
        gffs      = lambda wc: [gff_gz(s) for s in SPECIES],
        go_obo    = config["databases"]["go_obo"],
    output:
        parquet = RESULTS / "labels/gold_standard.parquet",
    params:
        species      = SPECIES,
        min_per_term = config["gold_standard"]["min_per_term"],
    log:
        LOGS / "gold/build_labels.log",
    benchmark:
        BENCH / "gold/build_labels.tsv"
    conda:
        ML_ENV
    threads: 4
    shell:
        r"""
        mkdir -p $(dirname {output.parquet})
        python workflow/scripts/build_labels.py \
            --gene2go {input.gene2go} \
            --goa {input.goa} \
            --diamond-dir {RESULTS}/annotations/diamond \
            --genomes-dir {GENOMES_DIR} \
            --species "{params.species}" \
            --go-obo {input.go_obo} \
            --min-per-term {params.min_per_term} \
            --output {output.parquet} \
            > {log} 2>&1
        """
