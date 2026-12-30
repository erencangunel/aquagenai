# =====================================================================
# 03_annotate.smk — FAZ 1: klasik anotasyon (4 tool)
# =====================================================================
# Paralelizasyon stratejisi:
#   - HMMER, InterProScan, eggNOG → CHUNK bazinda
#   - DIAMOND                     → tum proteome bir seferde (hizli)
# Her tool icin chunk'lar birlestirilip tur-basi tek dosya cikar.
# =====================================================================

# ---------------------------------------------------------------------
# HMMER (Pfam)
# ---------------------------------------------------------------------
rule hmmer_pfam_chunk:
    input:
        faa = RESULTS / "proteins/{species}/chunks/chunk_{i}.faa",
    output:
        tbl = RESULTS / "annotations/hmmer/{species}/chunk_{i}.tbl",
    params:
        db     = config["databases"]["pfam"],
        evalue = config["tools"]["hmmer"]["evalue"],
    log:
        LOGS / "hmmer/{species}/chunk_{i}.log",
    benchmark:
        BENCH / "hmmer/{species}/chunk_{i}.tsv"
    conda:
        BIO_ENV
    threads: config["tools"]["hmmer"]["cpu"]
    shell:
        r"""
        mkdir -p $(dirname {output.tbl})
        hmmscan \
            --cpu {threads} \
            --domtblout {output.tbl} \
            -E {params.evalue} \
            --noali \
            {params.db} {input.faa} \
            > /dev/null 2> {log}
        """

rule hmmer_pfam_merge:
    input:
        lambda wc: chunk_files(wc.species, "hmmer", "tbl"),
    output:
        tbl = RESULTS / "annotations/hmmer/{species}.pfam.tbl",
    log:
        LOGS / "hmmer/{species}.merge.log",
    conda:
        BIO_ENV
    threads: 1
    shell:
        r"""
        mkdir -p $(dirname {output.tbl})
        # HMMER domtbl — comment satirlari sadece ilk dosyadan
        (head -n 3 {input[0]} && \
         for f in {input}; do grep -v '^#' $f; done) > {output.tbl} 2> {log}
        """

# ---------------------------------------------------------------------
# DIAMOND (Swiss-Prot) — tum proteome tek seferde
# ---------------------------------------------------------------------
rule diamond_swissprot:
    input:
        faa = RESULTS / "proteins/{species}/protein.faa",
    output:
        tsv = RESULTS / "annotations/diamond/{species}.swissprot.tsv",
    params:
        db              = config["databases"]["swissprot_dmnd"],
        evalue          = config["tools"]["diamond"]["evalue"],
        max_target_seqs = config["tools"]["diamond"]["max_target_seqs"],
        sens_flag       = config["tools"]["diamond"]["sensitivity"],
    log:
        LOGS / "diamond/{species}.log",
    benchmark:
        BENCH / "diamond/{species}.tsv"
    conda:
        BIO_ENV
    threads: config["tools"]["diamond"]["cpu"]
    shell:
        r"""
        mkdir -p $(dirname {output.tsv})
        diamond blastp \
            --query {input.faa} \
            --db {params.db} \
            --out {output.tsv} \
            --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle \
            --evalue {params.evalue} \
            --max-target-seqs {params.max_target_seqs} \
            {params.sens_flag} \
            --threads {threads} \
            > {log} 2>&1
        """

# ---------------------------------------------------------------------
# InterProScan (CHUNK)
# ---------------------------------------------------------------------
rule interproscan_chunk:
    input:
        faa = RESULTS / "proteins/{species}/chunks/chunk_{i}.faa",
    output:
        tsv = RESULTS / "annotations/interpro/{species}/chunk_{i}.tsv",
    params:
        home  = config["databases"]["interpro_home"],
        apps  = config["tools"]["interproscan"]["applications"],
        extra = config["tools"]["interproscan"]["extra_flags"],
        tmp   = lambda wc: str(SCRATCH / f"ips/{wc.species}/chunk_{wc.i}"),
    log:
        LOGS / "interpro/{species}/chunk_{i}.log",
    benchmark:
        BENCH / "interpro/{species}/chunk_{i}.tsv"
    conda:
        BIO_ENV
    threads: config["tools"]["interproscan"]["cpu"]
    shell:
        r"""
        mkdir -p $(dirname {output.tsv}) {params.tmp}
        {params.home}/interproscan.sh \
            -i {input.faa} \
            -f tsv \
            -o {output.tsv} \
            -appl {params.apps} \
            -cpu {threads} \
            -T {params.tmp} \
            {params.extra} \
            > {log} 2>&1
        rm -rf {params.tmp}
        """

rule interproscan_merge:
    input:
        lambda wc: chunk_files(wc.species, "interpro", "tsv"),
    output:
        tsv = RESULTS / "annotations/interpro/{species}.tsv",
    log:
        LOGS / "interpro/{species}.merge.log",
    conda:
        BIO_ENV
    threads: 1
    shell:
        r"""
        mkdir -p $(dirname {output.tsv})
        cat {input} > {output.tsv} 2> {log}
        """

# ---------------------------------------------------------------------
# eggNOG-mapper (CHUNK) — HPC module
# ---------------------------------------------------------------------
rule eggnog_mapper_chunk:
    input:
        faa = RESULTS / "proteins/{species}/chunks/chunk_{i}.faa",
    output:
        annot = RESULTS / "annotations/eggnog/{species}/chunk_{i}.emapper.annotations",
    params:
        db      = config["databases"]["eggnog_data"],
        tax     = config["tools"]["eggnog_mapper"]["tax_scope"],
        evi     = config["tools"]["eggnog_mapper"]["go_evidence"],
        out_dir = lambda wc: str(RESULTS / f"annotations/eggnog/{wc.species}"),
        prefix  = "chunk_{i}",
        tmp     = lambda wc: str(SCRATCH / f"eggnog/{wc.species}/chunk_{wc.i}"),
    log:
        LOGS / "eggnog/{species}/chunk_{i}.log",
    benchmark:
        BENCH / "eggnog/{species}/chunk_{i}.tsv"
    envmodules:
        EGGNOG_MOD
    threads: config["tools"]["eggnog_mapper"]["cpu"]
    shell:
        r"""
        mkdir -p {params.out_dir} {params.tmp}
        emapper.py \
            -i {input.faa} \
            --data_dir {params.db} \
            --output {params.prefix} \
            --output_dir {params.out_dir} \
            --tax_scope {params.tax} \
            --go_evidence {params.evi} \
            --target_orthologs all \
            --cpu {threads} \
            --temp_dir {params.tmp} \
            --override \
            > {log} 2>&1
        rm -rf {params.tmp}
        """

rule eggnog_mapper_merge:
    input:
        lambda wc: chunk_files(wc.species, "eggnog", "emapper.annotations"),
    output:
        annot = RESULTS / "annotations/eggnog/{species}.emapper.annotations",
    log:
        LOGS / "eggnog/{species}.merge.log",
    conda:
        BIO_ENV
    threads: 1
    shell:
        r"""
        mkdir -p $(dirname {output.annot})
        # eggNOG annotations dosyasinda header '##' ile baslar, veri '#query'
        # header'i ilk chunk'tan al, veri satirlarini hepsinden topla
        (grep -E '^##'  {input[0]} ; \
         grep -E '^#query' {input[0]} ; \
         for f in {input}; do grep -vE '^#' $f; done) \
            > {output.annot} 2> {log}
        """
