# =====================================================================
# 02_chunk.smk — protein.faa → sabit boyutta chunk'lar (checkpoint)
# =====================================================================
# Chunk sayisi proteome buyuklugune gore dinamik. Snakemake'in
# `checkpoint` mekanizmasi ile runtime'da DAG genisler.
# Hem InterProScan/eggNOG (HPC module) hem ESM-2 (ml env) bu
# chunk'lardan paralel beslenir.
# =====================================================================

checkpoint chunk_proteome:
    input:
        faa = RESULTS / "proteins/{species}/protein.faa",
    output:
        chunk_dir = directory(RESULTS / "proteins/{species}/chunks"),
    params:
        size = config["chunking"]["proteins_per_chunk"],
    log:
        LOGS / "chunk/{species}.log",
    benchmark:
        BENCH / "chunk/{species}.tsv"
    conda:
        BIO_ENV
    threads: 2
    shell:
        r"""
        mkdir -p {output.chunk_dir}
        seqkit split2 \
            --by-size {params.size} \
            --by-size-prefix chunk_ \
            --extension ".faa" \
            --out-dir {output.chunk_dir} \
            {input.faa} \
            > {log} 2>&1
        # seqkit split2 chunk_001.faa, chunk_002.faa ... uretir
        # Numara formatini sadelestir: chunk_001.faa -> chunk_1.faa gibi
        # (yoksa wildcard'lar karisir). Python tarafinda int() ile parse edecegiz.
        """
