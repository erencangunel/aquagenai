# =====================================================================
# 01_qc.smk — kalite kontrol (BUSCO + seqkit stats)
# =====================================================================
# BUSCO actinopterygii_odb10 lineage'inde protein modunda calistirilir.
# QUAST assembly kalitesi icin; istersen ayri bir kurala tasinabilir.
# =====================================================================

rule run_busco:
    input:
        faa = RESULTS / "proteins/{species}/protein.faa",
    output:
        summary = RESULTS / "qc/busco/{species}/short_summary.txt",
    params:
        out_dir = lambda wc: str(RESULTS / f"qc/busco/{wc.species}"),
        lineage = config["databases"]["busco_lineage"],
        mode    = config["tools"]["busco"]["mode"],
    log:
        LOGS / "busco/{species}.log",
    benchmark:
        BENCH / "busco/{species}.tsv"
    conda:
        BIO_ENV
    threads: config["tools"]["busco"]["cpu"]
    shell:
        r"""
        rm -rf {params.out_dir}
        mkdir -p $(dirname {params.out_dir})
        busco \
            --in {input.faa} \
            --out_path $(dirname {params.out_dir}) \
            --out $(basename {params.out_dir}) \
            --lineage_dataset {params.lineage} \
            --mode {params.mode} \
            --cpu {threads} \
            --offline \
            --force \
            > {log} 2>&1
        # standardize — BUSCO default adi "short_summary.specific.*.txt"
        cp {params.out_dir}/short_summary.specific.*.txt {output.summary}
        """

rule seqkit_stats:
    input:
        faa = RESULTS / "proteins/{species}/protein.faa",
    output:
        tsv = RESULTS / "qc/seqkit/{species}.stats.tsv",
    log:
        LOGS / "seqkit/{species}.log",
    conda:
        BIO_ENV
    threads: 2
    shell:
        r"""
        mkdir -p $(dirname {output.tsv})
        seqkit stats -a -T -j {threads} {input.faa} > {output.tsv} 2> {log}
        """
