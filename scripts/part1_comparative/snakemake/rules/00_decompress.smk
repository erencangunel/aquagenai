# =====================================================================
# 00_decompress.smk — protein.faa.gz → temizlenmis protein.faa
# =====================================================================
# Girdiyi *bir kez* temizleriz; sonraki tum kurallar bu canonical
# dosyadan besleniyor. Stop codon (*) ve selenocysteine (U) temizligi
# InterProScan ve ESM-2'yi rahatlatir.
# =====================================================================

rule decompress_proteome:
    input:
        gz = lambda wc: protein_gz(wc.species),
    output:
        faa = RESULTS / "proteins/{species}/protein.faa",
    log:
        LOGS / "decompress/{species}.log",
    benchmark:
        BENCH / "decompress/{species}.tsv"
    conda:
        BIO_ENV
    threads: 2
    shell:
        r"""
        mkdir -p $(dirname {output.faa})
        # 1) decompress, 2) stop codon (*) sil, 3) selenocysteine U -> X
        seqkit seq --remove-gaps {input.gz} 2> {log} \
          | seqkit replace -s -p '\*' -r '' 2>> {log} \
          | seqkit replace -s -p 'U' -r 'X' 2>> {log} \
          > {output.faa}
        echo "n_seqs=$(seqkit stats -T {output.faa} | awk 'NR==2 {{print $4}}')" >> {log}
        """
