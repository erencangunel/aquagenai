# =====================================================================
# 06_features.smk — FAZ 3: Meta-feature tablosu
# =====================================================================
# Tum tool ciktilari + ESM-2 embedding istatistikleri + ek oz. →
# train/val/test ayrimi ile etiketli parquet. ML tarafi (Snakemake DISI)
# bu dosyadan besleniyor.
# =====================================================================

# Her tur icin anotasyonlari tek tabloda topla
rule aggregate_tool_outputs:
    input:
        hmmer    = RESULTS / "annotations/hmmer/{species}.pfam.tbl",
        diamond  = RESULTS / "annotations/diamond/{species}.swissprot.tsv",
        interpro = RESULTS / "annotations/interpro/{species}.tsv",
        eggnog   = RESULTS / "annotations/eggnog/{species}.emapper.annotations",
        pfam2go  = config["databases"]["pfam2go"],
        go_obo   = config["databases"]["go_obo"],
    output:
        parquet = RESULTS / "annotations/aggregated/{species}.parquet",
    log:
        LOGS / "features/aggregate/{species}.log",
    benchmark:
        BENCH / "features/aggregate/{species}.tsv"
    conda:
        ML_ENV
    threads: 4
    shell:
        r"""
        mkdir -p $(dirname {output.parquet})
        python workflow/scripts/aggregate_annotations.py \
            --species {wildcards.species} \
            --hmmer {input.hmmer} \
            --diamond {input.diamond} \
            --interpro {input.interpro} \
            --eggnog {input.eggnog} \
            --pfam2go {input.pfam2go} \
            --go-obo {input.go_obo} \
            --output {output.parquet} \
            > {log} 2>&1
        """

# ESM-2 1280-dim -> N-dim PCA (CPU'da GBM icin sindirilebilir)
rule esm2_pca:
    input:
        h5s = expand(RESULTS / "embeddings/esm2/{species}.h5", species=SPECIES),
    output:
        parquet = RESULTS / "embeddings/esm2_pca.parquet",
        model   = RESULTS / "embeddings/esm2_pca.joblib",
    params:
        n_components = config["features"]["esm2_pca_components"],
        species      = SPECIES,
    log:
        LOGS / "features/esm2_pca.log",
    benchmark:
        BENCH / "features/esm2_pca.tsv"
    conda:
        ML_ENV
    threads: 8
    shell:
        r"""
        mkdir -p $(dirname {output.parquet})
        python workflow/scripts/esm2_pca.py \
            --inputs {input.h5s} \
            --species "{params.species}" \
            --n-components {params.n_components} \
            --out-parquet {output.parquet} \
            --out-model {output.model} \
            > {log} 2>&1
        """

# Nihai meta-feature tablosu
rule build_meta_features:
    input:
        aggregated = expand(RESULTS / "annotations/aggregated/{species}.parquet", species=SPECIES),
        esm2_pca   = RESULTS / "embeddings/esm2_pca.parquet",
        labels     = RESULTS / "labels/gold_standard.parquet",
        go_obo     = config["databases"]["go_obo"],
    output:
        parquet = RESULTS / "meta_features.parquet",
        summary = RESULTS / "meta_features.summary.json",
    params:
        test_species    = config["split"]["test_species"],
        val_species     = config["split"]["val_species"],
        score_aggs      = config["features"]["score_aggregations"],
        extra_features  = config["features"]["extra_features"],
    log:
        LOGS / "features/build_meta_features.log",
    benchmark:
        BENCH / "features/build_meta_features.tsv"
    conda:
        ML_ENV
    threads: 8
    shell:
        r"""
        python workflow/scripts/build_meta_features.py \
            --aggregated {input.aggregated} \
            --esm2-pca {input.esm2_pca} \
            --labels {input.labels} \
            --go-obo {input.go_obo} \
            --test-species "{params.test_species}" \
            --val-species "{params.val_species}" \
            --score-aggs "{params.score_aggs}" \
            --extra-features "{params.extra_features}" \
            --output {output.parquet} \
            --summary {output.summary} \
            > {log} 2>&1
        """
