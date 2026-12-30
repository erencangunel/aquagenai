# =====================================================================
# 04_esm2.smk — ESM-2 embedding (CPU, pretrained, fine-tune YOK)
# =====================================================================
# fair-esm ile forward pass:
#   - batch_size kucuk (CPU'da 4-8 makul)
#   - max_len 1022 — ESM-2 hard limit 1024, ortali guvenli
#   - mean-pool + opsiyonel [CLS]
# Cikis: per-protein 1280-dim vektor, HDF5'e yazilir.
# =====================================================================

rule esm2_embed_chunk:
    input:
        faa = RESULTS / "proteins/{species}/chunks/chunk_{i}.faa",
    output:
        h5 = RESULTS / "embeddings/esm2/{species}/chunk_{i}.h5",
    params:
        model      = config["tools"]["esm2"]["model"],
        batch_size = config["tools"]["esm2"]["batch_size"],
        max_len    = config["tools"]["esm2"]["max_len"],
        pooling    = config["tools"]["esm2"]["pooling"],
        dtype      = config["tools"]["esm2"]["dtype"],
        model_cache = str(RESOURCES / "hf_cache"),   # HuggingFace cache
    log:
        LOGS / "esm2/{species}/chunk_{i}.log",
    benchmark:
        BENCH / "esm2/{species}/chunk_{i}.tsv"
    conda:
        ML_ENV
    threads: config["tools"]["esm2"]["threads"]
    shell:
        r"""
        mkdir -p $(dirname {output.h5})
        export HF_HOME={params.model_cache}
        export TORCH_HOME={params.model_cache}
        export OMP_NUM_THREADS={threads}
        export MKL_NUM_THREADS={threads}

        python workflow/scripts/esm2_embed.py \
            --input {input.faa} \
            --output {output.h5} \
            --model {params.model} \
            --batch-size {params.batch_size} \
            --max-len {params.max_len} \
            --pooling {params.pooling} \
            --dtype {params.dtype} \
            --threads {threads} \
            > {log} 2>&1
        """

rule esm2_merge:
    input:
        lambda wc: [
            str(RESULTS / f"embeddings/esm2/{wc.species}/chunk_{i}.h5")
            for i in chunks_for(wc.species)
        ],
    output:
        h5 = RESULTS / "embeddings/esm2/{species}.h5",
    log:
        LOGS / "esm2/{species}.merge.log",
    conda:
        ML_ENV
    threads: 4
    shell:
        r"""
        mkdir -p $(dirname {output.h5})
        python workflow/scripts/esm2_merge.py \
            --inputs {input} \
            --output {output.h5} \
            > {log} 2>&1
        """
