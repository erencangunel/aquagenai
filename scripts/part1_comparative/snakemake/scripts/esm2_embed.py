"""ESM-2 CPU embedding (pretrained, fine-tune YOK).

fair-esm ile forward pass, per-protein mean-pool vektoru HDF5'e yazar.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import h5py
import numpy as np
import torch
from Bio import SeqIO


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--input",      required=True, type=Path)
    p.add_argument("--output",     required=True, type=Path)
    p.add_argument("--model",      default="esm2_t33_650M_UR50D")
    p.add_argument("--batch-size", type=int, default=4)
    p.add_argument("--max-len",    type=int, default=1022)
    p.add_argument("--pooling",    choices=["mean", "cls", "both"], default="mean")
    p.add_argument("--dtype",      choices=["float32", "float16"], default="float32")
    p.add_argument("--threads",    type=int, default=16)
    return p.parse_args()


def load_model(name: str):
    import esm
    registry = {
        "esm2_t33_650M_UR50D": esm.pretrained.esm2_t33_650M_UR50D,
        "esm2_t30_150M_UR50D": esm.pretrained.esm2_t30_150M_UR50D,
        "esm2_t12_35M_UR50D":  esm.pretrained.esm2_t12_35M_UR50D,
        "esm2_t6_8M_UR50D":    esm.pretrained.esm2_t6_8M_UR50D,
    }
    if name not in registry:
        raise ValueError(f"Bilinmeyen model: {name}")
    model, alphabet = registry[name]()
    model.eval()
    return model, alphabet


def batched(iterable, size):
    batch = []
    for item in iterable:
        batch.append(item)
        if len(batch) == size:
            yield batch
            batch = []
    if batch:
        yield batch


def main() -> int:
    args = parse_args()
    torch.set_num_threads(args.threads)

    print(f"[esm2] model={args.model} batch={args.batch_size} max_len={args.max_len}")

    model, alphabet = load_model(args.model)
    batch_converter = alphabet.get_batch_converter()
    repr_layer = model.num_layers

    seqs = [
        (rec.id, str(rec.seq)[: args.max_len])
        for rec in SeqIO.parse(args.input, "fasta")
    ]
    print(f"[esm2] n_seqs={len(seqs)}")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    embed_dim = model.embed_dim

    dtype = np.float32 if args.dtype == "float32" else np.float16
    with h5py.File(args.output, "w") as h5:
        ids_ds = h5.create_dataset(
            "ids", (len(seqs),), dtype=h5py.string_dtype(encoding="utf-8")
        )
        emb_ds = h5.create_dataset(
            "mean_pool", (len(seqs), embed_dim), dtype=dtype, chunks=(min(len(seqs), 128), embed_dim),
        )
        idx = 0
        for batch in batched(seqs, args.batch_size):
            labels, _strs, tokens = batch_converter(batch)
            with torch.no_grad():
                out = model(tokens, repr_layers=[repr_layer], return_contacts=False)
            reps = out["representations"][repr_layer]  # (B, L, D)
            # mean-pool, padding'leri disla
            mask = (tokens != alphabet.padding_idx).unsqueeze(-1).float()
            pooled = (reps * mask).sum(1) / mask.sum(1).clamp(min=1)
            pooled_np = pooled.cpu().numpy().astype(dtype)

            for lbl, vec in zip(labels, pooled_np):
                ids_ds[idx] = lbl
                emb_ds[idx] = vec
                idx += 1
            print(f"[esm2] {idx}/{len(seqs)}", flush=True)

    print(f"[esm2] wrote {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
