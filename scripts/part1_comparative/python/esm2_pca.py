"""Tum turlerin ESM-2 mean-pool vektorlerini toparla, PCA ile boyut indir."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import h5py
import joblib
import numpy as np
import pandas as pd
from sklearn.decomposition import IncrementalPCA


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--inputs",       nargs="+", required=True, type=Path)
    p.add_argument("--species",      required=True, help="Python list as string")
    p.add_argument("--n-components", type=int, default=64)
    p.add_argument("--out-parquet",  required=True, type=Path)
    p.add_argument("--out-model",    required=True, type=Path)
    return p.parse_args()


def main() -> int:
    args = parse_args()
    species_list = json.loads(args.species.replace("'", '"'))

    if len(args.inputs) != len(species_list):
        raise ValueError(
            f"inputs ({len(args.inputs)}) ve species ({len(species_list)}) uyusmuyor"
        )

    # IncrementalPCA ile bellek tasmasini engelle
    ipca = IncrementalPCA(n_components=args.n_components, batch_size=4096)

    # Pass 1: fit
    for h5f in args.inputs:
        with h5py.File(h5f, "r") as h5:
            X = h5["mean_pool"]
            n = X.shape[0]
            step = 4096
            for i in range(0, n, step):
                ipca.partial_fit(X[i : i + step])
        print(f"[pca] fit pass — {h5f.name}", flush=True)

    # Pass 2: transform + stack
    rows = []
    for h5f, sp in zip(args.inputs, species_list):
        with h5py.File(h5f, "r") as h5:
            ids = h5["ids"][:]
            X = h5["mean_pool"][:]
            Z = ipca.transform(X)
        df = pd.DataFrame(Z, columns=[f"esm2_pc{i}" for i in range(args.n_components)])
        df.insert(0, "protein_id", [i.decode() if isinstance(i, bytes) else i for i in ids])
        df.insert(1, "species", sp)
        rows.append(df)
        print(f"[pca] transform — {sp} ({len(df)})", flush=True)

    out = pd.concat(rows, ignore_index=True)
    args.out_parquet.parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(args.out_parquet, index=False)
    joblib.dump(ipca, args.out_model)
    print(f"[pca] wrote {args.out_parquet} ({len(out)} rows)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
