"""Chunk HDF5 embedding dosyalarini tek tur dosyasinda birlestir."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import h5py
import numpy as np


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--inputs", nargs="+", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    return p.parse_args()


def main() -> int:
    args = parse_args()
    total = 0
    dim = None
    for f in args.inputs:
        with h5py.File(f, "r") as h5:
            total += h5["mean_pool"].shape[0]
            if dim is None:
                dim = h5["mean_pool"].shape[1]
                dtype = h5["mean_pool"].dtype

    print(f"[merge] total={total} dim={dim}")
    args.output.parent.mkdir(parents=True, exist_ok=True)

    with h5py.File(args.output, "w") as out:
        ids_ds = out.create_dataset(
            "ids", (total,), dtype=h5py.string_dtype(encoding="utf-8")
        )
        emb_ds = out.create_dataset(
            "mean_pool", (total, dim), dtype=dtype, chunks=(min(total, 256), dim)
        )
        cursor = 0
        for f in sorted(args.inputs):
            with h5py.File(f, "r") as h5:
                n = h5["mean_pool"].shape[0]
                ids_ds[cursor : cursor + n] = h5["ids"][:]
                emb_ds[cursor : cursor + n] = h5["mean_pool"][:]
                cursor += n
                print(f"[merge] +{n} from {f.name}  (cursor={cursor})")
    print(f"[merge] wrote {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
