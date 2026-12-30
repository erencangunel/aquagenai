"""NCBI gene2go.gz -> parquet (GeneID, GO_ID, evidence, taxid)."""
from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--input",          required=True, type=Path)
    p.add_argument("--output",         required=True, type=Path)
    p.add_argument("--evidence-keep",  required=True, help="Python list as string")
    return p.parse_args()


def main() -> int:
    args = parse_args()
    evi_keep = set(eval(args.evidence_keep))  # ["EXP","IDA",...] string
    print(f"[gene2go] evidence keep = {evi_keep}")

    # gene2go format:
    # tax_id  GeneID  GO_ID   Evidence        Qualifier       GO_term Category
    df = pd.read_csv(
        args.input,
        sep="\t",
        comment="#",
        names=["tax_id", "GeneID", "GO_ID", "Evidence",
               "Qualifier", "GO_term", "PubMed", "Category"],
        dtype={"tax_id": "int64", "GeneID": "int64"},
        low_memory=False,
    )
    print(f"[gene2go] total rows = {len(df)}")

    df = df[df["Evidence"].isin(evi_keep)].copy()
    print(f"[gene2go] after evidence filter = {len(df)}")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(args.output, index=False)
    print(f"[gene2go] wrote {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
