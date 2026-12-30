"""UniProt GOA gaf.gz -> parquet (UniProtKB, GO_ID, evidence, taxid)."""
from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

import pandas as pd


GAF_COLUMNS = [
    "DB", "DB_Object_ID", "DB_Object_Symbol", "Qualifier", "GO_ID",
    "DB_Reference", "Evidence", "With_From", "Aspect", "DB_Object_Name",
    "Synonym", "DB_Object_Type", "Taxon", "Date", "Assigned_By",
    "Annotation_Extension", "Gene_Product_Form_ID",
]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--input",         required=True, type=Path)
    p.add_argument("--output",        required=True, type=Path)
    p.add_argument("--evidence-keep", required=True)
    p.add_argument("--chunksize",     type=int, default=2_000_000)
    return p.parse_args()


def main() -> int:
    args = parse_args()
    evi_keep = set(eval(args.evidence_keep))
    print(f"[goa] evidence keep = {evi_keep}")

    args.output.parent.mkdir(parents=True, exist_ok=True)

    # goa_uniprot_all.gaf.gz buyuk (~100GB uncompressed) — chunked oku
    frames = []
    opener = gzip.open if str(args.input).endswith(".gz") else open
    with opener(args.input, "rt") as fh:
        reader = pd.read_csv(
            fh, sep="\t", comment="!", names=GAF_COLUMNS,
            dtype=str, chunksize=args.chunksize, low_memory=False,
        )
        for n, chunk in enumerate(reader, 1):
            chunk = chunk[chunk["Evidence"].isin(evi_keep)]
            chunk = chunk[["DB", "DB_Object_ID", "GO_ID", "Evidence", "Aspect", "Taxon"]]
            frames.append(chunk)
            print(f"[goa] chunk {n}: kept {len(chunk)}", flush=True)

    out = pd.concat(frames, ignore_index=True)
    print(f"[goa] total kept = {len(out)}")
    out.to_parquet(args.output, index=False)
    print(f"[goa] wrote {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
