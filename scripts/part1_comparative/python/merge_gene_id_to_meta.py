#!/usr/bin/env python3
"""
protein_meta_table_v2.tsv.gz + protein_gene_map/{species}.tsv
    → protein_meta_table_v3.tsv.gz

- gene_map dedup (transcript-level → protein-level)
- meta protein_id versiyonu (.N) strip edilerek join
- yeni kolonlar: gene_id, gene_symbol, product

Kullanim:
    python merge_gene_id_to_meta.py
"""

from __future__ import annotations
import os
from pathlib import Path
import pandas as pd


def main() -> None:
    results = Path(os.environ.get("RESULTS", "results"))
    meta_in  = results / "tables/protein_meta/protein_meta_table_v2.tsv.gz"
    map_dir  = results / "tables/protein_gene_map"
    meta_out = results / "tables/protein_meta/protein_meta_table_v3.tsv.gz"

    # 1. Gene map yukle + dedup
    print("[merge] gene_map yukleniyor...", flush=True)
    parts = []
    for f in sorted(map_dir.glob("*.tsv")):
        species = f.stem
        df = pd.read_csv(f, sep="\t", dtype={"gene_id": str})
        df["species"] = species
        before = len(df)
        df = df.drop_duplicates("protein_id")
        parts.append(df)
        print(f"  {species:30s}  {before:>7} → {len(df):>7} unique", flush=True)

    gmap = pd.concat(parts, ignore_index=True)
    print(f"[merge] toplam gene_map: {len(gmap):,} unique protein", flush=True)

    # 2. Meta yukle
    print(f"[merge] meta yukleniyor: {meta_in}", flush=True)
    meta = pd.read_csv(meta_in, sep="\t", low_memory=False)
    print(f"[merge] meta: {len(meta):,} satir, {meta['species'].nunique()} species", flush=True)

    # 3. Versiyon strip (meta tarafinda)
    meta["_pid_strip"] = meta["protein_id"].str.replace(r"\.\d+$", "", regex=True)

    # 4. Join
    join_df = gmap[["species", "protein_id", "gene_id", "gene_symbol", "product"]].rename(
        columns={"protein_id": "_pid_strip"}
    )
    merged = meta.merge(join_df, on=["species", "_pid_strip"], how="left")
    merged = merged.drop(columns=["_pid_strip"])

    # 5. Stats
    n_with_gene = merged["gene_id"].notna().sum()
    pct = 100 * n_with_gene / len(merged)
    print(f"[merge] gene_id atanmis: {n_with_gene:,}/{len(merged):,} ({pct:.1f}%)", flush=True)

    if n_with_gene < len(merged):
        missing = merged[merged["gene_id"].isna()]
        print(f"[merge] eksik gene_id ornekleri:", flush=True)
        print(missing[["species", "protein_id"]].head(5).to_string(index=False), flush=True)

    # 6. Kolon sirasi: species, protein_id, gene_id, gene_symbol, product, ...digerleri
    front = ["species", "protein_id", "gene_id", "gene_symbol", "product"]
    rest = [c for c in merged.columns if c not in front]
    merged = merged[front + rest]

    # 7. Yaz
    meta_out.parent.mkdir(parents=True, exist_ok=True)
    merged.to_csv(meta_out, sep="\t", index=False, compression="gzip")
    print(f"[merge] yazildi: {meta_out}", flush=True)

    # Genel ozet
    print("\n[merge] === GENEL OZET ===")
    print(f"  Toplam protein     : {len(merged):,}")
    print(f"  Unique gene        : {merged['gene_id'].nunique():,}")
    print(f"  Unique gene_symbol : {merged['gene_symbol'].nunique():,}")
    isoforms = merged.groupby(["species", "gene_id"]).size()
    print(f"  Mean isoform/gene  : {isoforms.mean():.2f}")
    print(f"  Max isoform        : {isoforms.max()} ({merged.loc[merged['gene_id'] == isoforms.idxmax()[1], 'gene_symbol'].iloc[0]})")


if __name__ == "__main__":
    main()
