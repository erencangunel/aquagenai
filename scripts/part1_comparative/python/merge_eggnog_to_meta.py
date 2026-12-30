#!/usr/bin/env python3
"""
eggNOG-mapper sonuçlarini protein_meta_table_v3'e ekle.

Input:
    $RESULTS/tables/protein_meta/protein_meta_table_v3.tsv.gz
    $RESULTS/annotations/eggnog/{species}.emapper.annotations

Output:
    $RESULTS/tables/protein_meta/protein_meta_table_v4.tsv.gz
    Yeni kolonlar: go_eggnog, kegg_ko, cog_category, eggnog_desc
"""

from __future__ import annotations
import os
from pathlib import Path
import pandas as pd


def read_emapper(path: Path) -> pd.DataFrame:
    """eggNOG-mapper .annotations dosyasini oku. ## yorum satirlarini atla, #query header'i isle."""
    rows = []
    header = None
    with open(path) as f:
        for line in f:
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                header = line.lstrip("#").strip().split("\t")
                continue
            parts = line.rstrip("\n").split("\t")
            if parts:
                rows.append(parts)
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows, columns=header)
    return df


def main() -> None:
    results = Path(os.environ.get("RESULTS", "results"))
    meta_in  = results / "tables/protein_meta/protein_meta_table_v3.tsv.gz"
    egg_dir  = results / "annotations/eggnog_all"
    out_path = results / "tables/protein_meta/protein_meta_table_v4.tsv.gz"

    print(f"[eggnog] meta yukleniyor: {meta_in}", flush=True)
    meta = pd.read_csv(meta_in, sep="\t", low_memory=False)
    print(f"[eggnog] {len(meta):,} protein, {meta['species'].nunique()} species", flush=True)

    # protein_id versiyonunu strip et (XP_xxx.1 → XP_xxx)
    meta["_pid_strip"] = meta["protein_id"].str.replace(r"\.\d+$", "", regex=True)

    all_annots = []
    for sp in sorted(meta["species"].unique()):
        ann_file = egg_dir / f"{sp}.emapper.annotations"
        if not ann_file.exists():
            print(f"[eggnog] {sp}: dosya yok, atlandi", flush=True)
            continue

        df = read_emapper(ann_file)
        if df.empty or "query" not in df.columns:
            print(f"[eggnog] {sp}: bos veya format hatasi", flush=True)
            continue

        df["species"]     = sp
        df["_pid_strip"]  = df["query"].str.replace(r"\.\d+$", "", regex=True)
        df["go_eggnog"]   = df["GOs"].replace("-", None)
        df["kegg_ko"]     = df["KEGG_ko"].replace("-", None)
        df["cog_category"]= df["COG_category"].replace("-", None)
        df["eggnog_desc"] = df["Description"].replace("-", None)

        keep = df[["species", "_pid_strip", "go_eggnog", "kegg_ko", "cog_category", "eggnog_desc"]]
        keep = keep.drop_duplicates("_pid_strip")

        n_go = df["go_eggnog"].notna().sum()
        pct  = 100 * n_go / len(df) if len(df) else 0
        print(f"[eggnog] {sp:30s}  {len(df):>6} kayit  GO={n_go:>6} (%{pct:.0f})", flush=True)

        all_annots.append(keep)

    if not all_annots:
        print("[eggnog] ERR: hic annotation yuklenemedi.")
        return

    annot_df = pd.concat(all_annots, ignore_index=True)
    print(f"\n[eggnog] toplam annotation: {len(annot_df):,}", flush=True)

    merged = meta.merge(annot_df, on=["species", "_pid_strip"], how="left")
    merged = merged.drop(columns=["_pid_strip"])

    n_go    = merged["go_eggnog"].notna().sum()
    n_total = len(merged)
    print(f"[eggnog] GO coverage: {n_go:,}/{n_total:,} = %{100*n_go/n_total:.1f}", flush=True)

    merged.to_csv(out_path, sep="\t", index=False, compression="gzip")
    print(f"[eggnog] yazildi: {out_path}", flush=True)

    # Per-species ozet
    print("\n[eggnog] === PER-SPECIES OZET ===")
    for sp, grp in merged.groupby("species"):
        n  = len(grp)
        ng = grp["go_eggnog"].notna().sum()
        print(f"  {sp:30s}  %{100*ng/n:5.1f}  ({ng:>6}/{n})")


if __name__ == "__main__":
    main()
