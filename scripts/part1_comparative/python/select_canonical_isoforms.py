#!/usr/bin/env python3
"""
Per-gene canonical isoform selection.

Her (species, gene_id) icin EN UZUN protein isoform'u secilir.
Sonuc: OrthoFinder'a verilebilecek dedup'li FASTA'lar.

Input:
    $RESULTS/tables/protein_meta/protein_meta_table_v3.tsv.gz
    $RESULTS/proteins/{species}/protein.faa

Output:
    $RESULTS/proteins_canonical/{species}.fa     (OrthoFinder-ready)
    $RESULTS/tables/canonical_isoforms.tsv       (lookup table)
"""

from __future__ import annotations
import os
from pathlib import Path
from collections import defaultdict
import pandas as pd
from Bio import SeqIO


def main() -> None:
    results = Path(os.environ.get("RESULTS", "results"))
    meta_in = results / "tables/protein_meta/protein_meta_table_v3.tsv.gz"
    proteins_dir = results / "proteins"
    out_dir = results / "proteins_canonical"
    canonical_tsv = results / "tables/canonical_isoforms.tsv"

    out_dir.mkdir(parents=True, exist_ok=True)
    canonical_tsv.parent.mkdir(parents=True, exist_ok=True)

    # 1. Meta yukle (sadece gerekli kolonlar)
    print(f"[canon] meta yukleniyor: {meta_in}", flush=True)
    df = pd.read_csv(
        meta_in, sep="\t", low_memory=False,
        usecols=["species", "protein_id", "gene_id", "gene_symbol", "length_fasta"]
    )
    print(f"[canon] {len(df):,} protein, {df['species'].nunique()} species", flush=True)

    # gene_id eksikse protein_id'yi kullan (her biri kendi geni)
    missing = df["gene_id"].isna().sum()
    if missing > 0:
        print(f"[canon] {missing} protein gene_id'siz, kendileri ayri gen sayilir", flush=True)
        df["gene_id"] = df["gene_id"].fillna(df["protein_id"])

    # length_fasta eksikse 0
    df["length_fasta"] = pd.to_numeric(df["length_fasta"], errors="coerce").fillna(0)

    # 2. Her (species, gene_id) icin en uzun isoform
    print("[canon] canonical secimi (her gen icin en uzun isoform)...", flush=True)
    df_sorted = df.sort_values(
        ["species", "gene_id", "length_fasta"], ascending=[True, True, False]
    )
    canonical = df_sorted.drop_duplicates(["species", "gene_id"], keep="first")
    print(f"[canon] {len(canonical):,} canonical isoform secildi", flush=True)

    # 3. Tablo yaz
    canonical_out = canonical[["species", "gene_id", "gene_symbol", "protein_id", "length_fasta"]]
    canonical_out.to_csv(canonical_tsv, sep="\t", index=False)
    print(f"[canon] tablo: {canonical_tsv}", flush=True)

    # 4. Per-species canonical protein_id seti
    species_pids = defaultdict(set)
    for sp, pid in zip(canonical["species"], canonical["protein_id"]):
        species_pids[sp].add(pid)

    # 5. Per-species FASTA extraction
    print("[canon] FASTA extraction baslatiliyor...", flush=True)
    total_in = 0
    total_out = 0
    for sp in sorted(species_pids):
        in_fa = proteins_dir / sp / "protein.faa"
        if not in_fa.exists():
            in_fa = proteins_dir / sp / "protein.faa.gz"
        out_fa = out_dir / f"{sp}.fa"

        wanted = species_pids[sp]
        n_in = 0
        n_out = 0
        seen_pids = set()

        # gz mi?
        if str(in_fa).endswith(".gz"):
            import gzip
            handle = gzip.open(in_fa, "rt")
        else:
            handle = open(in_fa, "r")

        with handle, open(out_fa, "w") as out_f:
            for rec in SeqIO.parse(handle, "fasta"):
                n_in += 1
                pid_full = rec.id
                pid_strip = pid_full.split(".")[0]
                if pid_full in wanted or pid_strip in wanted:
                    if pid_full in seen_pids:
                        continue
                    seen_pids.add(pid_full)
                    # Header sadelestir: sadece protein_id kalsin (OrthoFinder icin temiz)
                    out_f.write(f">{pid_full}\n{str(rec.seq).rstrip('*')}\n")
                    n_out += 1

        total_in += n_in
        total_out += n_out
        target = len(wanted)
        status = "OK" if n_out == target else f"EKSIK ({target - n_out})"
        print(f"[canon] {sp:30s}  in={n_in:>6}  canonical={n_out:>6}/{target:<6}  {status}", flush=True)

    # 6. Ozet
    print("\n[canon] === GENEL OZET ===")
    print(f"  Input toplam protein   : {total_in:,}")
    print(f"  Canonical secildi      : {total_out:,}")
    print(f"  Reduksiyon             : %{100*(1-total_out/total_in):.1f}")
    print(f"  Output dir             : {out_dir}")
    print(f"  OrthoFinder ready      : {len(species_pids)} dosya, .fa uzantili")


if __name__ == "__main__":
    main()
