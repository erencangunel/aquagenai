#!/usr/bin/env python3
"""
Outgroup turunu canonical isoform setine ekle.

Mevcut select_canonical_isoforms.py meta_table_v3'ten cikiyor (annotation
pipeline'dan gecmis turler icin). Outgroup (orn. spotted_gar) annotate
edilmedigi icin meta'da yok. Bu script tek bir tur icin gene_map.tsv'yi
kullanip canonical isoform secer.

Kullanim:
    python add_outgroup_canonical.py spotted_gar
"""

from __future__ import annotations
import os
import sys
from pathlib import Path
import pandas as pd
from Bio import SeqIO


def main() -> None:
    if len(sys.argv) < 2:
        print("Kullanim: python add_outgroup_canonical.py <species_name>")
        sys.exit(1)

    species = sys.argv[1]
    results = Path(os.environ.get("RESULTS", "results"))

    map_file = results / "tables/protein_gene_map" / f"{species}.tsv"
    in_fa = results / "proteins" / species / "protein.faa"
    out_fa = results / "proteins_canonical" / f"{species}.fa"

    # Sanity
    if not map_file.exists():
        print(f"[outgroup] ERR: {map_file} yok. once gene_map calistir.")
        sys.exit(1)
    if not in_fa.exists():
        in_fa_gz = in_fa.with_suffix(".faa.gz")
        if not in_fa_gz.exists():
            print(f"[outgroup] ERR: {in_fa} yok.")
            sys.exit(1)
        in_fa = in_fa_gz

    # Gene map yukle, dedup, canonical sec
    print(f"[outgroup] {species} gene_map yukleniyor: {map_file}", flush=True)
    gmap = pd.read_csv(map_file, sep="\t", dtype={"gene_id": str})
    print(f"[outgroup] {len(gmap):,} satir (transcript-level)", flush=True)

    # protein_id dedup (translated_cds tekrarli olabilir)
    gmap = gmap.drop_duplicates("protein_id")
    print(f"[outgroup] {len(gmap):,} unique protein", flush=True)

    # gene_id eksikse protein_id'yi kullan
    missing = gmap["gene_id"].isna().sum()
    if missing > 0:
        print(f"[outgroup] {missing} protein gene_id'siz, kendileri ayri gen", flush=True)
        gmap["gene_id"] = gmap["gene_id"].fillna(gmap["protein_id"])

    gmap["protein_length"] = pd.to_numeric(gmap["protein_length"], errors="coerce").fillna(0)

    # Her gen icin en uzun isoform
    canonical = gmap.sort_values(
        ["gene_id", "protein_length"], ascending=[True, False]
    ).drop_duplicates("gene_id", keep="first")
    print(f"[outgroup] {len(canonical):,} canonical isoform", flush=True)

    wanted = set(canonical["protein_id"])

    # protein.faa'dan extract
    out_fa.parent.mkdir(parents=True, exist_ok=True)
    print(f"[outgroup] extract: {in_fa} → {out_fa}", flush=True)

    if str(in_fa).endswith(".gz"):
        import gzip
        handle = gzip.open(in_fa, "rt")
    else:
        handle = open(in_fa, "r")

    n_in = 0
    n_out = 0
    seen = set()
    with handle, open(out_fa, "w") as f:
        for rec in SeqIO.parse(handle, "fasta"):
            n_in += 1
            pid_full = rec.id
            pid_strip = pid_full.split(".")[0]
            if (pid_full in wanted or pid_strip in wanted) and pid_full not in seen:
                seen.add(pid_full)
                f.write(f">{pid_full}\n{str(rec.seq).rstrip('*')}\n")
                n_out += 1

    target = len(wanted)
    status = "OK" if n_out == target else f"EKSIK ({target - n_out})"
    print(f"[outgroup] {species}: input={n_in:,}  canonical={n_out:,}/{target:,}  {status}", flush=True)
    print(f"[outgroup] yazildi: {out_fa}", flush=True)


if __name__ == "__main__":
    main()

