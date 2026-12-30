#!/usr/bin/env python3
"""
GO annotation kaynaklarini karsilastir: eggNOG vs InterProScan.

Hangi kaynak nereyi kapsar? Hangisi unique GO term ekler?
Dark proteome aday'lari (her iki kaynakta da yok) kac protein?

Input:
    $RESULTS/tables/protein_meta/protein_meta_table_v5.tsv.gz

Output:
    $RESULTS/qc/go_source_comparison.txt        (insan-okunur ozet)
    $RESULTS/qc/go_source_per_protein.tsv.gz    (her protein icin venn kategorisi)
    $RESULTS/qc/go_terms_per_source.tsv         (kaynak basina unique GO term sayisi)
"""

from __future__ import annotations
import os
import re
from pathlib import Path
from collections import Counter
import pandas as pd


GO_RE = re.compile(r"GO:\d+")


def parse_go(value) -> set[str]:
    """eggNOG (',' sep) veya InterPro ('|' sep) GO string'ini set'e cevir."""
    if pd.isna(value) or not value:
        return set()
    return set(GO_RE.findall(str(value)))


def venn_category(eggnog: set, interpro: set) -> str:
    has_e = bool(eggnog)
    has_i = bool(interpro)
    if has_e and has_i:
        return "both"
    if has_e:
        return "eggnog_only"
    if has_i:
        return "interpro_only"
    return "neither"


def main() -> None:
    results = Path(os.environ.get("RESULTS", "results"))
    meta_in = results / "tables/protein_meta/protein_meta_table_v5.tsv.gz"
    qc_dir  = results / "qc"
    qc_dir.mkdir(parents=True, exist_ok=True)

    print(f"[cmp] yukleniyor: {meta_in}", flush=True)
    df = pd.read_csv(meta_in, sep="\t", low_memory=False)
    print(f"[cmp] {len(df):,} protein", flush=True)

    # GO setlerini parse et
    print("[cmp] GO setleri parse ediliyor...", flush=True)
    df["_go_eggnog_set"]   = df["go_eggnog"].apply(parse_go)
    df["_go_interpro_set"] = df["go_interpro"].apply(parse_go)

    # Per-protein metrikler
    df["n_go_eggnog"]   = df["_go_eggnog_set"].apply(len)
    df["n_go_interpro"] = df["_go_interpro_set"].apply(len)
    df["n_go_shared"]   = df.apply(
        lambda r: len(r["_go_eggnog_set"] & r["_go_interpro_set"]), axis=1
    )
    df["n_go_eggnog_only"]   = df["n_go_eggnog"] - df["n_go_shared"]
    df["n_go_interpro_only"] = df["n_go_interpro"] - df["n_go_shared"]
    df["venn"] = df.apply(
        lambda r: venn_category(r["_go_eggnog_set"], r["_go_interpro_set"]), axis=1
    )

    # =======================
    # GLOBAL OZET
    # =======================
    n_total = len(df)
    venn_counts = df["venn"].value_counts().to_dict()

    # GO term-level diversity
    all_eggnog_terms   = set().union(*df["_go_eggnog_set"].values)
    all_interpro_terms = set().union(*df["_go_interpro_set"].values)
    shared_terms       = all_eggnog_terms & all_interpro_terms
    only_eggnog_terms  = all_eggnog_terms - all_interpro_terms
    only_interpro_terms = all_interpro_terms - all_eggnog_terms

    summary_lines = []
    L = summary_lines.append

    L("=" * 70)
    L("GO ANNOTATION SOURCE COMPARISON — eggNOG vs InterProScan")
    L("=" * 70)
    L("")
    L(f"Toplam protein: {n_total:,}")
    L("")
    L("--- PROTEIN-LEVEL VENN ---")
    L(f"  Both           : {venn_counts.get('both', 0):>9,}  (%{100*venn_counts.get('both',0)/n_total:5.1f})")
    L(f"  Only eggNOG    : {venn_counts.get('eggnog_only', 0):>9,}  (%{100*venn_counts.get('eggnog_only',0)/n_total:5.1f})")
    L(f"  Only InterPro  : {venn_counts.get('interpro_only', 0):>9,}  (%{100*venn_counts.get('interpro_only',0)/n_total:5.1f})")
    L(f"  Neither (dark) : {venn_counts.get('neither', 0):>9,}  (%{100*venn_counts.get('neither',0)/n_total:5.1f})")
    L("")
    L("--- GO TERM-LEVEL DIVERSITY (unique terms across pipeline) ---")
    L(f"  eggNOG unique GO terms     : {len(all_eggnog_terms):>7,}")
    L(f"  InterProScan unique GO terms: {len(all_interpro_terms):>7,}")
    L(f"  Shared GO terms             : {len(shared_terms):>7,}")
    L(f"  Only-eggNOG GO terms        : {len(only_eggnog_terms):>7,}")
    L(f"  Only-InterPro GO terms      : {len(only_interpro_terms):>7,}")
    L("")
    L("--- BIRBIRINE GORE EK KATKI (proteins where each source adds GO terms) ---")
    n_eggnog_adds   = ((df["n_go_eggnog_only"] > 0)).sum()
    n_interpro_adds = ((df["n_go_interpro_only"] > 0)).sum()
    L(f"  eggNOG > 0 unique GO term ekleyen protein   : {n_eggnog_adds:>9,}")
    L(f"  InterPro > 0 unique GO term ekleyen protein : {n_interpro_adds:>9,}")
    L("")
    # ortalama gokovacasi
    df_both = df[df["venn"] == "both"]
    if len(df_both):
        L("--- 'BOTH' KATEGORISINDE ORTALAMA GO SAYISI ---")
        L(f"  Ortalama eggNOG GO/protein   : {df_both['n_go_eggnog'].mean():.1f}")
        L(f"  Ortalama InterPro GO/protein : {df_both['n_go_interpro'].mean():.1f}")
        L(f"  Ortalama shared/protein      : {df_both['n_go_shared'].mean():.1f}")
        L(f"  Ortalama eggNOG-only/protein : {df_both['n_go_eggnog_only'].mean():.1f}")
        L(f"  Ortalama IPS-only/protein    : {df_both['n_go_interpro_only'].mean():.1f}")

    L("")
    L("--- PER-SPECIES VENN ---")
    L(f"  {'species':<32}  {'both':>8} {'egg-only':>10} {'ips-only':>10} {'neither':>9}")
    for sp, grp in df.groupby("species"):
        c = grp["venn"].value_counts()
        L(f"  {sp:<32}  "
          f"{c.get('both', 0):>8,} "
          f"{c.get('eggnog_only', 0):>10,} "
          f"{c.get('interpro_only', 0):>10,} "
          f"{c.get('neither', 0):>9,}")

    summary = "\n".join(summary_lines)
    print("\n" + summary, flush=True)

    # =======================
    # OUTPUT FILES
    # =======================
    out_summary = qc_dir / "go_source_comparison.txt"
    out_summary.write_text(summary)
    print(f"\n[cmp] yazildi: {out_summary}", flush=True)

    # Per-protein detay
    out_proteins = qc_dir / "go_source_per_protein.tsv.gz"
    cols_keep = ["species", "protein_id", "venn",
                 "n_go_eggnog", "n_go_interpro",
                 "n_go_shared", "n_go_eggnog_only", "n_go_interpro_only"]
    df[cols_keep].to_csv(out_proteins, sep="\t", index=False, compression="gzip")
    print(f"[cmp] yazildi: {out_proteins}", flush=True)

    # Per-source unique term sayisi
    out_terms = qc_dir / "go_terms_per_source.tsv"
    pd.DataFrame([
        {"source": "eggnog_total",        "n_terms": len(all_eggnog_terms)},
        {"source": "interpro_total",      "n_terms": len(all_interpro_terms)},
        {"source": "shared",              "n_terms": len(shared_terms)},
        {"source": "eggnog_exclusive",    "n_terms": len(only_eggnog_terms)},
        {"source": "interpro_exclusive",  "n_terms": len(only_interpro_terms)},
    ]).to_csv(out_terms, sep="\t", index=False)
    print(f"[cmp] yazildi: {out_terms}", flush=True)

    # Ornek protein'ler — sadece eggnog buldu
    egg_only_examples = df[df["venn"] == "eggnog_only"].head(10)[
        ["species", "protein_id", "go_eggnog"]
    ]
    ips_only_examples = df[df["venn"] == "interpro_only"].head(10)[
        ["species", "protein_id", "go_interpro"]
    ]
    print("\n[cmp] ORNEK: sadece eggNOG'un buldugu (ilk 5):")
    print(egg_only_examples.head(5).to_string(index=False))
    print("\n[cmp] ORNEK: sadece InterPro'nun buldugu (ilk 5):")
    print(ips_only_examples.head(5).to_string(index=False))


if __name__ == "__main__":
    main()
