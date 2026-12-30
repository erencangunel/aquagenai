"""Meta-feature tablosu: her (protein, GO_term) satirinda feature'lar + label.

Cikis: results/meta_features.parquet
Kolonlar (ornek):
  protein_id, species, go_term,
  n_tools_agree, hmmer_pfam_go_hit, ips_go_hit, eggnog_go_hit,
  diamond_evalue, diamond_bitscore, diamond_pident,
  hmmer_score_max, hmmer_score_mean, hmmer_evalue_min,
  domain_arch_consistency,
  length, low_complexity_frac, signal_peptide, tm_count,
  esm2_pc0..esm2_pc{N-1},
  split  (train|val|test),
  y      (0/1, true label from gold_standard)

Not: Bu bir 'per-protein-per-term' long-format tablo degil; bu ornekte
'per-protein' genis tablo + multi-label y cikiyor. Downstream ML tarafi
multi-label GBM/MLP bu yapida kolay.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--aggregated", nargs="+", required=True, type=Path)
    p.add_argument("--esm2-pca",   required=True, type=Path)
    p.add_argument("--labels",     required=True, type=Path)
    p.add_argument("--go-obo",     required=True, type=Path)
    p.add_argument("--test-species", required=True)
    p.add_argument("--val-species",  required=True)
    p.add_argument("--score-aggs",   required=True)
    p.add_argument("--extra-features", required=True)
    p.add_argument("--output",  required=True, type=Path)
    p.add_argument("--summary", required=True, type=Path)
    return p.parse_args()


def _to_list(s: str) -> list[str]:
    return json.loads(s.replace("'", '"'))


def compute_agreement(row: pd.Series) -> int:
    """Kac tool ayni GO'yu onerdi (en azindan bir GO'da ortusme)."""
    sets = [set(row.get(c) or []) for c in
            ("hmmer_pfam_ids", "ips_go_ids", "eggnog_go_ids", "pfam_go_transferred")]
    sets = [s for s in sets if s]
    if len(sets) < 2:
        return 0
    # kac cift tool ortus paylasiyor
    pairs = 0
    for i in range(len(sets)):
        for j in range(i + 1, len(sets)):
            if sets[i] & sets[j]:
                pairs += 1
    return pairs


def main() -> int:
    args = parse_args()
    test_sp = _to_list(args.test_species)
    val_sp  = _to_list(args.val_species)

    print("[meta] aggregated parquets yukleniyor...")
    agg = pd.concat([pd.read_parquet(p) for p in args.aggregated], ignore_index=True)
    print(f"[meta] agg shape = {agg.shape}")

    print("[meta] ESM-2 PCA yukleniyor...")
    esm = pd.read_parquet(args.esm2_pca)
    print(f"[meta] esm shape = {esm.shape}")

    print("[meta] labels yukleniyor...")
    labels = pd.read_parquet(args.labels)[["species", "protein_id", "go_terms"]]
    labels = labels.rename(columns={"go_terms": "y_go"})

    # ---------- birlestir ----------
    df = agg.merge(esm, on=["protein_id", "species"], how="left") \
            .merge(labels, on=["protein_id", "species"], how="inner")
    print(f"[meta] joined = {df.shape}")

    # ---------- anlasma / presence-absence feature'lari ----------
    print("[meta] agreement / presence feature'lari...")
    df["n_tools_with_go"] = (
        df["ips_go_ids"].fillna("").apply(lambda x: int(bool(x))) +
        df["eggnog_go_ids"].fillna("").apply(lambda x: int(bool(x))) +
        df["pfam_go_transferred"].fillna("").apply(lambda x: int(bool(x)))
    )
    df["n_tools_agree_pairs"] = df.apply(compute_agreement, axis=1)

    df["has_hmmer"]   = df["hmmer_pfam_ids"].fillna("").apply(lambda x: int(bool(x)))
    df["has_diamond"] = df["diamond_best_hit"].notna().astype(int)
    df["has_ips"]     = df["ips_ipr_ids"].fillna("").apply(lambda x: int(bool(x)))
    df["has_eggnog"]  = df["eggnog_og_ids"].fillna("").apply(lambda x: int(bool(x)))

    # ---------- score agregasyonu ----------
    def _agg(col, fn_name):
        fn = {"min": np.min, "max": np.max, "mean": np.mean, "median": np.median}[fn_name]
        return df[col].apply(lambda xs: fn(xs) if isinstance(xs, list) and xs else np.nan)

    for fn in _to_list(args.score_aggs):
        df[f"hmmer_score_{fn}"]  = _agg("hmmer_pfam_scores", fn)
        df[f"hmmer_evalue_{fn}"] = _agg("hmmer_pfam_evals",  fn)

    # ---------- domain architecture consistency (basit) ----------
    # HMMER Pfam setinin eggNOG PFAMs setine orani
    def _dac(row):
        a = set(row.get("hmmer_pfam_ids") or [])
        b = set(row.get("eggnog_pfam") or [])
        if not a or not b:
            return np.nan
        return len(a & b) / len(a | b)
    df["domain_arch_consistency"] = df.apply(_dac, axis=1)

    # ---------- ekstra feature'lar (placeholder) ----------
    # TODO: length, low-complexity, signal peptide, TM count
    #   length protein.faa'dan cekilebilir; digerleri InterProScan sig_acc'lerinden
    #   (SignalP, TMHMM opsiyonel aktif edilirse) gelir.

    # ---------- split ----------
    def _split(sp):
        if sp in test_sp: return "test"
        if sp in val_sp:  return "val"
        return "train"
    df["split"] = df["species"].apply(_split)

    # ---------- cikis ----------
    # y_go liste halinde kalsin — ML tarafi MultiLabelBinarizer ile biner hale cevirir
    keep_cols = [
        "species", "protein_id", "split", "y_go",
        "has_hmmer", "has_diamond", "has_ips", "has_eggnog",
        "n_tools_with_go", "n_tools_agree_pairs",
        "diamond_pident", "diamond_bitscore", "diamond_evalue",
        "domain_arch_consistency",
    ] + [c for c in df.columns if c.startswith("hmmer_score_")] \
      + [c for c in df.columns if c.startswith("hmmer_evalue_")] \
      + [c for c in df.columns if c.startswith("esm2_pc")]

    keep_cols = [c for c in keep_cols if c in df.columns]
    out = df[keep_cols].copy()

    args.output.parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(args.output, index=False)

    summary = {
        "n_rows": len(out),
        "n_species": int(out["species"].nunique()),
        "split_counts": out["split"].value_counts().to_dict(),
        "mean_n_go": float(out["y_go"].apply(len).mean()),
        "columns": list(out.columns),
    }
    args.summary.write_text(json.dumps(summary, indent=2))
    print(f"[meta] wrote {args.output} and {args.summary}")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
