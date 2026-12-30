#!/usr/bin/env python3
"""
Protein meta table QC + ilk figürler.

Ciktilar:
    reports/qc/annotation_summary.tsv
    reports/qc/annotation_coverage_barplot.png
    reports/qc/tool_overlap_upset.png
    reports/qc/species_completeness_heatmap.png
    reports/qc/confidence_tier_barplot.png

Kullanim:
    python qc_protein_meta.py \
        --meta $RESULTS/tables/protein_meta/protein_meta_table_v2.tsv.gz \
        --out  $RESULTS/reports/qc
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd


TOOLS = ["has_eggnog", "has_diamond", "has_interpro"]
TOOL_LABELS = {"has_eggnog": "eggNOG", "has_diamond": "DIAMOND", "has_interpro": "InterPro"}
COLORS = {"eggNOG": "#4C72B0", "DIAMOND": "#DD8452", "InterPro": "#55A868"}

COMBO_ORDER = [
    ("has_eggnog", "has_diamond", "has_interpro"),
    ("has_eggnog", "has_diamond"),
    ("has_eggnog", "has_interpro"),
    ("has_diamond", "has_interpro"),
    ("has_eggnog",),
    ("has_diamond",),
    ("has_interpro",),
]


def load(path: Path) -> pd.DataFrame:
    print(f"[qc] yukluyor: {path}", flush=True)
    df = pd.read_csv(path, sep="\t", low_memory=False)
    print(f"[qc] {len(df):,} satir, {df['species'].nunique()} species", flush=True)
    for col in TOOLS + ["has_signal_peptide"]:
        if col in df:
            df[col] = df[col].fillna(False).astype(bool)
    return df


# ── 1. Summary TSV ──────────────────────────────────────────────────────────

def make_summary(df: pd.DataFrame, out: Path) -> pd.DataFrame:
    rows = []
    for species, g in df.groupby("species"):
        n = len(g)
        n_egg = g["has_eggnog"].sum()
        n_dia = g["has_diamond"].sum()
        n_ipr = g["has_interpro"].sum()
        n_sp  = g["has_signal_peptide"].sum() if "has_signal_peptide" in g else 0
        n_all3 = (g["has_eggnog"] & g["has_diamond"] & g["has_interpro"]).sum()
        n_none = (~g["has_eggnog"] & ~g["has_diamond"] & ~g["has_interpro"]).sum()
        n_go   = g["has_any_go"].sum()  if "has_any_go"   in g else 0
        n_kegg = g["has_any_kegg"].sum() if "has_any_kegg" in g else 0
        n_pfam = g["pfam_ids"].notna().sum() if "pfam_ids" in g else 0
        rows.append({
            "species": species,
            "n_proteins": n,
            "eggnog_hits":    int(n_egg),  "eggnog_pct":    round(100*n_egg/n, 1),
            "diamond_hits":   int(n_dia),  "diamond_pct":   round(100*n_dia/n, 1),
            "interpro_hits":  int(n_ipr),  "interpro_pct":  round(100*n_ipr/n, 1),
            "signal_peptide": int(n_sp),   "sp_pct":        round(100*n_sp/n,  1),
            "all_3_tools":    int(n_all3), "all3_pct":      round(100*n_all3/n,1),
            "no_annotation":  int(n_none), "none_pct":      round(100*n_none/n,1),
            "has_go":  int(n_go),   "go_pct":   round(100*n_go/n,  1),
            "has_kegg":int(n_kegg), "kegg_pct": round(100*n_kegg/n,1),
            "has_pfam":int(n_pfam), "pfam_pct": round(100*n_pfam/n,1),
        })
    summary = pd.DataFrame(rows).sort_values("species")
    summary.to_csv(out / "annotation_summary.tsv", sep="\t", index=False)
    print(f"[qc] summary yazildi: {out/'annotation_summary.tsv'}", flush=True)
    return summary


# ── 2. Coverage barplot (per species, stacked) ───────────────────────────────

def plot_coverage_barplot(summary: pd.DataFrame, out: Path) -> None:
    fig, ax = plt.subplots(figsize=(14, 6))
    species = summary["species"].str.replace("_", " ").str.title()
    x = np.arange(len(species))
    w = 0.2

    ax.bar(x - w,   summary["eggnog_pct"],   w, label="eggNOG",   color=COLORS["eggNOG"])
    ax.bar(x,       summary["diamond_pct"],  w, label="DIAMOND",  color=COLORS["DIAMOND"])
    ax.bar(x + w,   summary["interpro_pct"], w, label="InterPro", color=COLORS["InterPro"])

    ax.set_xticks(x)
    ax.set_xticklabels(species, rotation=40, ha="right", fontsize=8)
    ax.set_ylabel("Annotated proteins (%)")
    ax.set_title("Annotation coverage per species")
    ax.set_ylim(0, 105)
    ax.axhline(80, color="gray", ls="--", lw=0.8, alpha=0.5)
    ax.legend()
    fig.tight_layout()
    path = out / "annotation_coverage_barplot.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"[qc] barplot yazildi: {path}", flush=True)


# ── 3. Tool overlap (UpSet-style bar) ────────────────────────────────────────

def plot_tool_overlap(df: pd.DataFrame, out: Path) -> None:
    combo_counts = {}
    for combo in COMBO_ORDER:
        mask = pd.Series([True] * len(df))
        for tool in TOOLS:
            if tool in combo:
                mask = mask & df[tool]
            else:
                mask = mask & ~df[tool]
        label = " ∩ ".join(TOOL_LABELS[t] for t in combo)
        combo_counts[label] = int(mask.sum())

    # none
    none_mask = ~df["has_eggnog"] & ~df["has_diamond"] & ~df["has_interpro"]
    combo_counts["No annotation"] = int(none_mask.sum())

    labels = list(combo_counts.keys())
    counts = list(combo_counts.values())

    palette = ["#4472C4", "#5B9BD5", "#70AD47", "#ED7D31",
               "#A9D18E", "#F4B183", "#FFE699", "#D9D9D9"]

    fig, ax = plt.subplots(figsize=(12, 5))
    bars = ax.bar(range(len(labels)), counts, color=palette[:len(labels)])
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=35, ha="right", fontsize=8)
    ax.set_ylabel("Protein count")
    ax.set_title("Tool overlap — protein annotation sources")
    for bar, count in zip(bars, counts):
        ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 500,
                f"{count:,}", ha="center", va="bottom", fontsize=7)
    fig.tight_layout()
    path = out / "tool_overlap_upset.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"[qc] overlap plot yazildi: {path}", flush=True)


# ── 4. Species completeness heatmap ─────────────────────────────────────────

def plot_heatmap(summary: pd.DataFrame, out: Path) -> None:
    metrics = ["eggnog_pct", "diamond_pct", "interpro_pct", "go_pct", "kegg_pct", "pfam_pct", "sp_pct"]
    labels  = ["eggNOG", "DIAMOND", "InterPro", "GO", "KEGG", "Pfam", "SignalP"]
    species = summary["species"].str.replace("_", " ").str.title().tolist()

    data = summary[metrics].values

    fig, ax = plt.subplots(figsize=(10, 8))
    im = ax.imshow(data, aspect="auto", cmap="YlGn", vmin=0, vmax=100)

    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=30, ha="right", fontsize=9)
    ax.set_yticks(range(len(species)))
    ax.set_yticklabels(species, fontsize=8)
    ax.set_title("Annotation completeness heatmap (% of proteome)")

    for i in range(len(species)):
        for j in range(len(metrics)):
            val = data[i, j]
            color = "white" if val > 60 else "black"
            ax.text(j, i, f"{val:.0f}", ha="center", va="center", fontsize=7, color=color)

    plt.colorbar(im, ax=ax, label="%")
    fig.tight_layout()
    path = out / "species_completeness_heatmap.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"[qc] heatmap yazildi: {path}", flush=True)


# ── 5. Confidence tier barplot ───────────────────────────────────────────────

def plot_confidence(df: pd.DataFrame, out: Path) -> None:
    if "confidence_tier" not in df.columns:
        print("[qc] confidence_tier kolonu yok, atlandi", flush=True)
        return

    tier_order = sorted(df["confidence_tier"].dropna().unique())
    tier_colors = {"high": "#2ca02c", "medium": "#ff7f0e", "low": "#d62728",
                   "unknown": "#9467bd"}

    counts = df.groupby(["species", "confidence_tier"]).size().unstack(fill_value=0)
    counts = counts[[c for c in tier_order if c in counts.columns]]
    pcts = counts.div(counts.sum(axis=1), axis=0) * 100

    species = pcts.index.str.replace("_", " ").str.title()
    fig, ax = plt.subplots(figsize=(14, 5))
    bottom = np.zeros(len(pcts))
    for tier in pcts.columns:
        color = tier_colors.get(tier, "#aec7e8")
        ax.bar(range(len(pcts)), pcts[tier], bottom=bottom, label=tier, color=color)
        bottom += pcts[tier].values

    ax.set_xticks(range(len(species)))
    ax.set_xticklabels(species, rotation=40, ha="right", fontsize=8)
    ax.set_ylabel("% proteins")
    ax.set_title("Annotation confidence tier per species")
    ax.set_ylim(0, 100)
    ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    path = out / "confidence_tier_barplot.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"[qc] confidence plot yazildi: {path}", flush=True)


# ── main ─────────────────────────────────────────────────────────────────────

def main() -> None:
    results_default = Path(os.environ.get("RESULTS", "results"))
    parser = argparse.ArgumentParser()
    parser.add_argument("--meta", type=Path,
                        default=results_default / "tables/protein_meta/protein_meta_table_v2.tsv.gz")
    parser.add_argument("--out",  type=Path,
                        default=results_default / "reports/qc")
    args = parser.parse_args()

    args.out.mkdir(parents=True, exist_ok=True)

    df = load(args.meta)
    summary = make_summary(df, args.out)
    plot_coverage_barplot(summary, args.out)
    plot_tool_overlap(df, args.out)
    plot_heatmap(summary, args.out)
    plot_confidence(df, args.out)

    print("\n[qc] === GENEL OZET ===")
    print(f"  Toplam protein    : {len(df):,}")
    print(f"  eggNOG coverage   : {df['has_eggnog'].mean()*100:.1f}%")
    print(f"  DIAMOND coverage  : {df['has_diamond'].mean()*100:.1f}%")
    print(f"  InterPro coverage : {df['has_interpro'].mean()*100:.1f}%")
    all3 = df["has_eggnog"] & df["has_diamond"] & df["has_interpro"]
    none = ~df["has_eggnog"] & ~df["has_diamond"] & ~df["has_interpro"]
    print(f"  3 tool birlikte   : {all3.sum():,} ({all3.mean()*100:.1f}%)")
    print(f"  Hic annotation yok: {none.sum():,} ({none.mean()*100:.1f}%)")
    if "has_signal_peptide" in df:
        print(f"  Signal peptide    : {df['has_signal_peptide'].sum():,} ({df['has_signal_peptide'].mean()*100:.1f}%)")
    print(f"[qc] done: {args.out}", flush=True)


if __name__ == "__main__":
    main()
