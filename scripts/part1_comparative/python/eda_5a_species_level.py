#!/usr/bin/env python3
"""
FAZ 5a - Species-level EDA.

Input:  results/aggregation_tables/4a_species_level.tsv
Output: results/figures/5a/*.png

Plot'lar:
  1. PCA biplot — 21 turun feature space'deki konumu, lineage_clade renkli
  2. Annotation completeness heatmap — hangi tur hangi annotation source'da iyi/kotu
  3. Top 25 Pfam heatmap — tur x domain
  4. GO Slim coverage heatmap — tur x slim kategorisi
  5. Habitat/climate/trophic dagilimi (metadata bar)
"""

from __future__ import annotations
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA

INPUT  = Path("results/aggregation_tables/4a_species_level.tsv")
OUTDIR = Path("results/figures/5a")
OUTDIR.mkdir(parents=True, exist_ok=True)

sns.set_style("white")
plt.rcParams.update({"font.size": 11, "figure.dpi": 100, "savefig.dpi": 200})

# ============================================================
# LOAD
# ============================================================
df = pd.read_csv(INPUT, sep="\t")
print(f"[5a] yuklendi: {df.shape}")
print(f"[5a] kolonlar: {df.columns[:15].tolist()} ...")

# Numerical feature kolonlari (metadata haric)
META_COLS = {"species","scientific_name","common_name","ncbi_taxid","order","family",
             "lineage_clade","has_4R_WGD","has_independent_WGD","is_outgroup",
             "habitat","climate_zone","trophic_guild"}
feature_cols = [c for c in df.columns if c not in META_COLS]
print(f"[5a] {len(feature_cols)} numerik feature")

# ============================================================
# 1. PCA BIPLOT
# ============================================================
X = df[feature_cols].apply(pd.to_numeric, errors="coerce").fillna(0).values
Xs = StandardScaler().fit_transform(X)
pca = PCA(n_components=3)
pcs = pca.fit_transform(Xs)
var = pca.explained_variance_ratio_ * 100

fig, axes = plt.subplots(1, 2, figsize=(15, 6))
clade_palette = sns.color_palette("tab10", n_colors=df["lineage_clade"].nunique())
clade_to_color = dict(zip(sorted(df["lineage_clade"].unique()), clade_palette))

for ax, (xi, yi) in zip(axes, [(0,1), (0,2)]):
    for _, r in df.iterrows():
        color = clade_to_color[r["lineage_clade"]]
        marker = "*" if r["is_outgroup"] else ("D" if (r["has_4R_WGD"] or r["has_independent_WGD"]) else "o")
        size = 250 if marker == "*" else (200 if marker == "D" else 120)
        ax.scatter(pcs[df.index.get_loc(r.name), xi],
                   pcs[df.index.get_loc(r.name), yi],
                   color=color, marker=marker, s=size,
                   edgecolor="black", linewidth=0.5, alpha=0.85)
        ax.annotate(r["species"].replace("_"," "),
                    (pcs[df.index.get_loc(r.name), xi], pcs[df.index.get_loc(r.name), yi]),
                    fontsize=8, alpha=0.7, xytext=(4,4), textcoords="offset points")
    ax.set_xlabel(f"PC{xi+1} ({var[xi]:.1f}%)")
    ax.set_ylabel(f"PC{yi+1} ({var[yi]:.1f}%)")
    ax.axhline(0, color="gray", lw=0.5, alpha=0.5)
    ax.axvline(0, color="gray", lw=0.5, alpha=0.5)
    ax.grid(alpha=0.2)

# Legend (sadece sol panelde)
clade_handles = [plt.Line2D([0],[0], marker="o", color="w",
                            markerfacecolor=c, markersize=10, label=l)
                 for l, c in clade_to_color.items()]
shape_handles = [
    plt.Line2D([0],[0], marker="o", color="w", markerfacecolor="gray", markersize=10, label="non-WGD"),
    plt.Line2D([0],[0], marker="D", color="w", markerfacecolor="gray", markersize=10, label="WGD"),
    plt.Line2D([0],[0], marker="*", color="w", markerfacecolor="gray", markersize=14, label="outgroup"),
]
axes[0].legend(handles=clade_handles + shape_handles, loc="upper left",
               bbox_to_anchor=(1.05, 1), fontsize=8, frameon=True)

plt.suptitle("Species PCA — lineage_clade renkli, WGD/outgroup sekil", y=1.02)
# UYARI: feature sayisi (>>{n}) tur sayisindan cok buyuk (p >> n). Bu rejimde
# PCA loading'leri kararsizdir; grafik SADECE kesifsel ("turler clade'e gore
# kumeleniyor mu") amacli yorumlanmalidir, kantitatif sonuc cikarilmamalidir.
fig.text(0.5, -0.04,
         f"Kesifsel: {len(df)} tur, {len(feature_cols)} feature (p >> n) — "
         f"loading'ler kararsiz, kantitatif yorum yapma.",
         ha="center", fontsize=9, style="italic", color="#555555")
plt.tight_layout()
out = OUTDIR / "01_pca_biplot.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5a] yazildi: {out}")

# ============================================================
# 2. ANNOTATION COMPLETENESS HEATMAP
# ============================================================
ann_cols = ["pct_with_eggnog","pct_with_diamond","pct_with_interpro",
            "pct_with_any_go","pct_with_any_kegg","pct_hypothetical_name",
            "pct_signal_peptide","pct_no_pfam"]
ann_df = df.set_index("species")[ann_cols].apply(pd.to_numeric, errors="coerce")

fig, ax = plt.subplots(figsize=(10, 8))
sns.heatmap(ann_df, annot=True, fmt=".1f", cmap="RdYlGn",
            cbar_kws={"label":"%"}, vmin=0, vmax=100, ax=ax)
ax.set_title("Annotation completeness (% protein) per species")
ax.set_xlabel(""); ax.set_ylabel("")
plt.tight_layout()
out = OUTDIR / "02_annotation_completeness.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5a] yazildi: {out}")

# ============================================================
# 3. TOP 25 PFAM HEATMAP
# ============================================================
pfam_cols = [c for c in feature_cols if c.startswith("pfam_PF")]
pfam_df = df.set_index("species")[pfam_cols].apply(pd.to_numeric, errors="coerce")
# Top 25 by mean
top25 = pfam_df.mean().nlargest(25).index
pfam_top = pfam_df[top25]
# Kolon ismini sadelestir
pfam_top.columns = [c.replace("pfam_","").replace("_pct","") for c in pfam_top.columns]

fig, ax = plt.subplots(figsize=(14, 9))
sns.heatmap(pfam_top, cmap="YlOrRd", cbar_kws={"label":"% protein"},
            linewidths=0.3, ax=ax)
ax.set_title("Top-25 Pfam domain coverage per species (% protein)")
ax.set_xlabel("Pfam"); ax.set_ylabel("")
plt.xticks(rotation=45, ha="right")
plt.tight_layout()
out = OUTDIR / "03_top25_pfam_heatmap.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5a] yazildi: {out}")

# ============================================================
# 4. GO SLIM COVERAGE HEATMAP
# ============================================================
goslim_cols = [c for c in feature_cols if c.startswith("goslim_")]
if goslim_cols:
    gs_df = df.set_index("species")[goslim_cols].apply(pd.to_numeric, errors="coerce")
    # En cok varyans gosteren 25 kategoriyi al
    top_var = gs_df.var().nlargest(25).index
    gs_top = gs_df[top_var]
    # Kolon ismini sadelestir
    short_names = []
    for c in gs_top.columns:
        # goslim_GO_0005634_nucleus_pct -> nucleus
        parts = c.split("_")
        name = "_".join(parts[3:-1])[:25] if len(parts) > 4 else c
        short_names.append(name)
    gs_top.columns = short_names

    fig, ax = plt.subplots(figsize=(14, 9))
    sns.heatmap(gs_top, cmap="YlGnBu", cbar_kws={"label":"% protein"},
                linewidths=0.3, ax=ax)
    ax.set_title("Top-25 GO Slim coverage per species (% protein, en variant)")
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    out = OUTDIR / "04_goslim_coverage.png"
    plt.savefig(out, bbox_inches="tight"); plt.close()
    print(f"[5a] yazildi: {out}")

# ============================================================
# 5. METADATA DAGILIMI
# ============================================================
fig, axes = plt.subplots(1, 3, figsize=(15, 4))
for ax, col, title in zip(axes,
                          ["habitat","climate_zone","trophic_guild"],
                          ["Habitat","Climate","Trophic guild"]):
    counts = df[col].value_counts()
    ax.bar(counts.index, counts.values, color=sns.color_palette("Set2"))
    ax.set_title(title)
    ax.set_ylabel("n species")
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
plt.tight_layout()
out = OUTDIR / "05_metadata_distribution.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5a] yazildi: {out}")

print(f"\n[5a] === ozet ===")
print(f"PC1: {var[0]:.1f}%  PC2: {var[1]:.1f}%  PC3: {var[2]:.1f}%")
print(f"Cumulative 3-PC: {var[:3].sum():.1f}%")
