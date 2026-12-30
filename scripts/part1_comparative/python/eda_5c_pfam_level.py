#!/usr/bin/env python3
"""
FAZ 5c - Pfam-level EDA.

Input:  results/aggregation_tables/4c_pfam_level.tsv
Output: results/figures/5c/*.png

Plot'lar:
  1. Top 30 Pfam by total occurrence
  2. WGD-expanded Pfam top 20 (filtered: gercek sinyal)
  3. Volcano-style: log2(rt/non_wgd) vs n_total_occurrences
  4. RT vs CS expansion correlation
  5. Lineage-specific Pfam counts
"""

from __future__ import annotations
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

INPUT  = Path("results/aggregation_tables/4c_pfam_level.tsv")
OUTDIR = Path("results/figures/5c")
OUTDIR.mkdir(parents=True, exist_ok=True)

sns.set_style("white")
plt.rcParams.update({"font.size": 11, "figure.dpi": 100, "savefig.dpi": 200})

df = pd.read_csv(INPUT, sep="\t")
print(f"[5c] yuklendi: {df.shape}")

# Clade buyuklugu + WGD bayragi (lineage-specific normalizasyonu icin)
spm = pd.read_csv(Path("species_metadata.tsv"), sep="\t")
_wgd_flag = spm["has_4R_WGD"].astype(bool) | spm["has_independent_WGD"].astype(bool)
clade_size    = spm.groupby("lineage_clade").size()
clade_has_wgd = spm.assign(_w=_wgd_flag).groupby("lineage_clade")["_w"].any()

# ============================================================
# 1. TOP 30 PFAM BY TOTAL OCCURRENCE
# ============================================================
top30 = df.nlargest(30, "n_total_occurrences")
fig, ax = plt.subplots(figsize=(11, 9))
colors = sns.color_palette("viridis", n_colors=len(top30))
ax.barh(range(len(top30)), top30["n_total_occurrences"], color=colors)
ax.set_yticks(range(len(top30)))
ax.set_yticklabels(top30["pfam_id"])
ax.set_xlabel("Total occurrences (across all proteins, all species)")
ax.set_title("Top-30 Pfam domain — proteome'un en yaygin domain'leri")
ax.invert_yaxis()
plt.tight_layout()
out = OUTDIR / "01_top30_pfam.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5c] yazildi: {out}")

# ============================================================
# 2. WGD-EXPANDED PFAM TOP 20 (filtered)
# ============================================================
# Filtre: n_species_present > 10 ve mean_count_non_wgd > 3
# Bu tandem repeat artifact'larini eler
filtered = df[(df["n_species_present"] > 10) & (df["mean_count_non_wgd"] > 3)].copy()
top_rt = filtered.nlargest(20, "wgd_expansion_score_rt")
top_cs = filtered.nlargest(20, "wgd_expansion_score_cs")

fig, axes = plt.subplots(1, 2, figsize=(14, 9))
for ax, top, title, score_col, count_col in zip(
    axes, [top_rt, top_cs],
    ["Top-20 rainbow_trout expanded Pfam", "Top-20 chinese_sucker expanded Pfam"],
    ["wgd_expansion_score_rt", "wgd_expansion_score_cs"],
    ["count_rainbow_trout", "count_chinese_sucker"]
):
    y = range(len(top))
    ax.barh(y, top[score_col], color="#E63946", alpha=0.85)
    ax.set_yticks(y)
    labels = [f"{r['pfam_id']}  ({int(r[count_col])} vs {r['mean_count_non_wgd']:.1f})"
              for _, r in top.iterrows()]
    ax.set_yticklabels(labels, fontsize=9)
    ax.set_xlabel(f"{score_col} (WGD / non-WGD)")
    ax.set_title(title)
    ax.invert_yaxis()
    ax.axvline(2, color="gray", linestyle="--", alpha=0.5)

plt.suptitle("WGD-expanded Pfam domains (filtered: ≥10 tur ve non-WGD ≥3)", y=1.01)
plt.tight_layout()
out = OUTDIR / "02_top20_wgd_expanded.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5c] yazildi: {out}")

# ============================================================
# 3. VOLCANO-STYLE PLOT
# ============================================================
volc = df[df["n_total_occurrences"] > 10].copy()
volc["log2_rt"] = np.log2((volc["count_rainbow_trout"] + 0.5) /
                          (volc["mean_count_non_wgd"] + 0.5))
volc["log10_n"] = np.log10(volc["n_total_occurrences"] + 1)

fig, ax = plt.subplots(figsize=(10, 7))
sig = volc["log2_rt"] > 1  # >2x expansion
ax.scatter(volc.loc[~sig, "log10_n"], volc.loc[~sig, "log2_rt"],
           color="gray", alpha=0.3, s=15, label="not expanded")
ax.scatter(volc.loc[sig, "log10_n"], volc.loc[sig, "log2_rt"],
           color="#E63946", alpha=0.7, s=25, label=">2x in RT")

# En extreme 10'u annotate et
top_extreme = volc.nlargest(10, "log2_rt")
for _, r in top_extreme.iterrows():
    ax.annotate(r["pfam_id"], (r["log10_n"], r["log2_rt"]),
                fontsize=8, alpha=0.7, xytext=(4,4), textcoords="offset points")

ax.axhline(0, color="black", linestyle="-", alpha=0.5)
ax.axhline(1, color="gray", linestyle="--", alpha=0.5)
ax.set_xlabel("log10(total occurrences)")
ax.set_ylabel("log2(RT count / non-WGD mean)")
ax.set_title("Pfam expansion landscape — RT'de >2x expand olanlar kirmizi")
ax.legend()
plt.tight_layout()
out = OUTDIR / "03_volcano_rt_expansion.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5c] yazildi: {out}")

# ============================================================
# 4. RT vs CS EXPANSION SCATTER
# ============================================================
# Convergent evolution: aynı Pfam'ların hem RT'de hem CS'de expand olması
fig, ax = plt.subplots(figsize=(9, 8))
both = df[(df["wgd_expansion_score_rt"] > 0) & (df["wgd_expansion_score_cs"] > 0) &
          (df["n_species_present"] > 10) & (df["mean_count_non_wgd"] > 3)].copy()
ax.scatter(both["wgd_expansion_score_rt"], both["wgd_expansion_score_cs"],
           alpha=0.4, s=15, color="#1D3557")
# Sembol icin diagonal
mx = max(both["wgd_expansion_score_rt"].max(), both["wgd_expansion_score_cs"].max())
ax.plot([0, mx], [0, mx], "k--", alpha=0.5, label="y=x")
ax.axhline(2, color="gray", linestyle=":", alpha=0.5)
ax.axvline(2, color="gray", linestyle=":", alpha=0.5)

# Her iki turde de >2x olanlari isaretle
both_expanded = both[(both["wgd_expansion_score_rt"] > 2) & (both["wgd_expansion_score_cs"] > 2)]
ax.scatter(both_expanded["wgd_expansion_score_rt"], both_expanded["wgd_expansion_score_cs"],
           color="#E63946", s=30, alpha=0.7, label=f">2x in both (n={len(both_expanded)})")

ax.set_xlabel("RT expansion score (Ss4R)")
ax.set_ylabel("CS expansion score (Cs WGD)")
ax.set_title("Convergent WGD retention — Pfam'lar iki bagimsiz WGD'de paralel mi expand oluyor?")
ax.legend()
plt.tight_layout()
out = OUTDIR / "04_rt_vs_cs_scatter.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5c] yazildi: {out}")

# Korelasyonu raporla
corr = both[["wgd_expansion_score_rt","wgd_expansion_score_cs"]].corr().iloc[0,1]
print(f"[5c] RT/CS expansion korelasyonu (Pearson): r={corr:.3f}")

# ============================================================
# 5. LINEAGE-SPECIFIC PFAM COUNTS  (clade buyuklugune gore normalize)
# ============================================================
# Ham sayim yaniltici: clade'ler esit buyuklukte degil ve WGD'li clade'lerde
# duplikatlar sayimi sisirir — bu yuzden tur basina normalize + WGD isareti.
lin_spec = df[df["is_lineage_specific"] == 1]
counts = lin_spec["dominant_lineage"].value_counts()

norm = pd.DataFrame({"n_pfam": counts})
norm["clade_size"]  = norm.index.map(clade_size).fillna(1).astype(int)
norm["per_species"] = norm["n_pfam"] / norm["clade_size"]
norm["has_wgd"]     = norm.index.map(clade_has_wgd).fillna(False)
norm = norm.sort_values("per_species")

fig, ax = plt.subplots(figsize=(11, 5.5))
bar_colors = ["#E63946" if w else "#264653" for w in norm["has_wgd"]]
ax.barh(range(len(norm)), norm["per_species"], color=bar_colors)
ax.set_yticks(range(len(norm)))
ax.set_yticklabels([f"{idx}  (n={row.clade_size})" for idx, row in norm.iterrows()])
for i, (_, row) in enumerate(norm.iterrows()):
    ax.text(row.per_species, i, f"  {row.per_species:.1f}/tur  (ham {int(row.n_pfam)})",
            va="center", fontsize=9)
ax.set_xlabel("lineage-specific Pfam / tur (clade buyuklugune normalize)")
ax.set_title("Her clade'e ozgu Pfam domain — tur basina\n"
             "Kirmizi = WGD turu iceren clade (sayim WGD duplikatlariyla sismis olabilir)")
ax.legend(handles=[
    plt.Rectangle((0, 0), 1, 1, color="#E63946", label="WGD'li clade"),
    plt.Rectangle((0, 0), 1, 1, color="#264653", label="WGD'siz clade"),
], loc="lower right")
plt.tight_layout()
out = OUTDIR / "05_lineage_specific_pfam.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5c] yazildi: {out}")

print(f"\n[5c] === ozet ===")
print(f"Toplam Pfam: {len(df):,}")
print(f"Top RT-expanded (filtered): {top_rt['pfam_id'].head().tolist()}")
print(f"Top CS-expanded (filtered): {top_cs['pfam_id'].head().tolist()}")
print(f"Both >2x: {len(both_expanded)} Pfam — convergent evolution candidate'lari")
