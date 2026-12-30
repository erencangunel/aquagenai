#!/usr/bin/env python3
"""
FAZ 5b - Orthogroup-level EDA.

Input:  results/aggregation_tables/4b_orthogroup_level.tsv
        results/aggregation_tables/4a_species_level.tsv  (metadata icin)
Output: results/figures/5b/*.png

Plot'lar:
  1. Copy distribution per species — WGD imzasinin direkt gosterimi
  2. WGD retention score density (rt vs cs)
  3. Lineage-specific OG counts (bar)
  4. Universal vs species-specific OG composition
  5. 2-copy retained OG counts in WGD species vs non-WGD
"""

from __future__ import annotations
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

INPUT  = Path("results/aggregation_tables/4b_orthogroup_level.tsv")
META   = Path("species_metadata.tsv")   # kanonik 21-tur kaynagi (4a sadece 20 tur, gar eksik)
OUTDIR = Path("results/figures/5b")
OUTDIR.mkdir(parents=True, exist_ok=True)

sns.set_style("white")
plt.rcParams.update({"font.size": 11, "figure.dpi": 100, "savefig.dpi": 200})

# ============================================================
# LOAD
# ============================================================
df = pd.read_csv(INPUT, sep="\t")
sp = pd.read_csv(META, sep="\t")
print(f"[5b] yuklendi: {df.shape}")

# Tur listesi — SADECE metadata'da gercek tur olarak gecenler.
# 4b tablosu copies_in_rainbow_trout / copies_in_chinese_sucker diye 2 yardimci
# kolon icerir (aggregate_4b satir 181-182); bunlar gercek tur degil, sadece
# rainbow_trout/chinese_sucker kopya sayisinin tekrari. Hayalet bar uretmemek
# icin tur isimlerini metadata ile filtreliyoruz.
valid_species = set(sp["species"])
species_cols = [c.replace("copies_", "") for c in df.columns
                if c.startswith("copies_") and c.replace("copies_", "") in valid_species]
dropped = [c for c in df.columns
           if c.startswith("copies_") and c.replace("copies_", "") not in valid_species]
print(f"[5b] {len(species_cols)} gercek tur | atlanan yardimci kolon: {dropped}")

# Metadata dict
sp_lineage = dict(zip(sp["species"], sp["lineage_clade"]))
sp_wgd     = dict(zip(sp["species"],
                  sp["has_4R_WGD"].astype(bool) | sp["has_independent_WGD"].astype(bool)))
sp_out     = dict(zip(sp["species"], sp["is_outgroup"].astype(bool)))

# ============================================================
# 1. COPY DISTRIBUTION PER SPECIES (WGD IMZASI)
# ============================================================
# Her tur icin: kac OG'de 1, 2, 3, 4+ kopya var
copy_dist_rows = []
for s in species_cols:
    col = f"copies_{s}"
    counts = df[col].value_counts().sort_index()
    total = (df[col] > 0).sum()
    if total == 0:
        continue
    pct1 = 100 * counts.get(1, 0) / total
    pct2 = 100 * counts.get(2, 0) / total
    pct3 = 100 * counts.get(3, 0) / total
    pct4p = 100 * (df[col] >= 4).sum() / total
    copy_dist_rows.append({"species": s, "%1cp": pct1, "%2cp": pct2,
                           "%3cp": pct3, "%4+cp": pct4p,
                           "WGD": sp_wgd.get(s, False),
                           "outgroup": sp_out.get(s, False)})

cd = pd.DataFrame(copy_dist_rows).sort_values(["WGD","outgroup","species"],
                                              ascending=[False, True, True])

fig, ax = plt.subplots(figsize=(13, 8))
y = np.arange(len(cd))
ax.barh(y, cd["%1cp"], color="#2E86AB", label="1 copy")
ax.barh(y, cd["%2cp"], left=cd["%1cp"], color="#E63946", label="2 copies (WGD signal!)")
ax.barh(y, cd["%3cp"], left=cd["%1cp"]+cd["%2cp"], color="#F4A261", label="3 copies")
ax.barh(y, cd["%4+cp"], left=cd["%1cp"]+cd["%2cp"]+cd["%3cp"], color="#6A0572", label="4+ copies")
ax.set_yticks(y)
ax.set_yticklabels([f"{r['species']} {'★' if r['WGD'] else ('☆' if r['outgroup'] else '')}"
                    for _, r in cd.iterrows()])
ax.set_xlabel("% of orthogroups (in which species is present)")
ax.set_title("Copy number distribution per species — WGD turleri (★) 2-copy zenginlesmesi gosterir")
ax.legend(loc="lower right")
plt.tight_layout()
out = OUTDIR / "01_copy_distribution.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5b] yazildi: {out}")

# ============================================================
# 2. WGD RETENTION SCORE DENSITY
# ============================================================
fig, ax = plt.subplots(figsize=(10, 6))
df_plot = df[(df["wgd_retention_score_rt"] > 0) & (df["wgd_retention_score_rt"] < 5)]
df_plot2 = df[(df["wgd_retention_score_cs"] > 0) & (df["wgd_retention_score_cs"] < 5)]
sns.kdeplot(df_plot["wgd_retention_score_rt"], ax=ax,
            color="#E63946", label="rainbow_trout (Ss4R)", fill=True, alpha=0.3)
sns.kdeplot(df_plot2["wgd_retention_score_cs"], ax=ax,
            color="#1D3557", label="chinese_sucker (Cs)", fill=True, alpha=0.3)
ax.axvline(1, linestyle="--", color="gray", label="non-WGD baseline (=1)")
ax.axvline(2, linestyle=":", color="black", label="full retention (=2)")
ax.set_xlabel("WGD retention score (copies / mean non-WGD copies)")
ax.set_ylabel("Density")
ax.set_title("Orthogroup-level WGD retention — iki bagimsiz WGD'nin profili")
ax.legend()
plt.tight_layout()
out = OUTDIR / "02_wgd_retention_density.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5b] yazildi: {out}")

# ============================================================
# 3. LINEAGE-SPECIFIC OG COUNTS  (clade buyuklugune gore normalize)
# ============================================================
# Ham sayim yaniltici: (a) clade'ler esit buyuklukte degil (1-5 tur), bu yuzden
# buyuk clade dogal olarak daha cok "ozgu" OG toplar; (b) WGD turu iceren
# clade'lerde WGD duplikatlari "ozgun gen" gibi gorunup sayimi sisirir.
# Cozum: tur basina normalize + WGD'li clade'leri isaretle.
lin_specific = df[df["is_lineage_specific"] == 1]
counts = lin_specific["dominant_lineage"].value_counts()

clade_size = sp.groupby("lineage_clade").size()
_wgd_flag = sp["has_4R_WGD"].astype(bool) | sp["has_independent_WGD"].astype(bool)
clade_has_wgd = sp.assign(_w=_wgd_flag).groupby("lineage_clade")["_w"].any()

norm = pd.DataFrame({"n_ogs": counts})
norm["clade_size"]  = norm.index.map(clade_size).fillna(1).astype(int)
norm["per_species"] = norm["n_ogs"] / norm["clade_size"]
norm["has_wgd"]     = norm.index.map(clade_has_wgd).fillna(False)
norm = norm.sort_values("per_species")

fig, ax = plt.subplots(figsize=(11, 6))
bar_colors = ["#E63946" if w else "#264653" for w in norm["has_wgd"]]
ax.barh(range(len(norm)), norm["per_species"], color=bar_colors)
ax.set_yticks(range(len(norm)))
ax.set_yticklabels([f"{idx}  (n={row.clade_size})" for idx, row in norm.iterrows()])
for i, (_, row) in enumerate(norm.iterrows()):
    ax.text(row.per_species, i, f"  {row.per_species:,.0f}/tur  (ham {int(row.n_ogs):,})",
            va="center", fontsize=9)
ax.set_xlabel("lineage-specific orthogroup / tur (clade buyuklugune normalize)")
ax.set_title("Her clade'e ozgu orthogroup — tur basina\n"
             "Kirmizi = WGD turu iceren clade (sayim WGD duplikatlariyla sismis olabilir)")
ax.legend(handles=[
    plt.Rectangle((0, 0), 1, 1, color="#E63946", label="WGD'li clade"),
    plt.Rectangle((0, 0), 1, 1, color="#264653", label="WGD'siz clade"),
], loc="lower right")
plt.tight_layout()
out = OUTDIR / "03_lineage_specific_ogs.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5b] yazildi: {out}")

# ============================================================
# 4. UNIVERSAL VS SPECIES-SPECIFIC
# ============================================================
fig, axes = plt.subplots(1, 2, figsize=(13, 5))

# Sol: kategori sayilari
cat_counts = pd.Series({
    "universal\n(all 21)": (df["is_universal"] == 1).sum(),
    "single-copy\nuniversal": (df["is_single_copy_universal"] == 1).sum(),
    "lineage-specific": (df["is_lineage_specific"] == 1).sum(),
    "species-specific": (df["is_species_specific"] == 1).sum(),
    "other": len(df) - ((df["is_universal"] == 1) | (df["is_lineage_specific"] == 1) |
                         (df["is_species_specific"] == 1)).sum(),
})
axes[0].barh(cat_counts.index, cat_counts.values,
             color=["#264653","#2A9D8F","#E9C46A","#F4A261","#E76F51"])
for i, v in enumerate(cat_counts.values):
    axes[0].text(v, i, f" {v:,}", va="center")
axes[0].set_xlabel("n orthogroup")
axes[0].set_title("Orthogroup kategori dagilimi")

# Sag: OG size distribution
axes[1].hist(df["og_size_total"], bins=np.logspace(0, 3.5, 50), color="#264653", edgecolor="white")
axes[1].set_xscale("log")
axes[1].set_xlabel("OG size (protein sayisi, log)")
axes[1].set_ylabel("n orthogroup")
axes[1].set_title("OG size distribution")
plt.tight_layout()
out = OUTDIR / "04_og_categories.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5b] yazildi: {out}")

# ============================================================
# 5. 2-COPY RETAINED IN WGD VS NON-WGD
# ============================================================
# Her tur icin: kacin da OG'de o tur "2 kopya" tutuyor
n_2copy = []
for s in species_cols:
    col = f"copies_{s}"
    n = (df[col] == 2).sum()
    n_2copy.append({"species": s, "n_OGs_2copy": n,
                    "WGD": sp_wgd.get(s, False),
                    "outgroup": sp_out.get(s, False)})
nc = pd.DataFrame(n_2copy).sort_values(["WGD","outgroup","n_OGs_2copy"],
                                       ascending=[False, True, False])

fig, ax = plt.subplots(figsize=(13, 7))
colors = ["#E63946" if w else ("gray" if og else "#264653")
          for w, og in zip(nc["WGD"], nc["outgroup"])]
ax.bar(range(len(nc)), nc["n_OGs_2copy"], color=colors)
ax.set_xticks(range(len(nc)))
ax.set_xticklabels(nc["species"], rotation=45, ha="right")
ax.set_ylabel("n orthogroups with 2 copies")
ax.set_title("Her turde 2 kopya tutulan OG sayisi — WGD turleri (kirmizi) cok daha yuksek")
ax.legend(handles=[
    plt.Rectangle((0,0),1,1, color="#E63946", label="WGD"),
    plt.Rectangle((0,0),1,1, color="#264653", label="non-WGD"),
    plt.Rectangle((0,0),1,1, color="gray", label="outgroup"),
])
plt.tight_layout()
out = OUTDIR / "05_2copy_retention.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5b] yazildi: {out}")

print(f"\n[5b] === ozet ===")
print(cd.to_string(index=False))
