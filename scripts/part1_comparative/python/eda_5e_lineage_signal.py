#!/usr/bin/env python3
"""
FAZ 5e - Lineage-specific signal & set analysis (EDA).

Input:  results/aggregation_tables/4b_orthogroup_level.tsv
        species_metadata.tsv
Output: results/figures/5e/*.png

flow.md FAZ 5c karsiligi — "outlier ve sinyal taramasi":
  - hangi OG sadece bir clade'de var (lineage-exclusive)
  - flatfish-spesifik gen var mi (convergent evolution angle A)
  - clade'ler gen icerigi olarak ne kadar benziyor

Plot'lar:
  1. Pangenome kompozisyonu (core / soft-core / shell / cloud)
  2. Clade-exclusive OG sayilari (tur basina normalize, WGD isaretli)
  3. Flatfish-spesifik OG'ler + fonksiyonel karakter (Pfam)
  4. Clade'ler arasi Jaccard gen-icerik benzerligi
  5. UpSet — clade'ler arasi OG paylasim yapisi
"""

from __future__ import annotations
from pathlib import Path
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import upsetplot

_ROOT  = Path(os.environ.get("WORK_ROOT", "."))
INPUT  = _ROOT / "results/aggregation_tables/4b_orthogroup_level.tsv"
META   = _ROOT / "results/tables/species_metadata.tsv"  
OUTDIR = _ROOT / "results/figures/5e"
OUTDIR.mkdir(parents=True, exist_ok=True)

sns.set_style("white")
plt.rcParams.update({"font.size": 11, "figure.dpi": 100, "savefig.dpi": 200})

# ============================================================
# LOAD
# ============================================================
df = pd.read_csv(INPUT, sep="\t")
sp = pd.read_csv(META, sep="\t")
print(f"[5e] yuklendi: 4b={df.shape}  metadata={sp.shape}")

# Gercek tur kolonlari — 4b'deki copies_in_rainbow_trout / copies_in_chinese_sucker
# yardimci kolonlarini ele (bunlar gercek tur degil, aggregate_4b satir 181-182).
valid_species = set(sp["species"])
species_cols = [c for c in df.columns
                if c.startswith("copies_") and c.replace("copies_", "") in valid_species]
species = [c.replace("copies_", "") for c in species_cols]
print(f"[5e] {len(species)} gercek tur")

# Tur -> clade haritasi
sp_clade = dict(zip(sp["species"], sp["lineage_clade"]))
clade_members: dict[str, list[str]] = {}
for s in species:
    clade_members.setdefault(sp_clade[s], []).append(s)
clades = sorted(clade_members)
clade_size = {c: len(m) for c, m in clade_members.items()}

# WGD'li clade'ler (kirmizi vurgu icin)
_wgd = sp["has_4R_WGD"].astype(bool) | sp["has_independent_WGD"].astype(bool)
wgd_species = set(sp.loc[_wgd, "species"])
clade_has_wgd = {c: any(s in wgd_species for s in m) for c, m in clade_members.items()}

# OG x tur presence matrisi (copy > 0)
presence = df[species_cols].gt(0)
presence.columns = species
print(f"[5e] presence matrisi: {presence.shape}")

# OG x clade presence (clade'de >=1 tur varsa o clade 'present')
clade_present = pd.DataFrame(
    {c: presence[clade_members[c]].any(axis=1) for c in clades}
)

# ============================================================
# 1. PANGENOME KOMPOZISYONU
# ============================================================
# n_species_present zaten 4b'de var ama gercek-tur presence'tan tekrar
# hesaplayalim ki phantom kolon etkisi olmasin.
n_present = presence.sum(axis=1)
n_tot = len(species)

bins = pd.cut(
    n_present,
    bins=[0, 1, n_tot * 0.5, n_tot - 1, n_tot],
    labels=["cloud (1 tur)", f"shell (2-{int(n_tot*0.5)})",
            f"soft-core ({int(n_tot*0.5)+1}-{n_tot-1})", f"core ({n_tot}/{n_tot})"],
    include_lowest=True,
)
pan = bins.value_counts().reindex([
    f"core ({n_tot}/{n_tot})",
    f"soft-core ({int(n_tot*0.5)+1}-{n_tot-1})",
    f"shell (2-{int(n_tot*0.5)})",
    "cloud (1 tur)",
])

fig, ax = plt.subplots(figsize=(10, 4.5))
pan_colors = ["#264653", "#2A9D8F", "#E9C46A", "#E76F51"]
ax.barh(range(len(pan)), pan.values, color=pan_colors)
ax.set_yticks(range(len(pan)))
ax.set_yticklabels(pan.index)
for i, v in enumerate(pan.values):
    ax.text(v, i, f"  {v:,}  ({100*v/len(df):.1f}%)", va="center", fontsize=10)
ax.set_xlabel("orthogroup sayisi")
ax.set_title(f"Pangenome kompozisyonu — {len(df):,} OG, {n_tot} tur\n"
             "core = her turde var, cloud = tek turde (potansiyel yeni/ozgun gen)")
ax.invert_yaxis()
plt.tight_layout()
out = OUTDIR / "01_pangenome_composition.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5e] yazildi: {out}")

# ============================================================
# 2. CLADE-EXCLUSIVE OG SAYILARI
# ============================================================
# Bir OG "clade C'ye ozel" = present olan TUM turler C'ye ait (ve >=1 present).
# Ham sayim yaniltici (clade'ler 1-5 tur), bu yuzden tur basina normalize.
n_clades_present = clade_present.sum(axis=1)
exclusive_mask = (n_clades_present == 1) & (n_present > 0)

excl_counts = {}
for c in clades:
    excl_counts[c] = int((exclusive_mask & clade_present[c]).sum())

excl = pd.DataFrame({"n_excl_ogs": pd.Series(excl_counts)})
excl["clade_size"]  = excl.index.map(clade_size)
excl["per_species"] = excl["n_excl_ogs"] / excl["clade_size"]
excl["has_wgd"]     = excl.index.map(clade_has_wgd)
excl = excl.sort_values("per_species")

fig, ax = plt.subplots(figsize=(11, 6))
bar_colors = ["#E63946" if w else "#264653" for w in excl["has_wgd"]]
ax.barh(range(len(excl)), excl["per_species"], color=bar_colors)
ax.set_yticks(range(len(excl)))
ax.set_yticklabels([f"{idx}  (n={int(row.clade_size)})" for idx, row in excl.iterrows()])
for i, (_, row) in enumerate(excl.iterrows()):
    ax.text(row.per_species, i, f"  {row.per_species:,.0f}/tur  (ham {int(row.n_excl_ogs):,})",
            va="center", fontsize=9)
ax.set_xlabel("clade-exclusive orthogroup / tur (clade buyuklugune normalize)")
ax.set_title("Sadece tek clade'de bulunan OG'ler — tur basina\n"
             "Kirmizi = WGD turu iceren clade (WGD duplikatlari sayimi sisirebilir)")
ax.legend(handles=[
    plt.Rectangle((0, 0), 1, 1, color="#E63946", label="WGD'li clade"),
    plt.Rectangle((0, 0), 1, 1, color="#264653", label="WGD'siz clade"),
], loc="lower right")
plt.tight_layout()
out = OUTDIR / "02_clade_exclusive_ogs.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5e] yazildi: {out}")

# ============================================================
# 3. FLATFISH-SPESIFIK OG'LER + FONKSIYONEL KARAKTER
# ============================================================
# Carangaria-Pleuronectiformes = 3 flatfish (common_dab, european_flounder,
# pacific_halibut). Angle A: bu 3 turde paylasilan, baska hicbir turde
# olmayan OG'ler convergent flatfish evrimi adaylari.
FLATFISH_CLADE = "Carangaria-Pleuronectiformes"
flatfish = clade_members.get(FLATFISH_CLADE, [])
other_species = [s for s in species if s not in flatfish]

if len(flatfish) >= 2:
    n_in_flatfish = presence[flatfish].sum(axis=1)
    absent_elsewhere = ~presence[other_species].any(axis=1)
    # Tam k flatfish'te VE baska turde yok
    k_specific = {
        k: int(((n_in_flatfish == k) & absent_elsewhere).sum())
        for k in range(1, len(flatfish) + 1)
    }
    strict_mask = (n_in_flatfish == len(flatfish)) & absent_elsewhere

    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))

    # Sol: kac flatfish'te paylasiliyor (baska turde yok)
    ks = list(k_specific)
    axes[0].bar([str(k) for k in ks], [k_specific[k] for k in ks],
                color=["#A8DADC", "#457B9D", "#1D3557"][:len(ks)])
    for i, k in enumerate(ks):
        axes[0].text(i, k_specific[k], f" {k_specific[k]:,}", ha="center", va="bottom")
    axes[0].set_xlabel(f"kac flatfish turunde paylasiliyor (n_flatfish={len(flatfish)})")
    axes[0].set_ylabel("orthogroup sayisi")
    axes[0].set_title("Flatfish'e ozel OG'ler\n"
                      f"(baska {len(other_species)} turun hicbirinde yok)")

    # Sag: strict flatfish-spesifik OG'lerin Pfam karakteri
    strict_ogs = df[strict_mask]
    if "consensus_pfam" in df.columns and len(strict_ogs) > 0:
        pf = (strict_ogs["consensus_pfam"].dropna()
              .replace("", np.nan).dropna())
        n_no_pfam = len(strict_ogs) - len(pf)
        top_pf = pf.value_counts().head(15)
        if len(top_pf) > 0:
            axes[1].barh(range(len(top_pf)), top_pf.values, color="#E63946", alpha=0.85)
            axes[1].set_yticks(range(len(top_pf)))
            axes[1].set_yticklabels(top_pf.index, fontsize=9)
            axes[1].invert_yaxis()
        axes[1].set_xlabel("strict flatfish-spesifik OG sayisi")
        axes[1].set_title(f"Strict flatfish-spesifik OG'lerin Pfam'lari\n"
                          f"(n={len(strict_ogs):,} OG, {n_no_pfam:,} Pfam'siz)")
    else:
        axes[1].text(0.5, 0.5, "strict flatfish-spesifik OG yok\nveya consensus_pfam bos",
                     ha="center", va="center")
        axes[1].axis("off")

    plt.suptitle("Flatfish convergent evolution adaylari (flow.md Angle A)", y=1.02)
    plt.tight_layout()
    out = OUTDIR / "03_flatfish_specific.png"
    plt.savefig(out, bbox_inches="tight"); plt.close()
    print(f"[5e] yazildi: {out}  | strict flatfish-spesifik OG: {int(strict_mask.sum()):,}")
else:
    print(f"[5e] ATLA: flatfish clade '{FLATFISH_CLADE}' yetersiz tur ({len(flatfish)})")

# ============================================================
# 4. CLADE JACCARD GEN-ICERIK BENZERLIGI
# ============================================================
# Jaccard(C1,C2) = |her ikisinde de present OG| / |en az birinde present OG|
jac = pd.DataFrame(index=clades, columns=clades, dtype=float)
for a in clades:
    for b in clades:
        inter = (clade_present[a] & clade_present[b]).sum()
        union = (clade_present[a] | clade_present[b]).sum()
        jac.loc[a, b] = inter / union if union else np.nan

fig, ax = plt.subplots(figsize=(10, 8.5))
sns.heatmap(jac.astype(float), annot=True, fmt=".2f", cmap="YlGnBu",
            vmin=0, vmax=1, cbar_kws={"label": "Jaccard (OG presence)"},
            linewidths=0.4, ax=ax)
ax.set_title("Clade'ler arasi gen-icerik benzerligi (Jaccard)\n"
             "yuksek = benzer OG repertuari paylasimi")
plt.xticks(rotation=45, ha="right")
plt.yticks(rotation=0)
plt.tight_layout()
out = OUTDIR / "04_clade_jaccard.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5e] yazildi: {out}")

# ============================================================
# 5. UPSET — CLADE PAYLASIM YAPISI
# ============================================================
# Her OG hangi clade kombinasyonunda present? En buyuk kesisimleri goster.
upset_data = upsetplot.from_indicators(clades, data=clade_present.astype(bool))
min_size = max(50, int(len(df) * 0.003))   # cok kucuk kesisimleri ele
fig = plt.figure(figsize=(14, 8))
try:
    upsetplot.UpSet(upset_data, subset_size="count", sort_by="cardinality",
                    show_counts=True, min_subset_size=min_size,
                    element_size=None).plot(fig=fig)
    fig.suptitle(f"Clade paylasim yapisi — OG presence kombinasyonlari "
                 f"(min {min_size:,} OG)", y=1.0)
except Exception as e:   # upsetplot surum farki olursa grafik bos kalmasin
    plt.close(fig)
    fig = plt.figure(figsize=(10, 4))
    plt.text(0.5, 0.5, f"UpSet ciktisi uretilemedi: {e}", ha="center", va="center")
    plt.axis("off")
out = OUTDIR / "05_clade_upset.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5e] yazildi: {out}")

# ============================================================
# OZET
# ============================================================
print(f"\n[5e] === ozet ===")
print(f"Pangenome: core={pan.iloc[0]:,}  cloud={pan.iloc[-1]:,}")
print(f"Clade-exclusive OG (tur basina en yuksek): "
      f"{excl['per_species'].idxmax()} = {excl['per_species'].max():.0f}/tur")
if len(flatfish) >= 2:
    print(f"Flatfish strict-spesifik OG: {int(strict_mask.sum()):,}")
