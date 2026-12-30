#!/usr/bin/env python3
"""
FAZ 5d - Functional category (GO Slim) EDA.

Input:  results/aggregation_tables/4d_functional_category.tsv
Output: results/figures/5d/*.png

Plot'lar:
  1. Top 25 fonksiyonel kategori (n protein)
  2. RT proteome shift bar — WGD retention bias signature (BU TEZIN ALTIN GRAFIGI)
  3. CS proteome shift bar
  4. RT vs CS shift scatter — convergent retention bias
  5. Category x species heatmap (en yuksek varyans gosteren)
"""

from __future__ import annotations
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

INPUT  = Path("results/aggregation_tables/4d_functional_category.tsv")
OUTDIR = Path("results/figures/5d")
OUTDIR.mkdir(parents=True, exist_ok=True)

sns.set_style("white")
plt.rcParams.update({"font.size": 11, "figure.dpi": 100, "savefig.dpi": 200})

df = pd.read_csv(INPUT, sep="\t")
print(f"[5d] yuklendi: {df.shape}")

# ============================================================
# DUZELTILMIS NORMALIZASYON + ANLAMLILIK
# ============================================================
# SORUN: tablodaki proteome_shift_rt/cs, paydada turun TUM proteomunu (GO'su
# olmayan proteinler dahil) kullaniyor. Turler arasi GO-annotation orani farkli
# oldugu icin bu, biyoloji yerine annotation kalitesini yansitabiliyor —
# nitekim 53 kategorinin ~40'i pozitif, dagilim ortalamasi +0.14 (0 degil).
#
# COZUM 1: paydayi "turun toplam GO-slim atamasi" yap. Annotation oranindan
#          bagimsiz, turler arasi dogrudan kiyaslanabilir bir kesir verir.
# COZUM 2: her WGD turunu 18 non-WGD turun kendi dagilimina karsi z-skorla;
#          boylece "bu sapma anlamli mi" sorusu cevaplanabiliyor.
from scipy.stats import norm as _norm, pearsonr

SP_META = Path("species_metadata.tsv")
spm = pd.read_csv(SP_META, sep="\t")
_wgd = spm["has_4R_WGD"].astype(bool) | spm["has_independent_WGD"].astype(bool)
wgd_species     = spm.loc[_wgd, "species"].tolist()
non_wgd_species = spm.loc[~_wgd & ~spm["is_outgroup"].astype(bool), "species"].tolist()
print(f"[5d] WGD: {wgd_species} | non-WGD teleost: {len(non_wgd_species)}")

count_cols = [c for c in df.columns if c.startswith("count_")]
# Her tur icin toplam slim atamasi = annotation-rate-bagimsiz payda
sp_slim_total = {c.replace("count_", ""): df[c].sum() for c in count_cols}


def _frac(species: str) -> pd.Series:
    """Bu turun fonksiyonel anotasyon butcesinin yuzde kaci bu kategoride."""
    return 100.0 * df[f"count_{species}"] / sp_slim_total[species]


frac_rt  = _frac("rainbow_trout")
frac_cs  = _frac("chinese_sucker")
nw_fracs = pd.DataFrame({s: _frac(s) for s in non_wgd_species})
nw_mean  = nw_fracs.mean(axis=1)
nw_std   = nw_fracs.std(axis=1, ddof=1)

df["frac_rt"]  = frac_rt
df["frac_cs"]  = frac_cs
df["frac_nw"]  = nw_mean
df["shift_rt"] = frac_rt - nw_mean          # DUZELTILMIS proteome shift
df["shift_cs"] = frac_cs - nw_mean
# z-skor: WGD turu, non-WGD turlerin yayilimina gore nerede?
df["z_rt"] = (frac_rt - nw_mean) / nw_std.replace(0, np.nan)
df["z_cs"] = (frac_cs - nw_mean) / nw_std.replace(0, np.nan)
df["p_rt"] = 2 * _norm.sf(df["z_rt"].abs())  # iki yonlu normal-yaklasim p
df["p_cs"] = 2 * _norm.sf(df["z_cs"].abs())

print(f"[5d] duzeltilmis shift_rt: ort={df['shift_rt'].mean():.3f} "
      f"poz={int((df['shift_rt'] > 0).sum())} neg={int((df['shift_rt'] < 0).sum())} "
      f"| p<0.05: {int((df['p_rt'] < 0.05).sum())}")

# ============================================================
# 1. TOP 25 BY n_proteins
# ============================================================
top25 = df.nlargest(25, "n_proteins_assigned")
ns_color = {"biological_process":"#E63946",
            "molecular_function":"#1D3557",
            "cellular_component":"#2A9D8F"}
colors = [ns_color.get(ns, "gray") for ns in top25["namespace"]]

fig, ax = plt.subplots(figsize=(11, 9))
ax.barh(range(len(top25)), top25["n_proteins_assigned"], color=colors)
ax.set_yticks(range(len(top25)))
labels = [f"{r['slim_name'][:35]}  ({r['slim_id']})" for _, r in top25.iterrows()]
ax.set_yticklabels(labels, fontsize=9)
ax.set_xlabel("n proteins assigned (across all species)")
ax.set_title("Top-25 GO Slim kategorisi")
ax.invert_yaxis()
ax.legend(handles=[plt.Rectangle((0,0),1,1, color=c, label=l)
                   for l, c in ns_color.items()], loc="lower right")
plt.tight_layout()
out = OUTDIR / "01_top25_categories.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5d] yazildi: {out}")

# ============================================================
# 2. RT PROTEOME SHIFT BAR (TEZIN ALTIN GRAFIGI — DUZELTILMIS)
# ============================================================
# Hem pozitif hem negatif gosterilir (tek yonlu degil); yildiz = non-WGD
# turlerin dagilimina gore p<0.05. Boylece "+1% anlamli mi" cevaplaniyor.
def _shift_bar(score_col: str, z_col: str, p_col: str, title: str, fname: str) -> None:
    ranked = df.sort_values(score_col, ascending=False)
    sel = pd.concat([ranked.head(15), ranked.tail(10)])
    fig, ax = plt.subplots(figsize=(12, 10))
    colors = ["#E63946" if s > 0 else "#1D3557" for s in sel[score_col]]
    y = range(len(sel))
    ax.barh(y, sel[score_col], color=colors)
    ax.set_yticks(y)
    labels = []
    for _, r in sel.iterrows():
        star = " *" if r[p_col] < 0.05 else ""
        labels.append(f"{r['slim_name'][:38]} ({r['namespace'][:2]}){star}")
    ax.set_yticklabels(labels, fontsize=9)
    ax.set_xlabel("Duzeltilmis proteome shift  (% WGD − % non-WGD; "
                  "payda = turun toplam GO-slim atamasi)")
    ax.set_title(title)
    ax.invert_yaxis()
    ax.axvline(0, color="black", linewidth=0.8)
    for i, (_, r) in enumerate(sel.iterrows()):
        v = r[score_col]
        ha = "left" if v >= 0 else "right"
        off = 0.005 if v >= 0 else -0.005
        ax.text(v + off, i, f"{v:+.2f}% (z={r[z_col]:.1f})",
                va="center", ha=ha, fontsize=8)
    plt.tight_layout()
    out = OUTDIR / fname
    plt.savefig(out, bbox_inches="tight"); plt.close()
    print(f"[5d] yazildi: {out}")


_shift_bar(
    "shift_rt", "z_rt", "p_rt",
    "Rainbow trout (Ss4R) — fonksiyonel kategori retention bias (DUZELTILMIS)\n"
    "* = non-WGD dagilimina gore p<0.05  |  pozitif=RT'de zenginlesmis, negatif=fakirlesmis",
    "02_rt_proteome_shift.png",
)
print("[5d]   ^-- TEZIN ALTIN GRAFIGI (duzeltilmis payda + anlamlilik)")

# ============================================================
# 3. CS PROTEOME SHIFT BAR (DUZELTILMIS)
# ============================================================
_shift_bar(
    "shift_cs", "z_cs", "p_cs",
    "Chinese sucker (Cs WGD) — fonksiyonel kategori retention bias (DUZELTILMIS)\n"
    "* = non-WGD dagilimina gore p<0.05",
    "03_cs_proteome_shift.png",
)

# ============================================================
# 4. RT vs CS SHIFT SCATTER (CONVERGENT) — DUZELTILMIS + PERMUTASYON TESTI
# ============================================================
fig, ax = plt.subplots(figsize=(10, 10))
x, y = df["shift_rt"], df["shift_cs"]
ax.scatter(x, y, alpha=0.55, s=70, color="#1D3557", edgecolor="black", linewidth=0.4)

mx = max(x.max(), y.max()) + 0.15
mn = min(x.min(), y.min()) - 0.15
ax.plot([mn, mx], [mn, mx], "k--", alpha=0.5, label="y=x (tam convergence)")
ax.axhline(0, color="gray", linewidth=0.5)
ax.axvline(0, color="gray", linewidth=0.5)

# Her iki WGD'de de anlamli (p<0.05) ve pozitif olanlari vurgula + isimlendir
both_sig = df[(df["p_rt"] < 0.05) & (df["p_cs"] < 0.05) &
              (df["shift_rt"] > 0) & (df["shift_cs"] > 0)]
ax.scatter(both_sig["shift_rt"], both_sig["shift_cs"],
           color="#E63946", s=130, edgecolor="black", linewidth=0.7,
           label=f"ikisinde de p<0.05 & poz (n={len(both_sig)})", zorder=5)
# Etiketleri y'ye gore siralayip sabit araliklarla yerlestir (cakisma yok)
_bs = both_sig.sort_values("shift_cs", ascending=False)
for k, (_, r) in enumerate(_bs.iterrows()):
    ax.annotate(r["slim_name"][:28],
                (r["shift_rt"], r["shift_cs"]),
                xytext=(mn + (mx - mn) * 0.50, mx - k * (mx - mn) * 0.055),
                fontsize=8.5, color="#E63946", fontweight="bold",
                arrowprops=dict(arrowstyle="-", color="#E63946", lw=0.5, alpha=0.6))

# Gozlemlenen korelasyon + permutasyon testi (parametrik p yerine)
r_obs, _ = pearsonr(x, y)
rng = np.random.default_rng(42)
n_perm = 10000
y_arr = y.to_numpy()
perm_r = np.array([pearsonr(x, rng.permutation(y_arr))[0] for _ in range(n_perm)])
p_perm = float((np.abs(perm_r) >= abs(r_obs)).mean())

ax.set_xlabel("RT duzeltilmis shift  (% RT − % non-WGD)")
ax.set_ylabel("CS duzeltilmis shift  (% CS − % non-WGD)")
ax.set_title("Convergent ohnolog retention bias (DUZELTILMIS)\n"
             "Iki bagimsiz WGD ayni kategorileri mi koruyor?")
ax.text(0.04, 0.96,
        f"Pearson r = {r_obs:.3f}\n"
        f"permutasyon p = {p_perm:.4f}  ({n_perm:,} kaydirma)\n"
        f"NOT: GO slim kategorileri hiyerarsik — tam bagimsiz degil,\n"
        f"p degeri muhafazakar yorumlanmali",
        transform=ax.transAxes, fontsize=9.5, va="top",
        bbox=dict(boxstyle="round", facecolor="white", alpha=0.85))
ax.legend(loc="lower right")
plt.tight_layout()
out = OUTDIR / "04_convergent_shift.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5d] yazildi: {out}")
print(f"[5d] RT/CS shift convergence: r={r_obs:.3f}, permutasyon p={p_perm:.4f}")

# ============================================================
# 5. CATEGORY × SPECIES HEATMAP
# ============================================================
species = [c.replace("count_", "") for c in count_cols]

mat = df.set_index("slim_name")[count_cols].apply(pd.to_numeric, errors="coerce")
mat.columns = species
# Tur-bazli normalize: her turun toplam slim atamasina bol (annotation-rate-bagimsiz)
mat_pct = mat.div(mat.sum(axis=0), axis=1) * 100
# En cok varyans gosteren 25 kategori
top_var = mat_pct.var(axis=1).nlargest(25).index
mat_top = mat_pct.loc[top_var]
# Satir-bazli z-score: 1-2 buyuk kategori tum renk skalasini domine etmesin diye
mat_z = mat_top.sub(mat_top.mean(axis=1), axis=0).div(
        mat_top.std(axis=1).replace(0, np.nan), axis=0)

fig, ax = plt.subplots(figsize=(13, 10))
sns.heatmap(mat_z, cmap="RdBu_r", center=0, linewidths=0.3,
            cbar_kws={"label": "z-score (satir-bazli: kategori icinde turler arasi sapma)"},
            ax=ax)
ax.set_title("GO Slim kategori × tur — en variant 25 kategori (satir z-score)\n"
             "Kirmizi = o tur o kategoride digerlerinden yuksek, mavi = dusuk")
plt.xticks(rotation=45, ha="right")
plt.tight_layout()
out = OUTDIR / "05_category_species_heatmap.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5d] yazildi: {out}")

print(f"\n[5d] === ozet ===")
print(f"Hem RT hem CS'de p<0.05 & pozitif (duzeltilmis) kategori sayisi: {len(both_sig)}")
print(f"  -> Bunlar tezde convergent ohnolog retention bias kanitidir")
print(f"convergence: Pearson r={r_obs:.3f}, permutasyon p={p_perm:.4f}")
print(f"\nTop convergent kategoriler:")
print(both_sig.sort_values("shift_rt", ascending=False)[
    ["slim_id", "slim_name", "shift_rt", "shift_cs", "z_rt", "z_cs"]
].to_string(index=False))
