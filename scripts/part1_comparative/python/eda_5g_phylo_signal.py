#!/usr/bin/env python3
"""
FAZ 5g - Phylogenetic signal (EDA).

Input:  results/aggregation_tables/4a_species_level.tsv
        species_metadata.tsv
        results/orthofinder/run/output/Results_*/Species_Tree/SpeciesTree_rooted.txt
Output: results/figures/5g/*.png

flow.md FAZ 5d karsiligi — "phylogenetic structure":
Her continuous feature icin filogenetik sinyal olcer. Sinyal varsa
tur-arasi karsilastirma filogeniden bagimsiz degildir → FAZ 7'de
PGLS / PIC zorunlu olur. Bu grafikler o karari besler.

Metrikler (elle, formul referansli):
  - Pagel's lambda : ML tahmin + likelihood-ratio testi (Pagel 1999;
                     Freckleton, Harvey & Pagel 2002, Am Nat 160:712)
  - Blomberg's K   : gozlenen/BM-beklenen sinyal orani + permutasyon testi
                     (Blomberg, Garland & Ives 2003, Evolution 57:717)

Plot'lar:
  1. Pagel's lambda — top 25 feature (LRT anlamlilik yildizi)
  2. Blomberg's K — top 25 feature (K=1 BM referans, permutasyon yildizi)
  3. lambda vs K scatter — iki metrik uyumlu mu
  4. Yuksek-sinyal feature'lar — tur agaci sirasinda heatmap
  5. lambda dagilimi — proteomun ne kadari filogenetik yapili
"""

from __future__ import annotations
from pathlib import Path
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.optimize import minimize_scalar
from scipy.stats import chi2

_ROOT  = Path(os.environ.get("WORK_ROOT", "."))
INPUT  = _ROOT / "results/aggregation_tables/4a_species_level.tsv"
META   = _ROOT / "results/tables/species_metadata.tsv"
OUTDIR = _ROOT / "results/figures/5g"
OUTDIR.mkdir(parents=True, exist_ok=True)

sns.set_style("white")
plt.rcParams.update({"font.size": 11, "figure.dpi": 100, "savefig.dpi": 200})

N_PERM = 999          # Blomberg's K permutasyon testi
SEED   = 42

# ============================================================
# SPECIES TREE — bu script tree olmadan calismaz
# ============================================================
tree_glob = list((_ROOT / "results/orthofinder/run/output").glob(
    "Results_*/Species_Tree/SpeciesTree_rooted.txt"))
if not tree_glob:
    print("[5g] HATA: species tree bulunamadi — FAZ 5 OrthoFinder ciktisi gerekli:")
    print("[5g]   results/orthofinder/run/output/Results_*/Species_Tree/SpeciesTree_rooted.txt")
    fig, ax = plt.subplots(figsize=(9, 3))
    ax.text(0.5, 0.5, "Species tree bulunamadi — eda_5g calistirilamadi.\n"
            "OrthoFinder FAZ 5 ciktisi gerekli.", ha="center", va="center")
    ax.axis("off")
    plt.savefig(OUTDIR / "00_no_tree.png", bbox_inches="tight"); plt.close()
    raise SystemExit(1)

from Bio import Phylo
tree_path = tree_glob[0]
tree = Phylo.read(str(tree_path), "newick")
print(f"[5g] species tree: {tree_path}")

# ============================================================
# LOAD + FEATURE SECIMI
# ============================================================
df = pd.read_csv(INPUT, sep="\t")
sp = pd.read_csv(META, sep="\t")
print(f"[5g] 4a yuklendi: {df.shape}")

META_COLS = {"species", "scientific_name", "common_name", "ncbi_taxid", "order",
             "family", "lineage_clade", "has_4R_WGD", "has_independent_WGD",
             "is_outgroup", "habitat", "climate_zone", "trophic_guild"}

# tree yaprak isimleri ile 4a turlerinin kesisimi
leaf_order = [t.name for t in tree.get_terminals()]
shared = [s for s in leaf_order if s in set(df["species"])]
print(f"[5g] tree yapragi: {len(leaf_order)} | 4a turu: {df['species'].nunique()} "
      f"| ortak: {len(shared)}")
if len(shared) < 5:
    raise SystemExit("[5g] HATA: tree ile 4a arasinda <5 ortak tur — isim uyumunu kontrol et")

df = df[df["species"].isin(shared)].set_index("species").loc[shared]

# Continuous feature'lar: numerik, sabit degil, en az 5 farkli deger
feat_cols = []
for c in df.columns:
    if c in META_COLS:
        continue
    v = pd.to_numeric(df[c], errors="coerce")
    if v.notna().sum() == len(df) and v.std(ddof=1) > 1e-9 and v.nunique() >= 5:
        feat_cols.append(c)
print(f"[5g] {len(feat_cols)} continuous feature test edilecek")

# z-score (lambda/K olcek-bagimsiz; standardizasyon sadece sayisal kararlilik
# ve heatmap icin)
F = df[feat_cols].apply(pd.to_numeric, errors="coerce")
Fz = (F - F.mean()) / F.std(ddof=1)

# ============================================================
# FILOGENETIK VCV MATRISI
# ============================================================
# C[i,j] = root'tan MRCA(i,j)'ye kadar paylasilan dal uzunlugu.
# Ozdeslik: paylasilan yol = (d(root,i) + d(root,j) - d(i,j)) / 2
leaves = {t.name: t for t in tree.get_terminals()}
depths = tree.depths()                       # clade -> root'tan uzaklik
rt = {name: depths[leaves[name]] for name in shared}

n = len(shared)
C = np.zeros((n, n))
for i, a in enumerate(shared):
    for j in range(i, n):
        b = shared[j]
        if i == j:
            C[i, j] = rt[a]
        else:
            pat = tree.distance(leaves[a], leaves[b])
            C[i, j] = C[j, i] = (rt[a] + rt[b] - pat) / 2.0

# Sayisal kararlilik: C pozitif-definit degilse minik ridge ekle
sign, _ = np.linalg.slogdet(C)
if sign <= 0:
    C = C + 1e-8 * np.mean(np.diag(C)) * np.eye(n)
    print("[5g] NOT: VCV'ye sayisal kararlilik icin minik ridge eklendi")

Cinv = np.linalg.inv(C)
ONES = np.ones(n)
_oCo = ONES @ Cinv @ ONES                    # 1' C^-1 1
_E_K = (np.trace(C) - n / _oCo) / (n - 1)    # Blomberg K beklenen oran

# ============================================================
# METRIK FONKSIYONLARI
# ============================================================
def blombergs_k(x: np.ndarray) -> float:
    """Blomberg's K = (gozlenen MSE0/MSE) / (BM-beklenen oran)."""
    a = (ONES @ Cinv @ x) / _oCo             # filogenetik ortalama
    u = x - a
    mse0 = (u @ u) / (n - 1)                 # filogeni-disi residual varyans
    mse = (u @ Cinv @ u) / (n - 1)           # filogeni-duzeltilmis varyans
    if mse <= 0:
        return np.nan
    return (mse0 / mse) / _E_K


def _pagel_neg_loglik(lam: float, x: np.ndarray) -> float:
    """lambda-donusturulmus VCV altinda profil negatif log-likelihood."""
    V = C.copy()
    off = ~np.eye(n, dtype=bool)
    V[off] = lam * C[off]                    # off-diagonal *= lambda
    sgn, logdet = np.linalg.slogdet(V)
    if sgn <= 0:
        V = V + 1e-8 * np.mean(np.diag(V)) * np.eye(n)
        sgn, logdet = np.linalg.slogdet(V)
    Vinv = np.linalg.inv(V)
    oVo = ONES @ Vinv @ ONES
    a = (ONES @ Vinv @ x) / oVo
    u = x - a
    sigma2 = (u @ Vinv @ u) / n              # profil ML sigma^2
    if sigma2 <= 0:
        return 1e12
    ll = -0.5 * (n * np.log(2 * np.pi) + n * np.log(sigma2) + logdet + n)
    return -ll


def pagels_lambda(x: np.ndarray) -> tuple[float, float]:
    """ML lambda + LRT p (H0: lambda=0, star phylogeny). Donus: (lambda, p)."""
    res = minimize_scalar(_pagel_neg_loglik, bounds=(0.0, 1.0),
                          method="bounded", args=(x,))
    lam_hat = float(res.x)
    ll_hat = -res.fun
    ll_null = -_pagel_neg_loglik(0.0, x)     # lambda=0 → sinyal yok
    lr = 2.0 * (ll_hat - ll_null)
    p = float(chi2.sf(max(lr, 0.0), df=1))
    return lam_hat, p

# ============================================================
# HER FEATURE ICIN HESAPLA
# ============================================================
rng = np.random.default_rng(SEED)
rows = []
for c in feat_cols:
    x = Fz[c].to_numpy(dtype=float)
    lam, p_lam = pagels_lambda(x)
    k = blombergs_k(x)
    # K permutasyon testi: tip etiketlerini karistir, K_obs'tan buyuk mu
    k_perm = np.array([blombergs_k(rng.permutation(x)) for _ in range(N_PERM)])
    p_k = (np.sum(k_perm >= k) + 1) / (N_PERM + 1)
    rows.append({"feature": c, "lambda": lam, "p_lambda": p_lam,
                 "K": k, "p_K": p_k})

res = pd.DataFrame(rows)
res["sig_lambda"] = res["p_lambda"] < 0.05
res["sig_K"] = res["p_K"] < 0.05
print(f"[5g] anlamli filogenetik sinyal: "
      f"lambda {res['sig_lambda'].sum()}/{len(res)}  |  "
      f"K {res['sig_K'].sum()}/{len(res)}")

# ============================================================
# 1. PAGEL'S LAMBDA — TOP 25
# ============================================================
def _short(name, m=34):
    return name if len(name) <= m else name[:m - 1] + "…"

top_lam = res.nlargest(25, "lambda").iloc[::-1]
fig, ax = plt.subplots(figsize=(11, 9))
colors = ["#E63946" if l > 0.7 else ("#F4A261" if l > 0.3 else "#A8DADC")
          for l in top_lam["lambda"]]
ax.barh(range(len(top_lam)), top_lam["lambda"], color=colors)
ax.set_yticks(range(len(top_lam)))
ax.set_yticklabels([_short(f) + (" *" if s else "")
                    for f, s in zip(top_lam["feature"], top_lam["sig_lambda"])],
                   fontsize=9)
for i, (_, r) in enumerate(top_lam.iterrows()):
    ax.text(r["lambda"], i, f"  λ={r['lambda']:.2f} (p={r['p_lambda']:.3f})",
            va="center", fontsize=8)
ax.axvline(1.0, color="gray", linestyle="--", alpha=0.6)
ax.set_xlabel("Pagel's λ  (0 = sinyal yok,  1 = Brownian motion kadar guclu)")
ax.set_title("En guclu filogenetik sinyalli 25 feature — Pagel's λ\n"
             "* = LRT p<0.05  |  kirmizi λ>0.7  turuncu λ>0.3")
ax.set_xlim(0, 1.05)
plt.tight_layout()
out = OUTDIR / "01_pagels_lambda.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5g] yazildi: {out}")

# ============================================================
# 2. BLOMBERG'S K — TOP 25
# ============================================================
top_k = res.nlargest(25, "K").iloc[::-1]
fig, ax = plt.subplots(figsize=(11, 9))
colors = ["#E63946" if s else "#A8DADC" for s in top_k["sig_K"]]
ax.barh(range(len(top_k)), top_k["K"], color=colors)
ax.set_yticks(range(len(top_k)))
ax.set_yticklabels([_short(f) + (" *" if s else "")
                    for f, s in zip(top_k["feature"], top_k["sig_K"])],
                   fontsize=9)
for i, (_, r) in enumerate(top_k.iterrows()):
    ax.text(r["K"], i, f"  K={r['K']:.2f} (p={r['p_K']:.3f})",
            va="center", fontsize=8)
ax.axvline(1.0, color="black", linestyle="--", alpha=0.7, label="K=1 (BM beklentisi)")
ax.set_xlabel("Blomberg's K  (>1 akrabalar beklenenden benzer, <1 homoplazi/labil)")
ax.set_title("En yuksek Blomberg's K'li 25 feature\n"
             "* = permutasyon p<0.05 (kirmizi)")
ax.legend(loc="lower right")
plt.tight_layout()
out = OUTDIR / "02_blombergs_k.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5g] yazildi: {out}")

# ============================================================
# 3. LAMBDA vs K SCATTER
# ============================================================
fig, ax = plt.subplots(figsize=(9, 8))
both_sig = res["sig_lambda"] & res["sig_K"]
ax.scatter(res.loc[~both_sig, "lambda"], res.loc[~both_sig, "K"],
           color="gray", alpha=0.4, s=25, label="anlamli degil / tek metrik")
ax.scatter(res.loc[both_sig, "lambda"], res.loc[both_sig, "K"],
           color="#E63946", alpha=0.8, s=45, label="her iki metrik p<0.05")
ax.axhline(1.0, color="black", linestyle="--", alpha=0.5)
ax.axvline(1.0, color="gray", linestyle="--", alpha=0.5)
# en uc 8 feature'i isaretle
extreme = res.assign(_m=res["lambda"] + res["K"].clip(0, 3) / 3).nlargest(8, "_m")
for _, r in extreme.iterrows():
    ax.annotate(_short(r["feature"], 24), (r["lambda"], r["K"]),
                fontsize=7, alpha=0.8, xytext=(4, 4), textcoords="offset points")
ax.set_xlabel("Pagel's λ")
ax.set_ylabel("Blomberg's K")
ax.set_title("Iki filogenetik-sinyal metrigi uyumlu mu?\n"
             "sag-ust = guclu yapili feature'lar")
ax.legend()
ax.grid(alpha=0.2)
plt.tight_layout()
out = OUTDIR / "03_lambda_vs_k.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5g] yazildi: {out}")

# ============================================================
# 4. YUKSEK-SINYAL FEATURE'LAR — TUR AGACI SIRASINDA HEATMAP
# ============================================================
# Sutunlar tree yaprak sirasinda. Sinyal gercekse agacta komsu turler
# benzer renk gosterir (z-score, RdBu_r).
top_signal = res[res["sig_lambda"]].nlargest(15, "lambda")["feature"].tolist()
if not top_signal:
    top_signal = res.nlargest(15, "lambda")["feature"].tolist()

heat = Fz.loc[shared, top_signal].T            # feature x tur (tree sirasinda)
heat.index = [_short(f, 30) for f in heat.index]

fig, ax = plt.subplots(figsize=(13, 7))
sns.heatmap(heat, cmap="RdBu_r", center=0, vmin=-2.5, vmax=2.5,
            cbar_kws={"label": "z-score (tur-arasi)"}, linewidths=0.3, ax=ax)
ax.set_title("Yuksek filogenetik-sinyalli feature'lar — sutunlar tur agaci sirasinda\n"
             "Sinyal gercekse agacta komsu turler benzer renk gosterir")
ax.set_xlabel("tur (OrthoFinder species tree yaprak sirasi)")
ax.set_ylabel("")
plt.xticks(rotation=45, ha="right")
plt.tight_layout()
out = OUTDIR / "04_signal_traits_on_tree_order.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5g] yazildi: {out}")

# ============================================================
# 5. LAMBDA DAGILIMI — PROTEOMUN NE KADARI FILOGENETIK YAPILI
# ============================================================
fig, ax = plt.subplots(figsize=(10, 5.5))
ax.hist(res["lambda"], bins=20, range=(0, 1), color="#457B9D",
        edgecolor="white", alpha=0.85)
med = res["lambda"].median()
ax.axvline(med, color="#E63946", linestyle="--", lw=2,
           label=f"medyan λ = {med:.2f}")
ax.set_xlabel("Pagel's λ")
ax.set_ylabel("feature sayisi")
ax.set_title(f"{len(res)} continuous feature'in filogenetik sinyal dagilimi\n"
             f"LRT ile anlamli: {res['sig_lambda'].sum()}/{len(res)} feature  "
             f"→ FAZ 7'de PGLS/PIC gereksinimi")
ax.legend()
plt.tight_layout()
out = OUTDIR / "05_lambda_distribution.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5g] yazildi: {out}")

# ============================================================
# OZET + tablo
# ============================================================
res_sorted = res.sort_values("lambda", ascending=False)
res_sorted.to_csv(OUTDIR / "phylo_signal_table.tsv", sep="\t", index=False)
print(f"\n[5g] === ozet ===")
print(f"medyan λ = {med:.3f}  |  anlamli λ: {res['sig_lambda'].sum()}/{len(res)}")
print(f"En yuksek sinyalli 5 feature:")
print(res_sorted.head(5)[["feature", "lambda", "p_lambda", "K", "p_K"]].to_string(index=False))
print(f"[5g] tam tablo: {OUTDIR / 'phylo_signal_table.tsv'}")
