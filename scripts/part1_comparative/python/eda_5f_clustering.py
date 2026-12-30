#!/usr/bin/env python3
"""
FAZ 5f - Species clustering vs taksonomi / species tree (EDA).

Input:  results/aggregation_tables/4b_orthogroup_level.tsv
        species_metadata.tsv
        results/orthofinder/run/output/Results_*/Species_Tree/SpeciesTree_rooted.txt  (opsiyonel)
Output: results/figures/5f/*.png

flow.md FAZ 5a karsiligi — "species similarity":
  - tur'leri OG kopya-sayisi profiline gore kumelendir
  - kumeleme NCBI taksonomisini geri buluyor mu? (Adjusted Rand Index)
  - kumeleme OrthoFinder species tree ile uyumlu mu? (patristik vs profil mesafe, Mantel)

Plot'lar:
  1. Ward dendrogram — log1p kopya-sayisi profili (euclidean)
  2. Average-linkage dendrogram — presence/absence (Jaccard)
  3. Tur x tur mesafe clustermap (clade renk seridi)
  4. Taksonomi concordance — kume sayisina gore ARI (lineage_clade & order)
  5. Species tree karsilastirmasi — patristik vs profil mesafe (Mantel testi)
"""

from __future__ import annotations
from pathlib import Path
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.cluster.hierarchy import linkage, dendrogram, fcluster
from scipy.spatial.distance import pdist, squareform
from scipy.stats import pearsonr
from sklearn.metrics import adjusted_rand_score

_ROOT  = Path(os.environ.get("WORK_ROOT", "."))
INPUT  = _ROOT / "results/aggregation_tables/4b_orthogroup_level.tsv"
META   = _ROOT / "results/tables/species_metadata.tsv"
OUTDIR = _ROOT / "results/figures/5f"
OUTDIR.mkdir(parents=True, exist_ok=True)

sns.set_style("white")
plt.rcParams.update({"font.size": 11, "figure.dpi": 100, "savefig.dpi": 200})

# ============================================================
# LOAD
# ============================================================
df = pd.read_csv(INPUT, sep="\t")
sp = pd.read_csv(META, sep="\t")
print(f"[5f] yuklendi: 4b={df.shape}")

valid_species = set(sp["species"])
species_cols = [c for c in df.columns
                if c.startswith("copies_") and c.replace("copies_", "") in valid_species]
species = [c.replace("copies_", "") for c in species_cols]
print(f"[5f] {len(species)} gercek tur")

# tur x OG kopya-sayisi matrisi
copy_mat = df[species_cols].T.astype(float)
copy_mat.index = species
log_mat = np.log1p(copy_mat)                  # kopya sayisi cok carpik → log1p
pres_mat = copy_mat.gt(0).astype(int)         # presence/absence

# Metadata (renk + ground truth)
sp_clade = dict(zip(sp["species"], sp["lineage_clade"]))
sp_order = dict(zip(sp["species"], sp["order"]))
_wgd = sp["has_4R_WGD"].astype(bool) | sp["has_independent_WGD"].astype(bool)
wgd_species = set(sp.loc[_wgd, "species"])
out_species = set(sp.loc[sp["is_outgroup"].astype(bool), "species"])

clade_labels = sorted({sp_clade[s] for s in species})
clade_pal = dict(zip(clade_labels, sns.color_palette("tab10", len(clade_labels))))
sp_color = {s: clade_pal[sp_clade[s]] for s in species}


def _style_leaf_labels(ax, axis="y"):
    """Dendrogram yapragi etiketlerini clade rengine boya, WGD'yi yildizla."""
    ticklabels = ax.get_yticklabels() if axis == "y" else ax.get_xticklabels()
    for lbl in ticklabels:
        name = lbl.get_text()
        if name in sp_color:
            lbl.set_color(sp_color[name])
        if name in wgd_species:
            lbl.set_text(name + "  ★")
        elif name in out_species:
            lbl.set_text(name + "  ☆")
        lbl.set_fontsize(9)


def _clade_legend(ax):
    handles = [plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=c,
                          markersize=9, label=l) for l, c in clade_pal.items()]
    handles += [plt.Line2D([0], [0], marker="*", color="gray", linestyle="",
                           markersize=12, label="WGD turu")]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1),
              fontsize=8, frameon=True)

# ============================================================
# 1. WARD DENDROGRAM — kopya-sayisi profili
# ============================================================
d_euc = pdist(log_mat.values, metric="euclidean")
Z_ward = linkage(d_euc, method="ward")

fig, ax = plt.subplots(figsize=(10, 8))
dendrogram(Z_ward, labels=species, orientation="left", ax=ax,
           color_threshold=0, above_threshold_color="#264653")
_style_leaf_labels(ax, "y")
ax.set_xlabel("Ward mesafe (log1p kopya-sayisi profili, euclidean)")
ax.set_title("Tur kumelemesi — OG kopya-sayisi profili (Ward linkage)\n"
             "yaprak rengi = NCBI lineage_clade")
_clade_legend(ax)
plt.tight_layout()
out = OUTDIR / "01_dendrogram_ward_copynumber.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5f] yazildi: {out}")

# ============================================================
# 2. AVERAGE-LINKAGE DENDROGRAM — presence/absence (Jaccard)
# ============================================================
d_jac = pdist(pres_mat.values, metric="jaccard")
Z_avg = linkage(d_jac, method="average")

fig, ax = plt.subplots(figsize=(10, 8))
dendrogram(Z_avg, labels=species, orientation="left", ax=ax,
           color_threshold=0, above_threshold_color="#264653")
_style_leaf_labels(ax, "y")
ax.set_xlabel("Average linkage mesafe (Jaccard, OG presence/absence)")
ax.set_title("Tur kumelemesi — OG varlik/yokluk profili (average linkage)\n"
             "kopya sayisindan bagimsiz: 'hangi gen ailesi var' sorusu")
_clade_legend(ax)
plt.tight_layout()
out = OUTDIR / "02_dendrogram_avg_presence.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5f] yazildi: {out}")

# ============================================================
# 3. TUR x TUR MESAFE CLUSTERMAP
# ============================================================
# Korelasyon mesafesi: profil sekli onemli, mutlak buyukluk degil.
d_corr = squareform(pdist(log_mat.values, metric="correlation"))
dist_df = pd.DataFrame(d_corr, index=species, columns=species)
row_colors = pd.Series(sp_color, name="clade").reindex(species)

cg = sns.clustermap(dist_df, cmap="rocket_r", figsize=(11, 11),
                    row_colors=row_colors, col_colors=row_colors,
                    row_linkage=linkage(pdist(log_mat.values, metric="correlation"),
                                        method="average"),
                    col_linkage=linkage(pdist(log_mat.values, metric="correlation"),
                                        method="average"),
                    cbar_kws={"label": "korelasyon mesafe"},
                    annot=True, fmt=".2f", annot_kws={"size": 7})
cg.fig.suptitle("Tur x tur OG-profil mesafe matrisi (korelasyon mesafe)\n"
                "renk seridi = lineage_clade", y=1.02)
out = OUTDIR / "03_distance_clustermap.png"
cg.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5f] yazildi: {out}")

# ============================================================
# 4. TAKSONOMI CONCORDANCE — ARI
# ============================================================
# Dendrogrami k kumeye kes, NCBI taksonomisi ile Adjusted Rand Index.
# ARI=1 mukemmel uyum, ARI~0 rastgele.
true_clade = [sp_clade[s] for s in species]
true_order = [sp_order[s] for s in species]
ks = list(range(2, min(13, len(species))))

ari_rows = []
for name, Z in [("Ward / kopya-sayisi", Z_ward),
                ("Average / presence", Z_avg)]:
    for k in ks:
        cl = fcluster(Z, t=k, criterion="maxclust")
        ari_rows.append({"linkage": name, "k": k,
                         "ARI_clade": adjusted_rand_score(true_clade, cl),
                         "ARI_order": adjusted_rand_score(true_order, cl)})
ari = pd.DataFrame(ari_rows)
n_clade = len(set(true_clade))

fig, axes = plt.subplots(1, 2, figsize=(14, 5), sharey=True)
for ax, gt, gt_name in zip(axes, ["ARI_clade", "ARI_order"],
                           ["lineage_clade", "NCBI order"]):
    for name, sub in ari.groupby("linkage"):
        ax.plot(sub["k"], sub[gt], marker="o", label=name)
    ax.axvline(n_clade, color="gray", linestyle="--", alpha=0.7,
               label=f"gercek clade sayisi ({n_clade})")
    ax.set_xlabel("kume sayisi (k)")
    ax.set_title(f"Concordance — {gt_name}")
    ax.grid(alpha=0.2)
    ax.legend(fontsize=8)
axes[0].set_ylabel("Adjusted Rand Index")
plt.suptitle("OG-profil kumelemesi NCBI taksonomisini geri buluyor mu?", y=1.03)
plt.tight_layout()
out = OUTDIR / "04_taxonomy_concordance.png"
plt.savefig(out, bbox_inches="tight"); plt.close()
print(f"[5f] yazildi: {out}")

# ============================================================
# 5. SPECIES TREE KARSILASTIRMASI (opsiyonel — tree varsa)
# ============================================================
tree_glob = list((_ROOT / "results/orthofinder/run/output").glob(
    "Results_*/Species_Tree/SpeciesTree_rooted.txt"))

if tree_glob:
    from Bio import Phylo
    tree_path = tree_glob[0]
    tree = Phylo.read(str(tree_path), "newick")
    leaf_names = [t.name for t in tree.get_terminals()]
    shared = [s for s in species if s in leaf_names]
    print(f"[5f] species tree bulundu: {tree_path}  | ortak tur: {len(shared)}/{len(species)}")

    # Patristik (tree uzerinde) mesafe matrisi
    patr = pd.DataFrame(index=shared, columns=shared, dtype=float)
    for i, a in enumerate(shared):
        for b in shared[i:]:
            d = tree.distance(a, b)
            patr.loc[a, b] = patr.loc[b, a] = d

    # Profil mesafesi (ayni tur alt-kumesi, korelasyon mesafe)
    prof = pd.DataFrame(squareform(pdist(log_mat.loc[shared].values,
                                         metric="correlation")),
                        index=shared, columns=shared)

    iu = np.triu_indices(len(shared), k=1)
    x = patr.values[iu].astype(float)
    y = prof.values[iu].astype(float)
    r_obs, _ = pearsonr(x, y)

    # Mantel permutasyon testi — satir/sutun birlikte permute
    rng = np.random.default_rng(42)
    n_perm = 10000
    perm_r = np.empty(n_perm)
    for i in range(n_perm):
        p = rng.permutation(len(shared))
        yp = prof.values[np.ix_(p, p)][iu].astype(float)
        perm_r[i] = pearsonr(x, yp)[0]
    p_mantel = float((np.abs(perm_r) >= abs(r_obs)).mean())

    fig, axes = plt.subplots(1, 2, figsize=(15, 6.5),
                             gridspec_kw={"width_ratios": [1.1, 1]})
    # Sol: OrthoFinder species tree
    Phylo.draw(tree, axes=axes[0], do_show=False,
               label_func=lambda c: c.name if c.is_terminal() else "")
    axes[0].set_title(f"OrthoFinder species tree (STAG)\n{tree_path.name}")

    # Sag: patristik vs profil mesafe
    axes[1].scatter(x, y, alpha=0.4, s=20, color="#1D3557")
    axes[1].set_xlabel("patristik mesafe (species tree uzerinde)")
    axes[1].set_ylabel("OG-profil mesafe (korelasyon)")
    axes[1].set_title(f"Tree mesafesi profil mesafesini ongoruyor mu?\n"
                      f"Mantel r = {r_obs:.3f}   permutasyon p = {p_mantel:.4f}  "
                      f"(n_perm={n_perm:,})")
    axes[1].grid(alpha=0.2)
    plt.suptitle("Kumeleme vs filogeni — OG profili tur agacini yansitiyor mu?", y=1.03)
    plt.tight_layout()
    out = OUTDIR / "05_species_tree_comparison.png"
    plt.savefig(out, bbox_inches="tight"); plt.close()
    print(f"[5f] yazildi: {out}  | Mantel r={r_obs:.3f} p={p_mantel:.4f}")
else:
    print("[5f] ATLA: species tree bulunamadi "
          "(results/orthofinder/run/output/Results_*/Species_Tree/SpeciesTree_rooted.txt)")
    fig, ax = plt.subplots(figsize=(9, 3))
    ax.text(0.5, 0.5, "Species tree bulunamadi — FAZ 5 OrthoFinder ciktisi gerekli.\n"
            "results/orthofinder/run/output/Results_*/Species_Tree/SpeciesTree_rooted.txt",
            ha="center", va="center", fontsize=10)
    ax.axis("off")
    plt.savefig(OUTDIR / "05_species_tree_comparison.png", bbox_inches="tight")
    plt.close()

# ============================================================
# OZET
# ============================================================
print(f"\n[5f] === ozet ===")
best = ari.loc[ari["ARI_clade"].idxmax()]
print(f"En iyi clade-concordance: {best['linkage']} @ k={int(best['k'])}  "
      f"ARI={best['ARI_clade']:.3f}")
print(f"k={n_clade} (gercek clade sayisi) ARI degerleri:")
print(ari[ari["k"] == n_clade][["linkage", "ARI_clade", "ARI_order"]].to_string(index=False))
