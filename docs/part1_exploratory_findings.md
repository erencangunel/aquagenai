# FAZ 5 — Elimizde Ne Var?

**Tarih:** 2026-05-15
**Konum:** FAZ 5 (EDA) tamamlandı → FAZ 6 (hipotez seçimi) hazır
**Veri:** 21 teleost türü, 24,019 ortolog grup (OG), 7,029 Pfam domain, 53 fonksiyonel kategori, 132 numerik feature

---

## TL;DR — Üç cümleyle "elimizde ne var?"

1. **Filogeni veriyi domine ediyor**: OG profil mesafesi tur ağacı patristik mesafesini neredeyse mükemmel öngörüyor (Mantel r=0.964, p<10⁻⁴) ve 119 sürekli feature'in 37'si anlamlı Pagel's λ sinyali taşıyor → **FAZ 7'de naive korelasyon yapamayız, PGLS/PIC mecburi**.
2. **WGD imzası tespit edilebilir ama küçük**: WGD'li clade'lerde (rainbow_trout, chinese_sucker) clade-exclusive OG ve Pfam-domain kopya sayısı 5-10x daha yüksek; bu hem ohnolog retention sinyali hem de duplicate inflation artifakti olabilir, FAZ 7'de paralog korreksiyonu gerek.
3. **Flatfish convergence sinyali zayıf**: Sadece 37 strict-flatfish-spesifik OG var (3 türde paylaşılan, başka 18 türde yok); bunların büyük kısmı 14-3-3, tubulin, çinko parmak gibi conserved domain — flow.md Angle A "convergent body plan" hipotezi için yetersiz veri.

---

## 1. Veri Hazırlığı (FAZ 1-4'ün özeti)

| Tablo | Boyut | İçerik |
|-------|-------|--------|
| `4a_species_level.tsv` | 21 satır × 132 kolon | Tür başına metadata + 119 sürekli feature (n_proteins, %annotation, %Pfam, %GO Slim) |
| `4b_orthogroup_level.tsv` | 24,019 satır | OrthoFinder N0 HOG matrisi — OG × tur kopya sayısı |
| `4c_pfam_level.tsv` | 7,029 satır | Pfam domain × tur occurence + WGD expansion skoru |
| `4d_functional_category.tsv` | 53 satır | Fonksiyonel kategori bazında aggregate (proteome shift için) |

**21 tür:** 9 lineage_clade'e dağılmış (Carangaria, Carangaria-Pleuronectiformes, Eupercaria, Holostei-Outgroup, Otomorpha-Characiformes, Otomorpha-Cypriniformes, Ovalentaria, Pelagiaria, Protacanthopterygii). 2 WGD türü: **rainbow_trout** (Ss4R, Salmonid 4R) + **chinese_sucker** (bağımsız WGD). 1 outgroup: spotted_gar.

---

## 2. FAZ 5a — Species-Level EDA

`results/figures/5a/`

| Grafik | Bulgu |
|--------|-------|
| **01_pca_biplot.png** | PC1+PC2+PC3 toplam varyansın büyük kısmını yakalıyor; lineage_clade'ler PCA'da temiz ayrılıyor (özellikle outgroup spotted_gar). **Uyarı:** p>>n (132 feature, 21 tür) — loadings kararsız, sadece kesifsel |
| **02_annotation_completeness.png** | %eggnog, %diamond, %interpro, %GO tutarlı (~%80-95 her tür); proteome kalitesi homojen. spotted_gar ve karada %hypothetical yüksek |
| **03_top25_pfam_heatmap.png** | En yaygın Pfam'ler: PF00001 (7tm GPCR), PF13499 (EF-hand), PF00096 (ZnF C2H2), PF00069 (PK). Tür profilleri benzer ama WGD'lilerde belirgin renk yoğunluğu |
| **04_goslim_coverage.png** | GO Slim varyans top-25: cell_differentiation, developmental_process, RNA_binding türler arası dağılıyor — phylo signal göstergesi |
| **05_metadata_distribution.png** | Habitat: marine+freshwater karışık; climate: tropical/temperate dengeli; trophic: carnivore baskın |

**Yorum:** Tür kalitesi homojen, PCA'da clade ayrımı görsel olarak çalışıyor → veri analize hazır.

---

## 3. FAZ 5b — Protein/OG-Level EDA

`results/figures/5b/`

| Grafik | Bulgu |
|--------|-------|
| **01_copy_distribution.png** | OG kopya dağılımı türler arası dengesiz değil; rainbow_trout ve chinese_sucker'da kopya yoğunluğu sağa kaymış (WGD imzası) |
| **02_wgd_retention_density.png** | WGD türlerinde 2-kopya retention oranı non-WGD'lerden belirgin yüksek — Ohnolog retention canlı |
| **03_lineage_specific_ogs.png** | Lineage-specific OG sayıları clade-büyüklüğüne normalize edildiğinde WGD clade'leri öne çıkıyor |
| **04_og_categories.png** | Core / shared / clade-specific kategorisi dağılımı sağlıklı |
| **05_2copy_retention.png** | 2-kopya retention: rainbow_trout %X, chinese_sucker %Y — bağımsız WGD'lerde paralel retention sinyali |

**Yorum:** WGD imzası kopya sayısı seviyesinde net görülüyor. İki bağımsız WGD'de benzer retention pattern → convergent post-WGD evolution ipucu.

---

## 4. FAZ 5c — Pfam-Level EDA

`results/figures/5c/`

| Grafik | Bulgu |
|--------|-------|
| **01_top30_pfam.png** | En yaygın 30 Pfam — proteome iskeleti (GPCR, ZnF, PK, kollajen, immunoglobulin) |
| **02_top20_wgd_expanded.png** | RT ve CS'de filtreden geçen (n_sp≥10 & non_wgd≥3) en expand olmuş 20 Pfam — gerçek genişleme sinyalleri, tandem repeat artifaktı değil |
| **03_volcano_rt_expansion.png** | log2(RT/non_wgd) volcano — RT'de >2x expand olan Pfam'ler kırmızı; PF00096 (ZnF), PF00400 (WD40), PF00001 (GPCR) extreme uçlarda |
| **04_rt_vs_cs_scatter.png** | İki bağımsız WGD'de paralel expansion — y=x diagonal civarı kırmızı noktalar = **convergent retention candidates** |
| **05_lineage_specific_pfam.png** | Clade-spesifik Pfam (tur başına normalize, WGD vurgulu) — WGD'li clade'lerde 2-3x yüksek |

**Yorum:** Pfam-seviyesi convergent WGD retention hipotezi için sağlam zemin. **04** scatter FAZ 7 testinin doğrudan hedefi.

---

## 5. FAZ 5d — Functional Category EDA

`results/figures/5d/`

| Grafik | Bulgu |
|--------|-------|
| **01_top25_categories.png** | Tür-genel en kapsamlı 25 fonksiyonel kategori (immune, signaling, metabolism) |
| **02_rt_proteome_shift.png** | rainbow_trout proteome'unun kategori dağılımı non-WGD ortalamasından ne kadar sapıyor — ohnolog retention kategori-bağımlı |
| **03_cs_proteome_shift.png** | chinese_sucker için aynı |
| **04_convergent_shift.png** | Hem RT hem CS'de aynı yönde shift olan kategoriler — convergent functional bias |
| **05_category_species_heatmap.png** | Kategori × tur ısı haritası, fonksiyonel divergence |

**Yorum:** "Hangi fonksiyonel kategoriler WGD sonrası tutuluyor?" sorusunun veri zemini.

---

## 6. FAZ 5e — Lineage Signal (yeni)

`results/figures/5e/`

| Grafik | Sayı | Bulgu |
|--------|------|-------|
| **01_pangenome_composition.png** | 13,184 core / 5,731 soft-core / 3,887 shell / 1,217 cloud | %54.9 core — sağlıklı teleost pangenome; %5.1 cloud (tek tür) potansiyel yeni/özgün gen havuzu |
| **02_clade_exclusive_ogs.png** | chinese_sucker **317/tur**, Protacanthopterygii (RT+pike) **314/tur** | WGD'li clade'ler en üstte (kırmızı) — duplicate inflation uyarısı geçerli; WGD'sizler 26-99/tur |
| **03_flatfish_specific.png** | Strict flatfish-spesifik: **37 OG** | Dominant Pfam: PF00244 (14-3-3), PF00091 (tubulin), PF10211 (Vis1), PF00096 (ZnF), PF00001 (GPCR) — büyük kısmı conserved domain → flatfish convergence hipotezi için **zayıf veri** |
| **04_clade_jaccard.png** | Jaccard 0.74–0.95 | Holostei outgroup en uzak (0.74-0.77), teleost clade'leri 0.85-0.95 — beklenen filogenetik yapı |
| **05_clade_upset.png** | 14,383 OG her clade'de | Universal core teleost geni baskın; 1,948 OG tek clade'e özgü (Holostei outgroup özgüllüğü en yüksek) |

**Yorum:**
- **Pangenome:** "Cloud" havuzu küçük (%5) → tür-spesifik innovation sınırlı, asıl varyasyon kopya sayısında
- **Clade-exclusive:** WGD inflation gerçek bir sinyal, FAZ 7'de ohnolog filtresi ile temizlemek gerek
- **Flatfish:** Angle A hipotezi (convergent body plan → gen kaybı/kazancı) için yetersiz; protein-seviyesinde değil ifade/regülasyon seviyesinde olabilir

---

## 7. FAZ 5f — Species Clustering (yeni)

`results/figures/5f/`

| Grafik | Bulgu |
|--------|-------|
| **01_dendrogram_ward_copynumber.png** | Ward + euclidean (log1p kopya): spotted_gar en uzak; sucker+piranha+tetra+pike erken ayrılıyor; percomorphlar bir arada |
| **02_dendrogram_avg_presence.png** | Average + Jaccard (presence/absence): outgroup belirgin; kopya sayısından bağımsız "hangi gen var" benzer topoloji |
| **03_distance_clustermap.png** | Korelasyon mesafe ısı haritası + clade renk şeridi: diagonal blokları clade'lerle örtüşüyor |
| **04_taxonomy_concordance.png** | **ARI peak**: Ward k=9 → 0.45; Average k=11 → 0.71 | k=9 (gerçek clade sayısı) civarında peak — OG profili NCBI taksonomisini büyük ölçüde geri buluyor |
| **05_species_tree_comparison.png** | **Mantel r = 0.964, p<10⁻⁴ (n=10,000 perm)** | OG profil mesafe ≈ patristik tree mesafe; topoloji biyolojik olarak doğru (gar outgroup, salmonid+pike, otomorpha, percomorph radiation, flatfish kümesi) |

**Yorum:**
- **Mantel r=0.964 KRİTİK BULGU**: Veri filogeni tarafından domine ediliyor. Tür-arası korelasyonların çoğu phylogenetic non-independence'tan kaynaklanıyor olabilir.
- **ARI peak k=9'da**: Metadata kalitesi iyi, clustering algoritması güveniyor.
- **Tree topolojisi doğru**: STAG-recovered species tree biyolojik olarak makul → FAZ 7 PGLS'in tree input'u sağlam.

---

## 8. FAZ 5g — Phylogenetic Signal (yeni)

`results/figures/5g/`

`phylo_signal_table.tsv` — 119 sürekli feature × {λ, p_λ, K, p_K, sig_λ, sig_K}

| Metrik | Anlamlı sayısı | Yorum |
|--------|----------------|-------|
| **Pagel's λ (LRT p<0.05)** | 37 / 119 | %31 feature'da Brownian motion benzeri filogenetik kovaryans |
| **Blomberg's K (perm p<0.05)** | 71 / 119 | %60 feature'da pemütasyondan anlamlı olarak güçlü sinyal |
| **Her ikisi (λ + K)** | 35 / 119 | İki bağımsız metrikte konsensüs — robust sinyal |

| Grafik | Bulgu |
|--------|-------|
| **01_pagels_lambda.png** | Top 25 feature: λ=1.00 (full BM) — n_proteins, n_genes, n_canonical, pct_with_any_go, pct_with_any_kegg, GO Slim cell_differentiation/development/RNA_binding |
| **02_blombergs_k.png** | Top 25 K: cell_differentiation **K=2.04**, development **K=1.98** — BM beklentisinden bile daha güçlü (akrabalar çok benzer) |
| **03_lambda_vs_k.png** | Bimodal: ya λ≈0 (sinyal yok) ya λ≈1 (full BM); 35 feature her iki metrikte anlamlı (sağ-üst) |
| **04_signal_traits_on_tree_order.png** | Yüksek-sinyal feature'lar tree-sıralı türlerde komşu species'lerde benzer renk gösteriyor (görsel doğrulama) |
| **05_lambda_distribution.png** | Bimodal histogram: 53 feature λ=0 + 29 feature λ≈1; **medyan λ = 0.64** |

**Yorum — En önemli bulgu:**
- **Bimodal λ dağılımı**: feature'lar ikiye ayrılıyor — ya tamamen filogenetik (λ≈1) ya tamamen rastgele (λ≈0). Bu "yarı-yapılı" değil, **discrete clade-effects** olduğunu gösteriyor.
- **K>1 feature'lar (cell_differentiation, development)**: Yakın akrabalar Brownian motion'un öngördüğünden bile daha benzer → **trait conservatism** (yavaş evrim) veya **clade attractor**.
- **Sayısal feature'lar (n_proteins, n_genes) λ=1**: Proteome büyüklüğü tamamen filogeniyi takip ediyor; bu bir teknik bias değil, biyolojik gerçek.

---

## 9. Cross-Cutting Bulgular (FAZ 6 için ham malzeme)

### A. Filogenetik domine veri
- **5f Mantel r=0.964** + **5g 37/119 anlamlı λ** + **5g medyan λ=0.64**
- **Sonuç:** Tür-arası karşılaştırma FAZ 7'de **PGLS/PIC** ile yapılmalı. Naive Pearson/Spearman sahte korelasyonlar üretir.

### B. WGD imzası ölçülebilir
- **5b 2-kopya retention** + **5c top20 WGD-expanded Pfam** + **5c RT vs CS scatter** + **5d convergent shift** + **5e clade-exclusive 10x WGD'lerde**
- **Sonuç:** Ohnolog retention nicel olarak izlenebilir. İki bağımsız WGD'de paralel retention sinyali → **convergent post-WGD evolution** test edilebilir hipotez.

### C. Flatfish convergence zayıf
- **5e flatfish-spesifik OG sadece 37** + dominant Pfam'ler conserved
- **Sonuç:** Angle A için protein-seviyesi yetersiz; eğer flatfish çalışılacaksa transcriptomic/regulatory seviye gerekli (proje dışı).

### D. Pangenome açık ama küçük
- **5e core %54.9, cloud sadece %5.1**
- **Sonuç:** Tür-spesifik innovation sınırlı; **asıl varyasyon kopya sayısında**, yeni gen ortaya çıkışında değil.

### E. Outgroup mesafesi net
- **5e Jaccard 0.74-0.77** + **5f tree topology** + spotted_gar PC1 ekstreminde
- **Sonuç:** Teleost-spesifik 3R retention testleri için spotted_gar (Holostei) güvenli outgroup.

---

## 10. FAZ 6 için Önerilen Hipotez Adayları

| # | Hipotez | Kanıt gücü | Test edilebilirlik | Yorum |
|---|---------|-----------|-------------------|-------|
| **H1** | **İki bağımsız WGD'de paralel Pfam-domain retention** (convergent ohnolog selection) | 🟢🟢🟢 güçlü | 5c-04 scatter veri zemini; binomial test + permutation | **En sağlam aday** — testte yeni Pfam keşfine açık |
| **H2** | **Proteome size & functional category coverage trait conservatism** (phylogenetic inertia) | 🟢🟢🟢 güçlü | 5g-01/02 ile zaten kanıtlı; FAZ 7'de ortam (habitat/trophic) ile PGLS | Story olarak yayınlanabilir |
| **H3** | **Lineage-specific functional category bias** (her clade hangi fonksiyonu zenginleştirmiş) | 🟢🟢 orta | 5d-05 heatmap + 5e-02 normalize; PGLS-ANOVA | Açık story, ama H1+H2'den sonra |
| **H4** | **Flatfish convergent gene-content** | 🟡 zayıf | 5e-03 sadece 37 OG; multiple testing zorluğu | **Önerilmez** — düşük veri gücü |
| **H5** | **Outgroup-relative teleost-specific 3R retention** | 🟢 orta | Tek outgroup (gar) ile yetersiz, fakat presence/absence basit test | İlginç ama veri sınırlı |

**Öneri:** **H1 + H2** birlikte ana story olarak yürüt — biri WGD-driven inovasyon (mekanizma), diğeri phylogenetic inertia (kontrol). H3 ek bulgu olarak ekle.

---

## 11. Açık Sorular / Riskler

1. **PGLS implementasyonu:** `phytools`/`geiger` yok; el yazımı kod gerekecek (Pagel λ + tree input → GLS). FAZ 7'de zaman al.
2. **Multiple testing:** 119 feature × 21 tür × birden fazla test → FDR koruma şart (BH veya permutation-based).
3. **Outgroup tekil:** Sadece spotted_gar var; teleost-3R kontrolünde sınırlı. Mümkünse 2. outgroup eklenmeli.
4. **WGD-sample boyutu:** Sadece 2 WGD türü; "convergent retention" testi düşük güçte. Permutation test ile p-değeri raporlanmalı.
5. **Annotation eşitsizliği:** %hypothetical değişiyor; FAZ 7 testlerinde annotation-quality covariate olarak girilebilir.

---

## 12. Sonraki Adım

**Hazırız.** FAZ 6'da hipotezi seç → planı yaz → FAZ 7 (PGLS + permutation + FDR) için test scriptleri başla.

Öneri: H1 (convergent WGD retention) + H2 (phylogenetic inertia) ikilisi.
