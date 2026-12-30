# Teleost Discovery Pipeline — Thesis Roadmap

**Konu:** 20 teleost türü, 808,643 protein üzerinde comparative proteomics → publishable discovery.
**Hedef:** Lineage-specific (örn. flatfish convergent evolution) veya başka bir keşif odaklı yayın.

---

## Pipeline Flow Diagram

```mermaid
flowchart TD
    F1[FAZ 1<br/>Per-Protein Annotation]
    F15[FAZ 1.5<br/>Protein-Gene Mapping]
    F2[FAZ 2<br/>Protein Meta Table]
    F25[FAZ 2.5<br/>Gene Meta Table]
    F3[FAZ 3<br/>Orthology / OrthoFinder]
    F4[FAZ 4<br/>Aggregation Tables]
    F5[FAZ 5<br/>Exploratory Data Analysis]
    F6{FAZ 6<br/>Hypothesis Selection}
    F7[FAZ 7<br/>Statistical Testing]
    F8[FAZ 8<br/>Machine Learning]
    F9[FAZ 9<br/>Biological Interpretation]
    F10{FAZ 10<br/>Robustness Checks}
    F11[FAZ 11<br/>Publication]

    F1 --> F15
    F15 --> F2
    F2 --> F25
    F25 --> F3
    F25 --> F4
    F3 --> F4
    F4 --> F5
    F5 --> F6
    F6 -- hipotez güçlü --> F7
    F6 -- yetersiz --> F5
    F7 --> F8
    F8 --> F9
    F9 --> F10
    F10 -- sağlam --> F11
    F10 -- zayıf --> F8
```

---

## FAZ 1 — Per-Protein Annotation

20 species × tüm isoform'lar = **808,643 protein**.

| Tool | Çıktı | Durum |
|------|-------|-------|
| eggnog-mapper | COG, GO, KEGG, Pfam, EC | done |
| InterProScan | Pfam, TMHMM, Phobius, SMART, PANTHER | done |
| HMMER/Pfam | domain hit (cross-check) | done |
| DIAMOND/SwissProt | en yakın karakterize hit | done |
| SignalP 6 | signal peptide (eukaryote) | hazır |
| DeepLoc 2.1 | 10 lokalizasyon + membrane type + sorting signal | install |
| ~~DeepTMHMM~~ | iptal — InterProScan TMHMM yeter | — |

**Bitiş kriteri:** Her species için 6 annotation klasörü dolu, hata raporu temiz.

---

## FAZ 1.5 — Protein → Gene Mapping

Sadece parse, yeni anotasyon yok. NCBI `translated_cds.faa.gz` headerlarından mapping.

**Çıktılar (per species):**
- `protein_to_gene.tsv` — protein_id ↔ gene_symbol ↔ locus_tag ↔ geneid
- `canonical_isoforms.tsv` — gene_id, canonical_protein_id (longest), n_isoforms

**Bitiş kriteri:** 20 species × 2 tablo, NaN oranı < %5.

---

## FAZ 2 — Protein Meta Table

Tüm anotasyonlar tek tabloda (per protein).

**Sütunlar:**
- Identifier: `protein_id`, `species`, `length`
- Domains: `pfam_ids`, `pfam_names`, `interpro_ids`, `panther_ids`
- Function: `go_terms`, `kegg_pathways`, `eggnog_cog`, `eggnog_description`, `ec_numbers`
- Homology: `diamond_hit`, `diamond_pident`, `diamond_evalue`
- Localization: `signal_peptide`, `signal_prob`, `n_tm_helices`, `tm_topology`
- Subcellular: `deeploc_top_loc`, `deeploc_probs_*` (10 col), `sorting_signals`, `membrane_type`
- Quality: `pfam_overlap`, `is_hypothetical`, `annotation_completeness_score`

**Çıktı:** `protein_meta_table.tsv.gz` (~808k × ~50 col)

**Bitiş kriteri:** Sütun null oranları beklenen aralıkta, sanity check geçti.

---

## FAZ 2.5 — Gene Meta Table

Protein meta'yı gene'e collapse et. Canonical isoform + isoform-union stratejisi.

**Aggregation kuralları:**
| Sütun | Strateji |
|-------|----------|
| `length` | max (longest isoform) |
| `pfam_union` | tüm isoform'ların domain union'u |
| `pfam_intersection` | her isoformda olan domain'ler |
| `go_union` | tüm GO terimlerinin birleşimi |
| `any_signal_peptide` | herhangi bir isoform SP içeriyorsa True |
| `any_tm_helix` | herhangi bir isoform TM içeriyorsa True |
| `canonical_localization` | canonical isoform'un DeepLoc tahmini |
| `eggnog_cog_majority` | majority vote |
| `is_hypothetical_all` | tüm isoform'lar hypothetical ise True |
| `n_isoforms` | gene başına isoform sayısı |
| `functional_diversity_score` | isoform'lar arası feature varyansı |

**Çıktı:** `gene_meta_table.tsv.gz` (~250-400k × ~30 col)

---

## FAZ 3 — Orthology / OrthoFinder

**Input:** Gene-level canonical FASTA (NOT full protein.faa).

```bash
OrthoFinder -d -t 48 -a 12 -M msa
```

**Çıktılar:**
- `Orthogroups.tsv` — ~25-50k orthogroup
- `Single_Copy_Orthologue_Sequences/` — phylogeny için (~5-10k OG)
- `Gene_Duplications.tsv` — duplication events
- `Species_Tree/SpeciesTree_rooted.txt` — recovered phylogeny
- `Phylogenetic_Hierarchical_Orthogroups/` — HOGs (modern OG'ler)

**Validation:** Recovered species tree NCBI taxonomy ile uyumlu mu? (kalite kontrol)

---

## FAZ 4 — Aggregation Tables

EDA/ML için 4 paralel tablo.

### 4a. Species-level (20 satır)
Genome-wide istatistikler:
- `n_genes`, `n_proteins`, `mean_isoforms_per_gene`
- `pct_signal_peptide`, `pct_tm`, lokalizasyon dağılımı (10 sütun)
- En zengin Pfam top-50 frekansları
- GO term frekansları (Slim categorization)
- `annotation_completeness` (% genes with any annotation)
- `pct_hypothetical` (annotation kalite proxy)
- Metadata: lineage, habitat, body type, diet (varsa)

### 4b. Orthogroup-level (~25-50k satır)
- `presence_matrix` (binary 20-vector per OG)
- `copy_number_matrix` (count 20-vector per OG)
- `mean_length_per_species` (varsa)
- `conserved_pfam_set`
- `lineage_count_*` (her klada için count)

### 4c. Pfam-level (~20k satır)
Domain expansion/loss patterns:
- `pfam_id`, `pfam_name`, `n_species_with_pfam`
- `total_count_genome_wide`
- `mean_per_species_*` (per lineage)
- `expansion_score` (variance / mean)

### 4d. Functional category-level (~500 satır)
GO Slim / KEGG pathway aggregation. Her kategori için per-species gene count.

---

## FAZ 5 — Exploratory Data Analysis

**Amaç:** Hipotez ÜRETMEK, test etmek değil.

### 5a. Species similarity
- PCA / UMAP (species × OG presence matrix)
- Hierarchical clustering (Ward, average linkage)
- Karşılaştırma: clustering vs species tree vs NCBI taxonomy

### 5b. Distribution profiling
- Domain count distributions per lineage
- Localization prevalence per species
- `pct_hypothetical` ile annotation kalite kontrol

### 5c. Outlier ve sinyal taraması
- Hangi OG sadece flatfish'lerde var? (set analysis)
- Hangi Pfam'lar bir lineage'de abnormal expand etmiş?
- Lineage-specific orphan genes
- Cross-lineage convergence candidates

### 5d. Phylogenetic structure
- Phylogenetic signal: Pagel's λ, Blomberg's K (her continuous feature için)
- PIC (phylogenetically independent contrasts) hazırlığı

**Bu faz iteratif** — bulgular yeni soru üretir, geri dönüş normaldir.

---

## FAZ 6 — Hypothesis Selection

EDA çıktıları ile hocayla 1-2 angle seç.

| Angle | Pros | Cons |
|-------|------|------|
| **A. Flatfish convergent evolution** (3 vs 17) | story güçlü, multi-lineage ilgisi | 3 türle convergence istatistiği zor |
| **B. Hypothetical "dark matter" karakterizasyonu** | büyük data, az çalışılmış | story building risk |
| **C. Lineage-specific OG expansions** | her zaman publish olur | "yet another expansion" risk |
| **D. Habitat (marine/freshwater) adaptation** | clear binary, large n | tonla makale var |
| **E. Aquaculture potential genes** | applied, finansal ilgi | scope dar |
| **F. Convergent amino acid changes** | klassik methodoloji | computationally heavy |

**Çıkış:** 1 primary angle + 1 secondary (yedek) yazılı kararı.

---

## FAZ 7 — Statistical Testing

### 7a. Group definition
- Test grubu (örn: 3 flatfish lineage)
- Control grubu (17 diğer)
- Phylogenetic structure'a dikkat — alt-grup yapma

### 7b. Per-feature test
- Continuous (count, length, prob): Mann-Whitney U
- Binary (presence/absence): Fisher exact
- **Phylogeny-aware:** PGLS (phylogenetic generalized least squares) zorunlu
- Categorical: Chi-square

### 7c. Multiple testing correction
- Benjamini-Hochberg FDR (q < 0.05 veya q < 0.1)
- Bonferroni: çok feature varsa overconservative

### 7d. Effect size
- Cliff's delta (non-parametric) veya Cohen's d
- Bootstrap CI (10k iterasyon)

### 7e. Convergence testing
- Sadece flatfish'te ortaya çıkan değişimler: kaç bağımsız evrimsel olay?
- Permutation test: rastgele 3 species seçimi vs. flatfish

---

## FAZ 8 — Machine Learning (Detaylı)

### 8a. Problem formulation
3 ölçek paralel:
- **Species classification** (n=20, p=binlerce): "20 species'i lineage'e ayır"
- **Gene/OG classification** (n=10k+, p=10-50): "hangi gen lineage-discriminative?"
- **Protein-level signal** (n=808k, p=50): "hangi protein patterns lineage-specific?"

### 8b. Feature engineering
- **Raw**: OG presence, copy number, Pfam counts
- **Derived**: ratio features (TM%/total), entropy (functional diversity)
- **Aggregated**: per-pathway gene count, per-localization protein count
- **Embedding** (opsiyonel): ESM2 protein embeddings (mean per gene → ~1280-dim)
- **Categorical encoding**: target encoding, one-hot, frequency
- **Scaling**: StandardScaler / RobustScaler / quantile transform

### 8c. Train/Test split strategy
**Phylogenetic non-independence kritik!**
- ❌ Random split — overfitting garantisi
- ✅ Leave-One-Species-Out (LOSO) — 20-fold
- ✅ Leave-One-Clade-Out (LOCO) — taxonomy-based
- ✅ Phylogenetic block CV — clustered species'ler aynı fold'a

### 8d. Baseline models
En az 3'ünü mutlaka koş:
- Logistic Regression (L1/L2)
- Random Forest
- Gradient Boosting (LightGBM / XGBoost)
- Linear Discriminant Analysis (LDA)
- k-Nearest Neighbors

### 8e. Sparse / regularized models (p >> n)
- Lasso (L1) — automatic feature selection
- Elastic Net — L1+L2 hybrid
- Sparse Group Lasso — gruplar: pathway, localization
- Bayesian sparse: spike-and-slab veya horseshoe prior

### 8f. Phylogenetic-aware methods
- PGLS (continuous outcome)
- Logistic PGLS (binary outcome)
- Mixed effects: species random effect + phylogenetic correlation matrix
- Stochastic mapping: lineage-specific evolution rate

### 8g. Sanity checks (KRİTİK — atlama)
- **Label shuffle test**: y'yi shuffle et, performans düşmeli; düşmüyorsa data leakage
- **Random feature test**: rastgele dağılımlı feature; model gerçeği seçebiliyor mu?
- **Phylogenetic shuffle**: aynı klada içinde shuffle — phylogenetic confound test
- **Class imbalance test**: SMOTE / class_weight karşılaştırması

### 8h. Hyperparameter tuning
- Optuna veya HyperBand
- Nested cross-validation (CV içinde CV)
- Final model: tek hiperparametre değil, ensemble

### 8i. Feature importance & interpretability
- SHAP (TreeExplainer + KernelExplainer)
- Permutation importance
- Partial dependence plots
- LIME (örnek bazlı açıklama)
- Sparse model coefficients direkt yorumlanır

### 8j. Calibration & uncertainty
- Calibration plot (Platt / isotonic)
- Bootstrap prediction intervals
- Conformal prediction (varsa kullan)

### 8k. Ensemble & stacking
- Top-3 model voting
- Stacking with meta-learner (Logistic Regression veya LightGBM)
- Bayesian model averaging

### 8l. External validation
- Holdout: pipeline'a sonradan eklenebilecek 1-2 species
- Literature validation: model'in bulduğu top genler literatürde lineage ile ilişkili mi?
- Cross-dataset: varsa farklı veritabanı (Ensembl) ile aynı sonuç çıkıyor mu?

---

## FAZ 9 — Biological Interpretation

### 9a. Top discriminative features
- Hangi OG/Pfam/GO en bilgilendirici?
- Bu feature'lar literature'da var mı?

### 9b. Functional enrichment
- GO enrichment (clusterProfiler, topGO)
- KEGG pathway enrichment
- Reactome pathway analysis
- Custom: phenotype-related gene sets (örn. flatfish için eye development, asymmetry)

### 9c. Pathway-level story
- Tek bir pathway domine mi ediyor?
- Multi-pathway integration var mı?
- Network analysis (STRING-based)

### 9d. Convergent vs phylogenetic
- Bulgular gerçekten convergent mi, shared ancestor mı?
- Ancestral state reconstruction (PAML, BayesTraits)

### 9e. Comparative genomics context
- Diğer çalışmalar ne demiş?
- Yeni gen/yeni domain bulduk mu?
- Karşıt kanıt var mı?

---

## FAZ 10 — Robustness & Sensitivity Analysis

Reviewer "data fluke" diyemesin diye:
- Annotation farklı versiyon ile aynı bulgu? (eggnog v5 vs v6)
- 1-2 species çıkar, sonuç değişiyor mu? (jackknife)
- Different ML model ailesi aynı top-N feature'ı buluyor mu?
- Phylogenetic tree alternatif (UPGMA vs ML) ile sonuç değişiyor mu?
- Annotation completeness eşitlenmediyse confound mı?
- Outlier species etkisi (Cook's distance benzeri)

---

## FAZ 11 — Publication

### Target journals (öncelik sırası)
1. **Communications Biology** / **Scientific Reports** — geniş kapsam, hızlı
2. **BMC Genomics** — open access, comparative genomics dostu
3. **Genome Biology and Evolution (GBE)** — niş, prestijli
4. **Molecular Biology and Evolution (MBE)** — zor, üst düzey

### Pre-print
- bioRxiv (paralel submission)

### Reproducibility
- Snakemake / Nextflow ile pipeline sarmala
- Singularity / Docker images
- Zenodo'ya tüm intermediate sonuçlar
- GitHub'a kod (MIT veya GPL lisans)

### Data availability
- Supplementary: protein/gene/OG meta tables
- Trained models: HuggingFace veya Zenodo
- Interactive viewer (opsiyonel): Streamlit / Shiny

---

## Zaman Tahmini

| Faz | Süre |
|-----|------|
| 1-2.5 (annotation + meta) | 1-2 hafta |
| 3 (OrthoFinder) | 2-3 gün |
| 4 (aggregation) | 3-5 gün |
| 5 (EDA) | 2 hafta (iteratif) |
| 6 (angle seç) | hocayla 1 toplantı |
| 7-8 (stats + ML) | 3-4 hafta |
| 9 (interpretation) | 2-3 hafta |
| 10 (robustness) | 1 hafta |
| 11 (yazım) | 1-2 ay |

**Toplam:** ~4-6 ay aktif çalışma.

---

## Kritik Karar Noktaları

1. **OrthoFinder bitince:** species tree NCBI taxonomy ile uyumlu mu? Değilse data quality sorunu.
2. **EDA sonunda:** En az 1 belirgin "story" var mı? Yoksa data toplama / feature engineering aşamasına geri dön.
3. **ML sonrası:** LOSO AUC vs random shuffle AUC farkı yeterli mi (>0.15)?
4. **Yorum sonrası:** Hocayla "publishable mi yoksa pivot mu" değerlendirmesi.
5. **Robustness sonrası:** En az 3 farklı yöntemde bulgular tutarlı mı?

---

## Şu Anki Konum

**FAZ 1**'in son adımları (SignalP + DeepLoc) sürüyor. Sırada hemen FAZ 1.5 (mapping) çünkü FAZ 2.5, 3, 4 buna bağımlı.
