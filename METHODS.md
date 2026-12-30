# Methods

Every number here comes from `docs/PROJECT_FINAL_REPORT.md` or from a results file in `results/`.
Where the stored files disagree with the report, the disagreement is recorded in README §
"Known issues" rather than resolved here.

## 1. Overview

Two parts, run on MareNostrum 5 between April and December 2026.

**Part 1** builds a single consistent annotation layer over 25 ray-finned fish proteomes and uses
it for comparative analysis: six annotation tools, protein- and gene-level meta tables, orthology,
four aggregation layers, exploratory analysis, one hypothesis test.

**Part 2** trains function predictors on that layer: a frozen ESM-2 650M embedding with a
two-headed classifier (Phase 1), and a contrastive alignment against GO term text with three
controls (Phase 2).

## 2. Data

25 NCBI RefSeq assemblies: 24 teleosts and *Lepisosteus oculatus* (spotted gar, Holostei) as
outgroup. 1,138,516 proteins across all isoforms for the 24 teleosts; 691,801 canonical proteins
(one per gene) for those species; 710,585 canonical proteins including the outgroup.

Two independent whole-genome duplications are represented: *Oncorhynchus mykiss* (salmonid Ss4R)
and *Myxocyprinus asiaticus* (Catostomid). Three flatfish species allow a convergence test. Nine
lineage clades are represented. Habitat, climate zone and trophic guild were curated per species
(`results/species_overview.tsv`).

| Species | Accession | Assembly |
|---|---|---|
| atlantic_bluefin_tuna | GCF_963924715.1 | fThuThy2.1 |
| southern_bluefin_tuna | GCF_910596095.1 | fThuMac1.1 |
| yellowfin_tuna | GCF_914725855.1 | fThuAlb1.1 |
| banded_archerfish | GCF_017976425.1 | fToxJac2.pri |
| barramundi_perch | GCF_001640805.2 | TLL_Latcal_v3 |
| blue_tilapia | GCF_013358895.1 | ZZ_aureus |
| boesemans_rainbowfish | GCF_017639745.1 | fMelBoe1.pri |
| brown_marbled_grouper | GCF_011397635.1 | E.fuscoguttatus.final_Chr_v1 |
| giant_grouper | GCF_041903045.1 | ASM4190304v1 |
| yellowfin_seabream | GCF_904848185.1 | fAcaLat1.1 |
| copperband_butterflyfish | GCF_017976325.1 | fCheRos1.pri |
| cuckoo_wrasse | GCF_963584025.1 | fLabMix1.1 |
| common_dab | GCF_963576545.1 | fLimLim1.1 |
| european_flounder | GCF_949316205.1 | fPlaFle2.1 |
| pacific_halibut | GCF_022539355.2 | HSTE1.2 |
| mexican_tetra | GCF_023375975.1 | AstMex3_surface |
| red_bellied_piranha | GCF_015220715.1 | fPygNat1.pri |
| chinese_sucker | GCF_019703515.2 | UBuf_Myxa_2 |
| northern_pike | GCF_011004845.1 | fEsoLuc1.pri |
| rainbow_trout | GCF_013265735.2 | USDA_OmykA_1.1 |
| goldfish | GCF_003368295.1 | not recorded in the surviving files |
| crucian_carp | GCF_963082965.1 | not recorded |
| atlantic_salmon | GCF_965601325.1 | not recorded |
| barbus_barbus | GCF_936440315.1 | not recorded |
| spotted_gar (outgroup) | GCF_000242695.1 | not recorded |

The first twenty carry accession, assembly name and species name inside
`install_genomes_full.sh`. The five added later were recovered from job logs; their assembly
names are in no surviving file.

## 3. Tool and database versions

| Component | Version | Pinned where |
|---|---|---|
| eggNOG-mapper | 2.1.12 | cluster module; `environment/part1-annotation-and-comparative.yml` |
| eggNOG database | 5.0, as provided by the cluster module | `config.example.yaml: databases.eggnog_data` |
| InterProScan | 5.68-100.0, PANTHER data 18.0 | `install_databases_full.sh` (`AQUAGENAI_IPR_VERSION`) |
| HMMER | 3.4 | `part1-annotation-and-comparative.yml` |
| DIAMOND | 2.1.9 | `part1-annotation-and-comparative.yml` |
| SignalP | 6.0, `--organism eukarya --mode fast` | vendor install |
| DeepLoc | 2.1 | vendor install |
| OrthoFinder | 2.5.5 | `environment/part1-annotation-and-comparative.yml` |
| BUSCO | 5.7.1, lineage `actinopterygii_odb12` | `part1-annotation-and-comparative.yml`, `config.sh` |
| seqkit | 2.8.2 | `part1-annotation-and-comparative.yml` |
| Python (Part 1) | 3.11 | both conda environment files |
| PyTorch | 2.3.1 (CPU) in `aquagenai-ml`; unpinned in the Part 2 venv | YAML / `requirements.txt` |
| fair-esm | 2.0.0 | both |
| ESM-2 | `esm2_t33_650M_UR50D`, layer 33 | `phase1_esm2/config.yaml` |
| sentence-transformers text encoder | `all-MiniLM-L6-v2`, revision `1110a243fdf4706b3f48f1d95db1a4f5529b4d41`, Apache-2.0 | `phase2_contrastive/config.yaml` |
| Pfam-A, SwissProt, GO, pfam2go, gene2go, GOA | whatever `current_release` held in July 2026 | **not pinned** — see README Known issues 9 and 10 |

The annotation runs are dated 11 July 2026 (eggNOG output header; InterProScan TSV date column),
which is the effective release date of every unpinned database above.

## 4. Part 1, stage by stage

### 4.0 Input preparation
`faz0_decompress.sh` gunzips each proteome, strips terminal stop characters and converts
selenocysteine `U` to `X`. One cleaned `protein.faa` per species feeds every later step.
`faz0_seqkit_stats.sh` records length statistics; `faz0_busco.sh` was written but produced no
output (README Known issues 6).

### 4.1 Annotation
Proteomes are split into 500-sequence chunks (`CHUNK_SIZE=500`) and a manifest maps
`(species, chunk)` to one SLURM array task, so every heavy tool consumes the same manifest.

- **eggNOG-mapper 2.1.12** — COG, GO, KEGG, Pfam, EC.
- **InterProScan 5.68-100.0** — Pfam, SMART, PANTHER, SUPERFAMILY, Gene3D, CDD, PRINTS,
  ProSiteProfiles, with `--goterms` and `--disable-precalc` (no internet on compute nodes).
- **HMMER 3.4** against Pfam-A — an independent domain cross-check of the first two.
- **DIAMOND 2.1.9** blastp against SwissProt — nearest characterised homolog, best hit.
- **SignalP 6.0**, eukaryote mode — signal peptide.
- **DeepLoc 2.1** — ten subcellular classes, multi-label.

Coverage over 1,138,516 proteins: InterPro 1,104,893 (97.0 %), DIAMOND 1,065,224 (93.6 %), eggNOG
1,057,693 (92.9 %), all three 1,006,189 (88.4 %), none 13,699 (1.2 %).

Protein-to-gene mapping is parsed from NCBI `translated_cds` headers rather than inferred
(`faz1_5_protein_gene_map.sh`); the canonical protein of a gene is its **longest isoform**.

### 4.2 Meta tables
All tool outputs collapse to one row per protein (~1.14 M × ~50 columns) in six successive
versions, one per merge step (gene IDs → eggNOG → InterPro GO → DIAMOND GO → SignalP). The
gene-level view keeps both a union across isoforms (GO, Pfam) and canonical-isoform values
(localisation), so downstream steps can choose.

Label construction for the supervised model uses two routes: NCBI `gene2go` restricted to
experimental and curated evidence codes (IEA excluded), and, where no GeneID is available,
transfer from the DIAMOND best hit through GOA.

### 4.3 Orthology
OrthoFinder 2.5.5 on the 25 canonical proteomes (one protein per gene — feeding all isoforms
inflates orthogroups and corrupts every copy-number analysis downstream). Spotted gar roots the
tree as the nearest living non-teleost relative, so teleost-specific 3R paralogs can be told
apart.

Result: 702,020 of 710,585 genes assigned (98.8 %), 25,261 orthogroups, 13,000 containing all 25
species, 262 strictly single-copy, 1,282 species-specific (5,068 genes), median orthogroup size
29. The hierarchical level used downstream is **N0**: 25,888 HOGs covering 701,792 proteins.

### 4.4 Aggregation
Four tables: species (24 rows × 132 features), orthogroup (25,888), Pfam domain (7,066) and
GO-slim functional category (53). The category table carries per-species counts, a WGD expansion
score, a proteome-shift measure and the clade distribution.

### 4.5 Exploratory analysis
- **5f — clustering.** Ward and average-linkage dendrograms on orthogroup profiles; agreement
  with NCBI taxonomy measured by ARI (0.71 at k = 11, average linkage); Mantel test against
  patristic distance on the species tree, r = 0.964, p < 10⁻⁴ with 10,000 permutations.
- **5g — phylogenetic signal.** Pagel's λ (likelihood-ratio test) and Blomberg's K (permutation
  test) for 119 continuous features: 37 significant λ, 71 significant K, 35 under both; median
  λ = 0.64, bimodal. Cell differentiation K = 2.04 and developmental process K = 1.98 exceed the
  Brownian expectation.
- **5e — lineage signal.** Pangenome partition 13,184 core / 5,731 soft-core / 3,887 shell /
  1,217 cloud (54.9 % core, 5.1 % cloud); clade-exclusive orthogroups per species 317 for chinese
  sucker and 314 for Protacanthopterygii against 26–99 for non-WGD clades; 37 strictly
  flatfish-specific orthogroups, dominated by conserved domains (14-3-3, tubulin, zinc finger).
- **5a–5d** cover species-level PCA and coverage, orthogroup copy distribution and WGD retention,
  Pfam expansion (including the rainbow trout vs chinese sucker scatter that motivated H1), and
  functional-category proteome shift.

These numbers come from the 21-species run that was current at the time; the dataset later grew
to 25 species (README Known issues 12).

### 4.6 Hypothesis selection
Five candidates were ranked by evidence strength and testability. Selected: **H1**, parallel Pfam
domain retention in two independent WGDs, with **H2**, phylogenetic inertia in proteome size and
category coverage, as the control narrative. Flatfish convergence was dropped for insufficient
power; an outgroup-relative 3R test was deferred because one outgroup is too thin.

### 4.7 Hypothesis test (H1) — the decisions that matter
1. **Group definition** (`stat_7a_groups.py`): WGD = rainbow trout and chinese sucker; non-WGD =
   the remaining teleosts; spotted gar is the outgroup and is excluded from both.
2. **Expansion classification** (`stat_7b_expansion.py`): a Pfam domain counts as expanded in a
   WGD species when its copy number exceeds the non-WGD mean by a factor of 1.5, 2.0 or 3.0. Raw
   counts at 1.5×: 4,417 (rainbow trout), 4,244 (chinese sucker), 3,192 shared.
3. **Coverage filter and inflation correction** (`stat_7c_correction.py`): domains must be present
   in enough species to be testable, and a duplicate-inflation correction removes expansion that
   follows from whole-genome duplicate retention alone. After both: 548, 388, **132 shared**.
4. **Null model, random** (`stat_7d_permutation.py`): 10,000 permutations drawing two non-WGD
   species at random. Observed 132 against null mean 27.0, **p = 0.019**.
5. **Null model, phylogeny-matched** (`stat_7e_phylo_null.py`): 10,000 permutations restricted to
   non-WGD pairs as phylogenetically distant as rainbow trout and chinese sucker. Observed 132
   against null mean 36.9, **p = 0.051**. At 2.0×: observed 16, random null 4.3 (p = 0.051),
   matched null 6.9 (p = 0.126).

The conclusion recorded in the report is that H1 is **not supported** once phylogenetic structure
is preserved in the null, and that with two WGD species the test is underpowered — "not
demonstrable with this sample", not "no effect".

A parallel HOG-level convergence test (`hog_convergence.py`, `hog_fair.py`) and a gene-level Pfam
test (`pfam_genelevel.py`) are included; their outputs are in `results/`.

### 4.8 Dark proteome
A protein is **dark** when no tool contributes information. Permissive criterion: 9,283 canonical
proteins (1.34 %); strict: 7,852 (1.14 %). Four tiers: rescuable (A) 2,666, dark clade (B2) 2,237,
lineage-restricted (B) 682, unassigned (C) 2,267. Dark proteins are shorter than average
(median 285 aa against 446 aa). Tier B2 forms 415 orthologous families, 386 of them entirely
dark, 31 present in ten or more species, 4 in twenty or more.

## 5. Part 2, Phase 1 — ESM-2 + two-headed MLP

**Embedding.** `esm2_t33_650M_UR50D`, frozen, representation layer 33, mean-pooled over residues,
1280 dimensions. Sequences longer than the context are embedded in windows of 1022 with stride
511; a sanity check compares five windowed proteins against their unwindowed embedding and
requires cosine ≥ 0.999. Batching by 16,000 tokens. One SLURM task per species, 04:00:00
requested per task.

**Label spaces.** GO-slim terms with at least 200 positives **in the training split** (117 terms);
the 1000 most frequent Pfam families; the three GO roots excluded. Proteins without labels in a
space are masked for that head (509,621 masked rows for GO, 637,088 for Pfam).

**Split — exact definition.** Two successive `GroupShuffleSplit` steps on the N0 HOG identifier
with seed 42: first a 0.8/0.2 train–holdout split, then the holdout halved into validation and
test. Groups are split, not proteins, so no orthologous family straddles a partition.

| Partition | Proteins | HOGs |
|---|---|---|
| train | 482,489 | 20,968 |
| validation | 59,161 | 2,621 |
| test | 61,663 | 2,621 |

The split covers the 603,313 consensus proteins. 40,320 proteins in the partial set share a HOG
with the training set and are therefore reported separately.

**Model and optimisation.** 1280 → 512 → 256 with dropout 0.3, then two heads. Adam, lr 1e-3,
weight decay 1e-4, batch size 1024, at most 40 epochs, ReduceLROnPlateau (patience 2, factor 0.5),
early stopping on validation GO micro-AUPRC (patience 4, min delta 1e-4). Seed 42, single run.

**Baselines.** Frequency prior; frozen k-NN with k = 10 over a 200,000-protein training sample;
an MLP on amino-acid composition instead of ESM-2 features.

**Threshold rule.** Per term, on the validation split only: the smallest probability threshold at
which validation precision ≥ 0.80 **and** true positives ≥ 20. Terms with no such threshold are
disabled. Consequence, which must travel with any use of the calls: 73 of 117 GO terms are
enabled, 13 of them below probability 0.05; 534 of 1000 Pfam families, 246 below 0.05, minimum
0.0009. A call is therefore not a high-probability prediction, and the 0.80 precision is a
property of the validation split, not a guarantee for dark or out-of-distribution proteins.

**Test results.** GO: micro-AUPRC 0.7746, macro-AUPRC 0.4729, precision 0.7664, recall 0.7262,
coverage 0.7441, Fmax 0.7835. Pfam: micro-AUPRC 0.8563, macro-AUPRC 0.8181. By namespace:
MF 0.9136, BP 0.6114, CC 0.4996.

## 6. Part 2, Phase 2 — contrastive alignment and controls

**Architecture.** Protein branch 1280 → 512 → 256, dropout 0.2. Text branch: frozen
`all-MiniLM-L6-v2` (384-d) embedding of GO term text, projected into the same 256-d space. Score
= cosine similarity with a learnable scale and bias.

**Loss.** BCE plus a multi-positive contrastive term, temperature 0.10, contrastive weight λ.

**Variants and controls.** `P2_semantic_CL` (primary); `P2_semantic_BCE` (λ = 0);
`P2_random_CL` (GO text embeddings replaced by random vectors); `P2_shuffled_CL` (labels
shuffled). The last two are the controls that decide whether the GO *text* contributes anything.

**Seeds.** 42 for all four variants; 43 and 44 additionally for `semantic_CL`, `semantic_BCE` and
`random_CL`. `P2_shuffled_CL` has seed 42 only.

**Model selection.** λ chosen on validation from {0.05, 0.1, 0.25} → 0.1. Selection metric
`val_go_micro_auprc`, tie-break `val_go_macro_auprc` within 1e-4, macro computed on terms with at
least 10 validation positives. The choice is frozen in `results/locked_selection.json`, which
records `test_was_read: false`, the SHA-256 of the chosen checkpoint and of the thresholds of all
four variants. Thresholds are recalibrated on validation with the same rule as Phase 1.

**Test results, three seeds (mean ± SD).**

| Model | micro-AUPRC | macro-AUPRC | Precision | Recall | Coverage | Fmax |
|---|---|---|---|---|---|---|
| Phase 1 MLP (1 seed) | 0.7746 | 0.4729 | 0.7664 | 0.7262 | 0.7441 | 0.7835 |
| P2_semantic_CL | 0.7644 ± 0.0022 | 0.4666 ± 0.0043 | 0.7602 ± 0.0015 | 0.7337 ± 0.0047 | 0.7640 ± 0.0040 | 0.7821 ± 0.0044 |
| P2_semantic_BCE | 0.7669 ± 0.0004 | 0.4721 ± 0.0015 | 0.7756 ± 0.0033 | 0.7185 ± 0.0035 | 0.7276 ± 0.0051 | 0.7779 ± 0.0035 |
| P2_random_CL (control) | 0.7653 ± 0.0024 | 0.4715 ± 0.0036 | 0.7630 ± 0.0040 | 0.7343 ± 0.0015 | 0.7575 ± 0.0057 | 0.7819 ± 0.0016 |
| P2_shuffled_CL (control, 1 seed) | 0.7658 | 0.4674 | 0.7575 | 0.7301 | 0.7596 | 0.7799 |

**Uncertainty.** Bootstrap over the test set for the Phase 2 − Phase 1 difference: micro −0.0076
(95 % CI −0.0137 to −0.0012), macro −0.0052 (−0.0203, 0.0029), precision −0.0048 (−0.0205,
0.0127), recall +0.0074 (−0.0006, 0.0176), coverage +0.0196 (0.0015, 0.0353). The run completed
178 of 1,000 requested resamples (README Known issues 1).

**Coverage, excluding the outgroup (691,801 proteins).**

| Set | n | Phase 1 | Phase 2 | union |
|---|---|---|---|---|
| all | 691,801 | 87.5 % | 88.9 % | 91.1 % |
| consensus | 603,313 | 88.2 % | 89.6 % | 91.4 % |
| partial | 79,205 | 84.9 % | 86.3 % | 90.0 % |
| unannotated | 9,283 | 68.6 % | 66.5 % | 81.6 % |
| strict dark | 7,852 | 65.2 % | 63.6 % | 79.7 % |

Classical tools combined with Phase 1 reach 99.6 %.

**Dark candidate filtering.** In the strict dark set Phase 2 calls 1,136 proteins Phase 1 does not,
and misses 1,263 Phase 1 does call (net −127). Of the Phase 2-only calls, 99.5 % involve a term
that was already enabled for Phase 1, so most arise from a term falling just below the Phase 1
threshold rather than from new information; 17 % involve an informative term. Four criteria
together — informative term, score ≥ 0.5, agreement from an independent model, family support —
leave 75 candidates (15 tier A, 60 tier B; 32 HOG–term groups, 23 species), all labelled
`unverified_prediction`.

**Family consistency.** Mean pairwise Jaccard of called term sets within B2 dark families,
computed on non-empty pairs only: Phase 1 0.338, Phase 2 0.317, against permutation nulls of
0.044 and 0.055. Family members share an embedding space and the same teacher labels, so this
measures internal coherence, not correctness.

**No independent experimental evidence was used.** `external_evidence_manifest.json` records
`used_as_independent_evidence: false`; DIAMOND/SwissProt hits generated the teacher labels and
cannot serve as an independent benchmark.

## 7. Portability and the scrub applied to this repository

The code ran against one cluster's paths, project codes and queue names. Each was replaced with a
configuration key or an environment variable before publication; `config.example.yaml` holds all
of them. Replacements applied, with the number of occurrences found:

| What was replaced | Occurrences | Replacement |
|---|---|---|
| Absolute project root `/<cluster>/projects/<code>/aquagenai` and its `_data` sibling | ~95 | `${AQUAGENAI_WORK_ROOT}`, `${AQUAGENAI_DATA_ROOT}` |
| SLURM account directives (two different project codes) | 62 | `--account=YOUR_SLURM_ACCOUNT`, key `slurm.account` |
| CPU and GPU partition names | ~60 | `YOUR_CPU_PARTITION`, `YOUR_GPU_PARTITION` |
| QoS names, standard and debug, CPU and GPU | ~60 | `YOUR_CPU_QOS`, `YOUR_CPU_QOS_DEBUG`, `YOUR_GPU_QOS`, `YOUR_GPU_QOS_DEBUG` |
| Conda environment prefixes under the project root | ~30 | `${BIO_ENV}`, `${ML_ENV}`, `${GPU_ENV}` |
| Shared eggNOG database path under the cluster's software tree | 1 | `${EGGNOG_DATA_DIR}`, key `databases.eggnog_data` |
| Cluster conda profile path | 4 | `${CONDA_PROFILE}`, key `software.conda_profile` |
| Scratch root | 2 | `${SCRATCH_ROOT}`, key `paths.scratch` |
| A login name inside a scratch path, and `squeue -u <login>` in two helper scripts | 4 | `/scratch/$USER`, `squeue -u "$USER"` |
| Part 2 absolute roots in `phase2_contrastive/config.yaml` (`phase1_root`, `extra_pythonpath`) | 3 | `${PHASE1_ROOT}`, `${PHASE2_ROOT}`, relative paths |
| Site-specific queue names appearing in comments | 5 | neutral wording |
| One script writing to a personal desktop path | 1 file | removed from the repository (it drew slide art) |

Searched for and **not found**: email addresses, API keys, tokens or other credentials (the only
`token` matches are the `tokenizers` package and ESM-2 tokeniser variables), and personal names
in any script or configuration file. Author information is stated openly in `CITATION.cff`.

Also excluded: everything belonging to the unrelated projects that share the same cluster
allocations. No script in this repository references them and no file from them is included.

After the replacements, a grep over the whole tree for the original cluster paths, project codes,
login names and queue names returns nothing. Re-run it before every public push:

```bash
grep -rnE '/gpfs/|--account=[a-z]{3,}[0-9]|_ehpc|_debug|[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}' . \
  | grep -v YOUR_ | grep -v '@torch'
```
