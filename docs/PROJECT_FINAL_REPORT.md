# AQUAGENAI — Final Project Report

**Project:** A Scalable Deep Learning Framework for High-Throughput Functional Annotation of Teleost Fish Genomes (AQUAGENAI)\
**System:** MareNostrum 5 (GPP and ACC partitions)\
**Period:** April 2026 – December 2026\
**Report date:** 29 December 2026

---

## 1. Summary

This project brought the protein sets of 25 ray-finned fish genomes — 24 teleosts plus the spotted gar
*Lepisosteus oculatus* as a Holostei outgroup — into a single, internally consistent functional annotation
framework, and then built a protein language model (ESM-2) based function prediction engine on top of that
framework. The work ran in two parts:

- **Part 1 — comparative annotation infrastructure.** Six annotation tools were run over 1,138,516 proteins;
  unified meta tables were produced at protein and gene level; orthology was inferred across all 25 species
  (25,261 orthogroups); four aggregation layers and a full exploratory analysis were completed; and the
  hypothesis selected from that analysis was tested with phylogeny-aware statistics.
- **Part 2 — deep learning based annotation.** All 710,585 canonical proteins were embedded with ESM-2 650M.
  A supervised model predicting GO-slim terms and Pfam families (Phase 1) and a contrastive alignment
  experiment against GO text representations (Phase 2) were trained, evaluated against their controls, and
  applied to the proteins that classical homology tools leave empty.

**The three stated objectives were met:** (i) scalable, automated functional annotation — delivered, as one
table covering 25 species; (ii) deep-learning prediction of gene function and protein domains — delivered,
with test micro-AUPRC of 0.775 for GO and 0.856 for Pfam; (iii) cross-species comparative annotation maps —
delivered, as orthogroup-, Pfam- and functional-category-level aggregation tables together with a dark
proteome catalogue.

**Two results came out negative, and are reported as negative.** The hypothesis of parallel domain retention
in two independent whole-genome duplications (WGD) fell below the significance threshold once the permutation
null preserved phylogenetic structure. In Phase 2, the contribution of the semantic GO text embedding did not
separate from random and shuffled controls. Both were isolated by controls that were built into the design
from the start; without those controls, either could have been reported as a positive finding.

---

## 2. Objectives and scope

Teleosts are the largest group of vertebrates, but their functional annotation has been produced
species by species, with different tools, different versions and different coverage. That inconsistency is a
direct obstacle to cross-species comparison: a difference between two species may reflect biology, or it may
reflect that one genome was annotated with a newer database than the other. The project set out to close this
gap in two steps — first re-annotate every species with the same tools at the same versions, then, on that
homogeneous basis, use sequence-based deep learning to propose functions for the proteins that classical
homology methods cannot reach.

The initial plan covered 20 species and 808,643 proteins. During the work the dataset grew to 24 teleost
species and 1,138,516 proteins, and to 25 species including the outgroup.

---

## 3. Data

| Layer | Size |
|---|---|
| Genomes (NCBI RefSeq) | 25 species: 24 teleosts + *Lepisosteus oculatus* (Holostei outgroup) |
| Proteins, all isoforms (24 teleosts) | 1,138,516 |
| Canonical proteins / genes (24 teleosts) | 691,801 |
| Canonical proteins including the outgroup | 710,585 |
| Proteins per species | 27,616 (common dab) – 96,895 (goldfish) |
| Isoforms per gene | 1.22 – 1.99 |

The species span nine lineage clades: Pelagiaria, Eupercaria, Carangaria, Carangaria-Pleuronectiformes,
Ovalentaria, Otomorpha-Characiformes, Otomorpha-Cypriniformes, Protacanthopterygii, and the Holostei outgroup.
Two independent whole-genome duplications are represented: *Oncorhynchus mykiss* (salmonid Ss4R) and
*Myxocyprinus asiaticus* (an independent Catostomid WGD). Three flatfish species were included so that a
convergent body-plan hypothesis could be tested, and habitat, climate zone and trophic guild metadata were
compiled for every species so that ecological covariates could enter the statistical models.

---

## 4. Part 1 — Comparative annotation infrastructure

### 4.1 Annotation

Six tools were run at protein level as chunked job arrays: **eggNOG-mapper** (COG, GO, KEGG, EC),
**InterProScan** (Pfam, TMHMM, PANTHER, SMART), **HMMER/Pfam** (independent cross-check of the domain calls),
**DIAMOND against SwissProt** (nearest characterised homolog), **SignalP 6** (signal peptide) and
**DeepLoc 2.1** (subcellular localisation). Protein-to-gene mapping was parsed from the NCBI
`translated_cds` headers rather than inferred, and the longest isoform of each gene was taken as canonical.

**Coverage over 1,138,516 proteins:**

| Source | Proteins | Share |
|---|---|---|
| InterPro | 1,104,893 | 97.0% |
| DIAMOND / SwissProt | 1,065,224 | 93.6% |
| eggNOG | 1,057,693 | 92.9% |
| All three sources | 1,006,189 | 88.4% |
| No source | 13,699 | 1.2% |

Per species, InterPro coverage ranges from 96.0% to 98.4%, three-source agreement from 82.8% to 92.0%, and
the unannotated fraction from 0.4% to 2.2%. Proteome quality is therefore homogeneous across species, and no
coverage gradient exists that could masquerade as a biological difference in the comparative analyses.
KEGG assignment reaches 60.7–69.4% and Pfam 90.4–94.4%.

### 4.2 Meta tables

All tool outputs were reduced to one row per protein (~1.14 M rows × ~50 columns: identity, domains, function,
homology, localisation and quality columns). The gene-level table was then built with two parallel strategies —
union across isoforms for GO and Pfam, and canonical-isoform values for localisation — so that downstream
analyses could choose the appropriate one rather than inherit a single hard-coded rule.

### 4.3 Orthology

OrthoFinder was run on the canonical protein sets of all 25 species (July 2026):

| Metric | Value |
|---|---|
| Genes assigned to an orthogroup | 702,020 / 710,585 (98.8%) |
| Orthogroups | 25,261 |
| Orthogroups containing all species | 13,000 |
| Single-copy orthogroups | 262 |
| Species-specific orthogroups | 1,282 (5,068 genes) |
| Median orthogroup size | 29 |

The hierarchical orthogroups (N0 HOGs) comprise 25,888 rows covering 701,792 proteins. This HOG structure was
used twice: for the family-level analyses in Part 1, and as the grouping variable for the train/validation/test
split in Part 2, so that members of one family could not be split across training and test.

### 4.4 Aggregation layers

Four tables were produced: species level (24 rows × 132 features), orthogroup level (25,888), Pfam level
(7,066) and GO-slim functional category level (53). The functional category table carries, beyond per-species
counts, a WGD expansion score, a proteome shift measure and the clade distribution of each category.

### 4.5 Exploratory analysis

- **Phylogeny dominates the data.** The distance between orthogroup profiles and the patristic distance on the
  species tree correlate at Mantel r = 0.964 (p < 10⁻⁴, 10,000 permutations). Clustering on orthogroup profiles
  recovers NCBI taxonomy to a large extent (ARI 0.71 at k = 11 with average linkage).
- **Phylogenetic signal is bimodal.** Of 119 continuous features, 37 show significant Pagel's λ and 71 show
  significant Blomberg's K; 35 are significant under both. The λ distribution is bimodal (median 0.64):
  features are either fully phylogenetic or carry no signal at all. Cell differentiation (K = 2.04) and
  developmental process (K = 1.98) exceed the Brownian expectation, which indicates trait conservatism rather
  than drift. **Consequence: cross-species comparisons cannot be made with naive correlation; a phylogeny-aware
  method is mandatory.** This conclusion, reached before any hypothesis test, is what the later testing confirmed.
- **Pangenome.** 13,184 core / 5,731 soft-core / 3,887 shell / 1,217 cloud orthogroups: 54.9% core and only
  5.1% species-specific. The weight of variation lies in copy number, not in the appearance of new genes.
- **The WGD signature is measurable.** Both WGD species show elevated two-copy retention and elevated
  clade-exclusive orthogroup counts (chinese sucker 317 per species, Protacanthopterygii 314 per species, against
  26–99 for non-WGD clades). This signal may reflect genuine ohnolog retention, duplicate inflation, or both.
- **Flatfish convergence is weak.** Under a strict criterion only 37 orthogroups are flatfish-specific, and their
  dominant domains are conserved ones (14-3-3, tubulin, zinc finger). There is not enough signal at the level of
  protein presence and absence to support a convergent body-plan hypothesis.

### 4.6 Hypothesis selection

Five candidate hypotheses were ranked by strength of evidence and testability. **H1 — parallel Pfam domain
retention in two independent WGDs** was selected as the main line, with **H2 — phylogenetic inertia in proteome
size and functional category coverage** as the control narrative. The flatfish convergence hypothesis was dropped
for insufficient statistical power, and an outgroup-relative teleost-3R retention test was deferred because a
single outgroup is too thin a basis for it.

### 4.7 Statistical testing

H1 was tested in three stages:

| Stage (1.5× threshold) | Expanded in rainbow trout | Expanded in chinese sucker | Shared |
|---|---|---|---|
| Raw | 4,417 | 4,244 | 3,192 |
| Coverage filter | 2,356 | 2,090 | 1,748 |
| Duplicate-inflation correction | 548 | 388 | **132** |

The 132 corrected shared domains were then evaluated against two null models, each with 10,000 permutations:

| Null model | Threshold 1.5× | Threshold 2.0× |
|---|---|---|
| Random (phylogeny ignored) | observed 132, null mean 27.0, **p = 0.019** | observed 16, null mean 4.3, p = 0.051 |
| Phylogeny-matched | observed 132, null mean 36.9, **p = 0.051** | observed 16, null mean 6.9, p = 0.126 |

**Interpretation.** Parallel retention that appears significant under a naive null falls below the significance
threshold once the null preserves phylogenetic relatedness. With only two WGD species the test is structurally
underpowered, so the negative result means "not demonstrable with this sample", not "no effect exists".
H1 is therefore recorded as unsupported.

### 4.8 Dark proteome

Proteins carrying no information from any tool were defined as a separate layer: 9,283 canonical proteins
(1.34%) under a permissive criterion and 7,852 (1.14%) under a strict one. Four tiers were assigned:
rescuable (A) 2,666, dark clade (B2) 2,237, lineage-restricted (B) 682 and unassigned (C) 2,267. Dark proteins
are shorter than average (median 285 aa against 446 aa for the whole proteome). The B2 tier forms 415 orthologous
families, of which 386 are entirely dark; 31 families occur in 10 or more species and 4 in 20 or more. These are
therefore not single-species annotation residue but families conserved across teleosts and still undefined.

### 4.9 Turning point

At the end of hypothesis selection and testing, the comparative discovery line did not survive the phylogeny
control, whereas the dark proteome layer turned out to be both large and structurally regular. At that point the
project redirected its resources to the annotation engine that was the proposal's declared objective: rather than
continuing to search for which hypothesis holds, build a model that proposes functions for the proteins classical
tools leave empty. Part 2 is the product of that decision.

---

## 5. Part 2 — ESM-2 based functional annotation

### 5.1 Phase 1 (main model)

All 710,585 canonical proteins were embedded with a frozen **ESM-2 650M** (layer 33, mean pooling, 1280
dimensions); long sequences were processed in overlapping windows, with a cosine consistency check of ≥0.9999
against the unwindowed embedding on held-out sequences. A two-headed MLP was trained on the embeddings: a
GO-slim head (117 terms) and a Pfam head (1000 families). Training labels were derived from the agreement of
the three classical tools (the teacher). The split was **HOG-grouped** — training 482,489 / validation 59,161 /
test 61,663 — so that members of the same orthologous family never straddle the split. Call thresholds were set
per term on the validation set, as the smallest threshold achieving precision ≥0.80 with at least 20 true positives.

**Test performance (GO):** micro-AUPRC 0.7746 · macro-AUPRC 0.4729 · precision 0.7664 · recall 0.7262 ·
coverage 0.7441 · Fmax 0.7835.
**Test performance (Pfam):** micro-AUPRC 0.8563 · macro-AUPRC 0.8181.
By namespace: molecular function 0.9136, biological process 0.6114, cellular component 0.4996 — the expected
difficulty ordering, which is itself a sanity check on the pipeline.

### 5.2 Phase 2 (contrastive alignment experiment)

The protein representation and the text representation of each GO term (all-MiniLM-L6-v2, frozen) were aligned
in a shared 256-dimensional space by cosine similarity, with a loss combining BCE and a multi-positive
contrastive term. Three controls were trained alongside: BCE only, **random GO vectors** in place of the text
embedding, and a **label-shuffled** variant. Each configuration was repeated with three seeds.

### 5.3 Unified comparison (test set, GO)

| Model | micro-AUPRC | macro-AUPRC | Precision | Recall | Coverage | Fmax |
|---|---|---|---|---|---|---|
| **Phase 1 MLP** (single seed) | **0.7746** | 0.4729 | 0.7664 | 0.7262 | 0.7441 | 0.7835 |
| Phase 2 semantic CL (3 seeds) | 0.7644 ± 0.0022 | 0.4666 ± 0.0043 | 0.7602 ± 0.0015 | 0.7337 ± 0.0047 | **0.7640 ± 0.0040** | 0.7821 ± 0.0044 |
| Phase 2 BCE only (3 seeds) | 0.7669 ± 0.0004 | 0.4721 ± 0.0015 | **0.7756 ± 0.0033** | 0.7185 ± 0.0035 | 0.7276 ± 0.0051 | 0.7779 ± 0.0035 |
| Phase 2 random GO (control) | 0.7653 ± 0.0024 | 0.4715 ± 0.0036 | 0.7630 ± 0.0040 | 0.7343 ± 0.0015 | 0.7575 ± 0.0057 | 0.7819 ± 0.0016 |
| Phase 2 shuffled (control) | 0.7658 | 0.4674 | 0.7575 | 0.7301 | 0.7596 | 0.7799 |

![Phase 1 against the Phase 2 variants](F1_seed_comparison_P1_vs_P2.png)

Three conclusions follow:

1. **Phase 1 remains the main model.** None of the nine Phase 2 runs exceeded it on micro-AUPRC. Because Phase 1
   was trained with a single seed, the margin is small and its seed uncertainty was not measured; the honest
   statement is that Phase 2 does not improve on Phase 1, not that Phase 1 is significantly better.
2. **Semantic alignment could not be demonstrated.** Replacing the GO text embedding with random vectors, and
   shuffling the labels outright, left performance in the same band as the semantic model. Whatever the
   contrastive term contributes comes from the loss itself, not from the meaning carried by the GO text.
3. **The trade is clear.** The contrastive model buys coverage with precision (coverage 0.764 against 0.744;
   precision 0.760 against 0.766), while the BCE-only variant sits at the opposite corner with the highest
   precision and the lowest coverage.

### 5.4 Annotation coverage (excluding the outgroup, 691,801 proteins)

| Set | n | Phase 1 | Phase 2 | Phase 1 ∪ Phase 2 |
|---|---|---|---|---|
| All | 691,801 | 87.5% | 88.9% | 91.1% |
| Consensus set | 603,313 | 88.2% | 89.6% | 91.4% |
| Partial | 79,205 | 84.9% | 86.3% | 90.0% |
| Unannotated | 9,283 | 68.6% | 66.5% | 81.6% |
| Strict dark | 7,852 | 65.2% | 63.6% | 79.7% |

Combined with the classical tools (InterPro ∪ eggNOG ∪ DIAMOND ∪ Phase 1), coverage reaches 99.6%. The model's
added value therefore does not lie in total coverage — InterPro alone already reaches 97.0% — but in the
proteins the classical tools leave empty: two thirds of the unannotated set and about 65% of the strict dark set
now carry a proposed function.

### 5.5 Dark protein candidates

In the strict dark set, Phase 2 produced calls on 1,136 proteins that Phase 1 did not call; conversely it missed
1,263 proteins that Phase 1 did call, for a net change of −127. Term-level inspection of those 1,136 candidates
is sobering: in 99.5% of cases the called term was also enabled for Phase 1, meaning most "new" calls arise from
a term falling just below the Phase 1 threshold rather than from new information. Only 17% of the calls involve
an informative (high information content, specific) term.

Applying four criteria together — informative term, score ≥0.5, agreement from an independent model, and family
support — leaves **75 proteins** as reliable candidates (Tier A 15, Tier B 60; 32 independent HOG-term groups
across 23 species). Every candidate is reported with the status `unverified_prediction`.

### 5.6 Family consistency and validation status

The consistency of terms assigned to members of the same orthologous family was recomputed on a common basis
that excludes pairs where both members have no call: Phase 1 Jaccard 0.338, Phase 2 0.317, against permutation
nulls of 0.044 and 0.055. Consistency is far above chance, but because family members share the same embedding
space and the same teacher labels, this is a measure of internal coherence and not evidence of correctness.

![Family consistency on a common basis](F2_family_consistency_same_basis.png)

**No independent experimental validation was performed.** No frozen experimental GOA table was used in the
project, and the DIAMOND/SwissProt hits cannot serve as independent evidence because they generated the teacher
labels in the first place. This is the clearest limitation of the work and the reason every dark protein
prediction remains a candidate.

---

## 6. Outputs

**Data products**

- Protein-level unified annotation table (~1.14 M proteins × ~50 columns) and the gene-level table
- Orthology results for 25 species (25,261 orthogroups, N0 HOG hierarchy, species tree)
- Four aggregation tables: species (132 features), orthogroup, Pfam, GO-slim category
- Dark proteome catalogue: protein list, tiers, 415 B2 families and their representative sequences
- Phylogenetic signal table (119 features × λ, K and p values)
- Final protein annotation table: 710,585 rows, with Phase 1 calls and a confidence tier in the main columns,
  Phase 2 calls in separate columns, and transition category and candidate tier alongside
- The 1,136 candidate dark proteins and the 75-protein reliable subset
- A review table for the 119 named dark families (model calls, informative-term separation, class-level
  literature notes)

**Workflow and code**

- A phase-based, re-runnable SLURM workflow: chunk generation, six annotation tools, merging, canonical
  selection, aggregation, exploratory analysis and statistics
- Part 2 training, evaluation, prediction and control-experiment scripts, with the model selection record and
  the locked model files

**Figures:** the Part 1 exploratory and clustering series (5a–5g, 31 figures) and the Part 2 evaluation figures.

---

## 7. Reproducibility

Every step of the pipeline is a numbered script with its own SLURM wrapper, and intermediate products are
written as typed tables rather than held in memory, so any phase can be re-run without repeating the ones before
it. Tool versions and database releases are pinned per phase, and the conda environments are exported as YAML.
The train/validation/test split is derived deterministically from the HOG assignment rather than drawn at random,
so the Part 2 numbers can be reproduced exactly from the stored embeddings and the locked model. Where the
reported analysis deviates from what the stored files contain — for instance the bootstrap that completed 178 of
1,000 requested resamples, and the stale seed rows in one metrics file — this is stated in the limitations rather
than silently corrected.

---

## 8. Limitations

1. **No experimental validation.** Predictions were evaluated only against the agreement of classical tools; no
   comparison against independent experimental GO data was made.
2. **The threshold rule produces low-probability calls.** "The smallest threshold achieving validation precision
   ≥0.80" corresponds, for some terms, to very low probability cut-offs. A call is therefore not the same as a
   high-probability prediction, and the precision guarantee obtained on the validation set does not transfer to
   dark or out-of-distribution proteins.
3. **Broad terms dominate.** The most frequently called GO terms (catalytic activity, hydrolase activity and the
   like) carry low information content; specific functional assignment is the minority case.
4. **Phase 1 used a single seed,** so the seed uncertainty of the small Phase 1 – Phase 2 difference is unmeasured.
5. **The test comparison is retrospective.** The test set used in the Phase 2 comparison had already been seen
   during Phase 1 development.
6. **The WGD sample is two species,** so the convergent retention test is structurally underpowered.
7. **A single outgroup** limits what can be said about teleost-specific 3R retention.
8. **Product names are not a reliable reference.** Most NCBI product names are homology-transferred "-like"
   names, and in part of the dark families they appear inconsistent with the sequence itself; predictions were
   therefore not scored against name agreement.

---

## 9. Conclusion and outlook

The project moved teleost functional annotation from a scattered, inconsistent state onto a single homogeneous
basis, and built a deep learning annotation engine that operates on that basis. The main product is one table
that carries, for 710,585 proteins, classical tool evidence, model prediction and a confidence tier side by side;
it supports both within- and cross-species queries and can be extended to new species with the same workflow.

The scientific value of the work lies not only in the annotation produced but in the claims that were discarded.
A convergence signal that did not survive the phylogeny control, and a semantic alignment effect that did not
separate from its controls, are both findings that would have been reported as positive had the appropriate null
models and control experiments not been built. In a field where comparative genomic correlations are routinely
reported without phylogenetic correction, and where language-model components are routinely credited with gains
they did not produce, two clean negatives are a defensible contribution.

On the dark proteome side, 415 conserved but undefined families, and the 75 reliable candidates filtered out of
them, constitute a concrete priority list for experimental or structural validation. The decisive next step is
inexpensive and immediate: structure-based remote homology search (Foldseek against the AlphaFold database and
the PDB) over the candidates and the largest dark families. If a part of these families turns out to hold a known
fold, that is a result in itself; if they do not, the case that they represent genuinely novel teleost protein
families becomes substantially stronger. Beyond that: independent evaluation against a frozen experimental GO
dataset; re-training Phase 1 with multiple seeds so the comparison becomes symmetric; adding a probability floor
to the threshold rule and reissuing the precision–coverage report; and releasing the annotation table and the
dark proteome catalogue as an open resource.

---

## Appendix A — Species

Atlantic bluefin tuna, southern bluefin tuna, yellowfin tuna, banded archerfish, barramundi perch, blue tilapia,
Boeseman's rainbowfish, brown-marbled grouper, giant grouper, yellowfin seabream, copperband butterflyfish,
cuckoo wrasse, common dab, European flounder, Pacific halibut, Mexican tetra, red-bellied piranha, chinese sucker,
goldfish, crucian carp, *Barbus barbus*, northern pike, rainbow trout, Atlantic salmon, and spotted gar (outgroup).

## Appendix B — Result package

The accompanying result package is organised into eleven folders that follow the pipeline:
`00_pipeline_semasi` (workflow diagram), `01_veriler_ve_turler` (species list, metadata, species tree, genome QC),
`02_anotasyon_kapsama` (annotation coverage summaries and QC figures), `03_ortoloji` (HOG matrix),
`04_agregasyon_tablolari` (the four aggregation tables), `05_kesifsel_analiz` (exploratory figures 5a–5g and the
phylogenetic signal table), `06_istatistik_testleri` (hypothesis tests and permutation results),
`07_karanlik_proteom` (dark protein catalogue), `08_model_phase1_esm2` and `09_model_phase2_kontrastif`
(model metrics, controls and figures), and `10_nihai_rapor_ve_tablolar` (reports and the final annotation table).
Raw data, intermediate meta tables, model weights and embeddings are not included; they are listed in the
package README with the reason for each exclusion.
