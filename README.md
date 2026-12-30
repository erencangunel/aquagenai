# AQUAGENAI

A SLURM pipeline that gives 25 ray-finned fish proteomes one consistent functional annotation,
and an ESM-2 650M model trained on it that proposes GO-slim terms and Pfam families for the
proteins classical homology tools leave empty.

## Status

Unpublished research code. The work ran between April and December 2026 on MareNostrum 5
(GPP partition for Part 1, ACC partition for Part 2). Nothing here has been peer reviewed. The
predictions in the output tables are not experimentally validated and are labelled
`unverified_prediction`.

Code comments are mostly in Turkish; the documentation, configuration and reports are in English.

## What was found

All figures below are reproduced from `docs/PROJECT_FINAL_REPORT.md` or from a results file in
`results/`.

**Annotation coverage over 1,138,516 proteins (24 teleosts, all isoforms).** InterPro 1,104,893
(97.0 %), DIAMOND/SwissProt 1,065,224 (93.6 %), eggNOG 1,057,693 (92.9 %), all three sources
1,006,189 (88.4 %), no source 13,699 (1.2 %). Per species, InterPro coverage spans 96.0–98.4 %
and the unannotated fraction 0.4–2.2 %, so no species carries a coverage deficit that could be
mistaken for biology.

**Orthology.** OrthoFinder 2.5.5 assigned 702,020 of 710,585 canonical genes (98.8 %) to 25,261
orthogroups; 13,000 orthogroups contain all 25 species and 262 are strictly single-copy.

**Phylogeny dominates the comparative signal.** Distance between orthogroup profiles correlates
with patristic distance on the species tree at Mantel r = 0.964 (p < 10⁻⁴, 10,000 permutations).
Of 119 continuous species-level features, 37 show significant Pagel's λ and 71 significant
Blomberg's K (35 under both); the λ distribution is bimodal with median 0.64. Any cross-species
comparison in this dataset needs a phylogeny-aware null.

**Function prediction (Phase 1, held-out test split).** GO-slim: micro-AUPRC 0.7746, macro-AUPRC
0.4729, precision 0.7664, recall 0.7262, coverage 0.7441, Fmax 0.7835. Pfam: micro-AUPRC 0.8563,
macro-AUPRC 0.8181. By namespace: molecular function 0.9136, biological process 0.6114, cellular
component 0.4996.

**Where the model adds something.** Excluding the outgroup (691,801 proteins), Phase 1 calls
87.5 %, Phase 2 88.9 %, their union 91.1 %. InterPro alone already reaches 97.0 %, so the value is
not in total coverage but in the proteins the classical tools leave empty: 68.6 % of the 9,283
unannotated proteins and 65.2 % of the 7,852 strict dark proteins receive a proposed function.

**A dark proteome worth following up.** 7,852 strict dark canonical proteins (1.14 %), median
length 285 aa against 446 aa for the whole proteome, forming 415 conserved orthologous families
at tier B2, of which 386 are entirely dark, 31 occur in ten or more species and 4 in twenty or
more. After filtering Phase 2's 1,136 new dark calls for an informative term, score ≥ 0.5,
agreement from an independent model and family support, 75 proteins remain as candidates
(15 tier A, 60 tier B; 32 independent HOG–term groups across 23 species).

## What did not work

Two hypotheses failed, and both failed against a control that was part of the design. They are
the most informative results in the project.

**1. Parallel domain retention across two independent whole-genome duplications — not supported.**
Rainbow trout (salmonid Ss4R) and chinese sucker (an independent Catostomid WGD) share expanded
Pfam domains. At a 1.5× threshold the raw counts are 4,417 expanded in rainbow trout, 4,244 in
chinese sucker, 3,192 shared. A coverage filter leaves 1,748 shared, and a duplicate-inflation
correction leaves 132.

*The control that exposed it:* two permutation nulls, 10,000 permutations each. Against a random
null the 132 shared domains are significant (null mean 27.0, p = 0.019). Against a
**phylogeny-matched null**, which draws non-WGD pairs as distant from each other as rainbow trout
and chinese sucker are, the same 132 fall to p = 0.051 (null mean 36.9). At a 2.0× threshold the
observed 16 give p = 0.051 random and p = 0.126 phylogeny-matched.

*Why it matters:* the exploratory analysis had already measured Mantel r = 0.964 between
orthogroup-profile distance and tree distance. The naive null ignores exactly that structure, and
it is the difference between a publishable claim and none. With two WGD species the test is also
structurally underpowered, so this is "not demonstrable with this sample", not "no effect exists".

**2. The semantic contribution of GO text in Phase 2 — not demonstrated.**
Phase 2 aligns protein representations with frozen sentence-embedding representations of GO term
text, with a contrastive term added to BCE.

*The controls that exposed it:* the same architecture trained with (a) random vectors in place of
the GO text embedding and (b) shuffled labels. Over three seeds, test GO micro-AUPRC is
0.7644 ± 0.0022 for semantic contrastive, 0.7653 ± 0.0024 for random vectors, and 0.7658 for the
shuffled control (seed 42 only). The variants are indistinguishable. Whatever the contrastive
term buys — coverage 0.7640 ± 0.0040 against Phase 1's 0.7441, paid for with precision
0.7602 ± 0.0015 against 0.7664 — comes from the loss, not from the meaning carried by GO text.

*Why it matters:* without the random-vector and shuffled-label arms, the coverage gain would have
been reported as evidence that language-model semantics transfer to protein function. The
configuration also records an untested confound: `plateau_monitor: val_bce`, so the
learning-rate schedule never observes the contrastive term.

**A third, weaker negative.** Phase 1, trained on a single seed, is not beaten by any of the nine
Phase 2 runs on test micro-AUPRC (highest Phase 2 run 0.7681 against 0.7746). Bootstrap on the
difference gives micro −0.0076, 95 % CI −0.0137 to −0.0012 — but see Known issues, item 1.

## Reproducing it

`config.yaml` (copy from `config.example.yaml`) supplies every path and account value. Scripts are
numbered in pipeline order under `scripts/`. Stages marked **GPU** need one GPU; everything else
is CPU-only. Walltimes are the SLURM requests as written in the job scripts.

```bash
cp config.example.yaml config.yaml && $EDITOR config.yaml

# ---- Part 1, stage 0: inputs (CPU; downloads ≈ 60 GB of genomes and ≈ 80 GB of databases)
bash scripts/part1_comparative/setup/install_genomes_full.sh
bash scripts/part1_comparative/setup/install_databases_full.sh
sbatch scripts/part1_comparative/setup/extract_databases.slurm          # 2 cpu, 12:00:00
bash scripts/part1_comparative/setup/verify_databases.sh
sbatch --array=0-24 scripts/part1_comparative/slurm/faz0_decompress.sh  # 2 cpu, 00:30:00
sbatch --array=0-24 scripts/part1_comparative/slurm/faz0_seqkit_stats.sh # 2 cpu, 00:15:00

# ---- Part 1, stage 1: six annotation tools (CPU; the dominant cost of the project)
sbatch --array=0-24 scripts/part1_comparative/slurm/faz1_chunk.sh       # 2 cpu, 00:30:00
sbatch scripts/part1_comparative/slurm/faz1_make_chunk_manifest.sh      # 1 cpu, 00:05:00
N=$(wc -l < "$RESULTS/manifests/chunks.tsv")
sbatch --array=0-$((N-1)) scripts/part1_comparative/slurm/faz1_eggnog.sh       # 32 cpu, 08:00:00/task
sbatch --array=0-$((N-1)) scripts/part1_comparative/slurm/faz1_interproscan.sh # 16 cpu, 12:00:00/task
sbatch --array=0-$((N-1)) scripts/part1_comparative/slurm/faz1_hmmer.sh        #  4 cpu, 02:00:00/task
sbatch scripts/part1_comparative/slurm/faz1_diamond.sh                   #  8 cpu, 01:30:00 (array range set in the script)
sbatch --array=0-24 scripts/part1_comparative/slurm/faz1_signalp.sh     #  8 cpu, 16G, 04:00:00
sbatch --array=0-24 scripts/part1_comparative/slurm/faz1_deeploc.sh     # 16 cpu, 64G, 12:00:00
for t in eggnog interproscan hmmer; do
  sbatch --array=0-24 scripts/part1_comparative/slurm/faz1_${t}_merge.sh
done
sbatch scripts/part1_comparative/slurm/faz1_5_protein_gene_map.sh       # 16 cpu, 00:30:00

# ---- Part 1, stage 2: labels and the protein meta table (CPU)
sbatch scripts/part1_comparative/slurm/faz2_parse_gene2go.sh            #  4 cpu, 00:30:00
sbatch scripts/part1_comparative/slurm/faz2_parse_goa.sh                #  8 cpu, 02:00:00
sbatch scripts/part1_comparative/slurm/faz2_build_labels.sh             #  8 cpu, 01:00:00
sbatch scripts/part1_comparative/slurm/faz2_build_protein_meta.sh       #  8 cpu, 12:00:00   -> v1
sbatch scripts/part1_comparative/slurm/run_merge_gene_id.sh             #  4 cpu, 16G        -> v2
sbatch scripts/part1_comparative/slurm/run_merge_eggnog.sh              #  4 cpu, 32G        -> v3
sbatch scripts/part1_comparative/slurm/run_merge_interpro_go.sh         #  4 cpu, 48G        -> v4
sbatch scripts/part1_comparative/slurm/run_merge_diamond_go.sh          #  8 cpu, 64G, 03:00 -> v5
python scripts/part1_comparative/python/add_signalp_to_meta.py          #                    -> v6
sbatch scripts/part1_comparative/slurm/run_qc_protein_meta.sh
sbatch scripts/part1_comparative/slurm/run_compare_go.sh

# ---- Part 1, stage 2.5 and 3: canonical set and orthology (CPU)
sbatch scripts/part1_comparative/slurm/run_canonical_isoforms.sh        #  4 cpu, 16G
python scripts/part1_comparative/python/add_outgroup_canonical.py --species spotted_gar
sbatch scripts/part1_comparative/slurm/faz5_orthofinder.sh              # 64 cpu, 48:00:00
python scripts/part1_comparative/python/verify_wgd.py

# ---- Part 1, stage 4 and 5: aggregation and exploratory analysis (CPU, minutes each)
for s in 4a_species_level 4b_orthogroup_level 4c_pfam_level 4d_functional_category; do
  sbatch scripts/part1_comparative/slurm/run_${s}.sh
done
for s in 5a_species_level 5b_orthogroup_level 5c_pfam_level 5d_functional_category \
         5e_lineage_signal 5f_clustering 5g_phylo_signal; do
  python scripts/part1_comparative/python/eda_${s}.py
done

# ---- Part 1, stage 6 and 7: dark proteome and hypothesis tests (CPU, minutes each)
sbatch scripts/part1_comparative/dark/dark_measure.sh
sbatch scripts/part1_comparative/dark/dark_fam.sh
sbatch scripts/part1_comparative/dark/b2_annot.sh
python scripts/part1_comparative/stats/stat_7a_groups.py
python scripts/part1_comparative/stats/stat_7b_expansion.py
python scripts/part1_comparative/stats/stat_7c_correction.py
python scripts/part1_comparative/stats/stat_7d_permutation.py     # random null, 10,000 permutations
python scripts/part1_comparative/stats/stat_7e_phylo_null.py      # phylogeny-matched null
pytest scripts/part1_comparative/tests

# ---- Part 2, Phase 1: ESM-2 650M + two-headed MLP (GPU)
cd scripts/part2_deep_learning/phase1_esm2
sbatch slurm/cpu_prep.sh                 # GPU, 20 cpu, 06:00:00 — inspect, index, split, labels
sbatch --array=0-24 slurm/embed.sh       # GPU, 20 cpu, 04:00:00/task, one species per task
sbatch slurm/train_eval.sh               # GPU, 20 cpu, 48:00:00 — train, baselines, thresholds,
                                         #   predict, evaluate, figures
pytest tests/test_core.py

# ---- Part 2, Phase 2: contrastive alignment and its controls (GPU)
cd ../phase2_contrastive
sbatch slurm/inspect.sh                  # GPU, 00:40:00 — must exit 0 before anything else runs
sbatch slurm/prep.sh                     # GPU, 01:30:00 — GO text, frozen text embeddings, dataset
sbatch slurm/train_primary.sh            # GPU, 02:00:00 — semantic_CL at lambda 0.05/0.1/0.25 and
                                         #   semantic_BCE, seed 42
sbatch slurm/train_controls.sh           # GPU, 02:00:00 — lock lambda on validation, then
                                         #   random_CL and shuffled_CL at the locked lambda
sbatch slurm/train_seeds.sh              # GPU, 02:00:00 — seeds 43 and 44 for the three variants
sbatch slurm/predict.sh                  # GPU, 02:00:00 — thresholds, then score all species
sbatch slurm/eval.sh                     # GPU, 02:00:00 — metrics, dark analysis, figures, report
```

Two ordering constraints are not optional. `11_inspect_phase1.py` checks 18 counts against the
Phase 1 files and exits non-zero on any mismatch; nothing downstream should run until it passes.
`16_select_models.py` locks the model choice on validation and writes `test_was_read: false`; it
must run before any test metric is read.

## Data

Nothing in this table is in the repository.

| Input | Version | Size | Fetch | Licence |
|---|---|---|---|---|
| 25 RefSeq assemblies (protein, genomic, GFF, translated CDS) | accessions in `METHODS.md` §2 | ≈60 GB | `scripts/part1_comparative/setup/install_genomes_full.sh` | NCBI RefSeq, public domain (US Gov), attribution expected |
| Pfam-A | `current_release` as of July 2026 | ≈1.5 GB | `install_databases_full.sh` | CC0 |
| UniProt SwissProt (DIAMOND db) | `current_release` as of July 2026 | ≈1 GB | `install_databases_full.sh` | CC BY 4.0 |
| GOA UniProt (`goa_uniprot_all.gaf.gz`) | July 2026 snapshot | ≈25 GB gz | `install_databases_full.sh` | CC BY 4.0 |
| GO ontology, `goslim_generic` | July 2026 | ≈150 MB | `install_databases_full.sh` | CC BY 4.0 |
| `pfam2go`, `interpro2go`, `ec2go` | July 2026 | <10 MB | `install_databases_full.sh` | CC BY 4.0 |
| NCBI `gene2go` | July 2026 | ≈250 MB | `install_databases_full.sh` | public domain |
| InterProScan + data | 5.68-100.0, PANTHER 18.0 | ≈50 GB | vendor tarball | Apache-2.0 (components vary) |
| eggNOG database | 5.0 (cluster module) | ≈50 GB | `download_eggnog_data.py` | CC BY-NC-SA 4.0 — **non-commercial** |
| BUSCO lineage `actinopterygii_odb12` | odb12 | ≈1 GB | `busco --download` | CC0 |
| SignalP 6.0, DeepLoc 2.1 | 6.0 / 2.1 | ≈2 GB | vendor download | academic use only, **not redistributable** |
| ESM-2 `esm2_t33_650M_UR50D` | fair-esm 2.0.0 | ≈2.5 GB | downloaded on first use | MIT |
| `sentence-transformers/all-MiniLM-L6-v2` | revision `1110a243fdf4706b3f48f1d95db1a4f5529b4d41` | ≈90 MB | HuggingFace | Apache-2.0 |

Databases were fetched from `current_release` URLs rather than versioned paths, so re-running the
setup today installs different releases. See Known issues, item 11.

## What is not in this repository

| Artefact | Size | Why | How to regenerate |
|---|---|---|---|
| Raw genomes and proteomes | ≈60 GB | public at NCBI | `install_genomes_full.sh` |
| `results/annotations/` (six tools × 25 species) | 11 GB | intermediate | stage 1 job scripts |
| Cleaned proteomes and chunks | 1.9 GB | intermediate | `faz0_decompress.sh`, `faz1_chunk.sh` |
| Canonical proteomes | 421 MB | intermediate | `select_canonical_isoforms.py` |
| `protein_meta_table` v1–v6 | 343–394 MB each, 2.2 GB total | six versions of one intermediate | stage 2 chain |
| `interpro_raw`, `interpro_aggregated`, `diamond_all_hits`, `eggnog_annotations` | 460 / 213 / 186 / 82 MB | intermediate tool dumps | stage 1 + stage 2 |
| ESM-2 embeddings (`work/emb/*.npy`) | 1.8 GB | derivable | `02_embed_esm2.py`, ≈3.8 GPU-hours |
| Phase 2 cache and scores | 2.1 GB + 1.7 GB | intermediate | `14_prepare_dataset.py`, `18_predict_all.py` |
| Phase 1 model weights | 4.2 MB + 2.5 MB | training output | `05_train_mlp.py`, `06_baselines.py` |
| Phase 2 checkpoints (12 × `best.pt`) | 330 MB | training output; SHA-256 of each is kept in `results/locked_selection.json` | `15_train_semantic.py` |
| Per-species predictions (Phase 1 and Phase 2) | 116 MB + 191 MB | superseded by the final annotation table | `08_predict_all.py`, `18_predict_all.py` |
| Final annotation table, 710,585 × 29 | 90 MB gz | close to GitHub's 100 MB per-file limit, far too large for a git tree | release asset or Zenodo deposit; regenerable from `09_evaluate.py` + `20_dark_analysis.py` |
| SLURM logs, chunk manifests, temporary staging | ≈1 GB | workflow residue | rerun |

Small result files that **are** included live in `results/`: the dark proteome catalogue
(723 KB), the 1,136 candidates and the reliable 75 (506 KB + 35 KB), the aggregation tables
(7.6 MB), the HOG matrices (3.1 MB + 216 KB), every metric table, and the figures.

## Known issues

Deviations between what the closing report states and what the stored files contain. None has
been silently corrected.

1. **Bootstrap ran 178 of 1,000 requested resamples.** `phase2/config.yaml` sets
   `bootstrap_n: 1000`; `metrics_bootstrap.tsv` records `n_bootstrap = 178`, `n_requested = 1000`,
   and the run log carries a warning. Every confidence interval on the Phase 1 vs Phase 2
   difference rests on 178 resamples.
2. **Stale seed rows in `phase2/results/metrics_test.tsv`.** The seed 43 and 44 rows read
   `missing_checkpoint`: evaluation ran before those trainings finished and was never re-run. The
   trainings did complete and the real numbers are in `metrics_seed_sensitivity.tsv`. Reading
   `metrics_test.tsv` alone suggests the seeds were never trained.
3. **Phase 1 used one seed**, Phase 2 three; the Phase 1 side of the comparison has no measured
   seed uncertainty. `P2_shuffled_CL` is also single-seed.
4. **The test comparison is retrospective.** The Phase 1 test split had been seen during Phase 1
   development; `locked_selection.json` records this in its `note` field.
5. **Three InterProScan versions appear in the configuration** (5.68-100.0 in `config.sh` and the
   setup script, 5.70-102.0 in the Snakemake config, 5.55-88.0 in the conda environment). The run
   logs show **5.68-100.0** was used.
6. **BUSCO never produced output.** The script and jobs exist; no `short_summary` file exists for
   any species. Genome-level completeness QC was never completed. The script header says
   `actinopterygii_odb10`, the config says `odb12`.
7. **Only three seqkit stat files exist** (atlantic salmon, crucian carp, goldfish) although the
   array covers all species. The complete statistics in `results/species_overview.tsv` were
   recomputed from the canonical FASTA files afterwards.
8. **The OrthoFinder output tree no longer exists** on the cluster (present 24 December 2026,
   absent 29 December 2026). The N0 HOG matrix and the rooted species tree survive. The statistics
   in `results/orthogroup_statistics_*.tsv` were recomputed from the N0 matrix at **HOG level**
   and therefore differ from the orthogroup-level figures quoted above: 25,888 vs 25,261 groups,
   13,102 vs 13,000 all-species, 265 vs 262 single-copy. Two levels, not a contradiction.
9. **The database and genome tree no longer exists**, so `relnotes.txt` and `reldate.txt` — the
   only record of the exact Pfam, SwissProt and GO releases — cannot be recovered. Only the
   July 2026 run date pins them.
10. **`current_release` URLs** in the setup script mean the pipeline is reproducible in structure,
    not bit-for-bit.
11. **The CPU ESM-2 path in Part 1 was abandoned** (`faz1_esm2*.sh`, `snakemake/rules/04_esm2.smk`,
    `snakemake/scripts/esm2_*.py`). It is kept for the record; the embeddings behind the results
    come from the Part 2 GPU path. `faz1_deeptmhmm.sh` is likewise dead code.
12. **Stale documents.** `docs/pipeline_overview.md` still says 20 species and 808,643 proteins;
    `docs/part1_exploratory_findings.md` was written for an earlier 21-species run (24,019
    orthogroups). Both are kept as dated snapshots.
13. **Docstrings were not updated as the species set grew**: `aggregate_4a_species_level.py` says
    21 rows (delivered: 24), `aggregate_4b` says ~24,000 (delivered: 25,888).
14. **`requirements.txt` departs from the project spec**, which pinned `fair-esm==0.4.0`; that
    release has no ESM-2 loader, so 2.0.0 was used. The file documents this.
15. **`plateau_monitor: val_bce`** in Phase 2: the learning-rate schedule never sees the
    contrastive term. Flagged in the config itself, untested.
16. **Family consistency was first reported on a basis that counts double-empty pairs as perfect
    agreement** (0.580 Phase 1, 0.557 Phase 2). Recomputed on non-empty pairs only: 0.338 and
    0.317 against permutation nulls of 0.044 and 0.055 (`results/T6_family_consistency_*.tsv`).
    A third figure of 0.434 in the Phase 2 results file could not be reproduced and its definition
    is undocumented; do not quote it.
17. **No independent experimental validation.** `external_evidence_manifest.json` records
    `used_as_independent_evidence: false`.
18. **Two copies of the Part 1 scripts exist and they disagree.** The cluster copy, shipped here, is
   the one that produced the results; a local copy on the author's machine is an earlier draft. They differ in
   the eggNOG-mapper taxonomic scope (`--tax_scope 7898` here against `auto` in the draft) and in several SLURM
   resource requests. Only the cluster copy was used for the reported results, and the draft is not included.
   Four runner scripts exist only in the draft (`faz1_deeptmhmm.sh`, `run_compare_go.sh`,
   `run_merge_diamond_go.sh`, `run_merge_gene_id.sh`); they are shipped for completeness, but DeepTMHMM is not
   among the six annotation tools reported, so that script corresponds to no reported result.

## Repository layout

```
.
├── README.md                     this file
├── METHODS.md                    pipeline stage by stage, pinned versions, every analysis decision
├── LICENSING.md                  why MIT for the code, and why the data needs a separate decision
├── CITATION.cff                  author placeholders to fill in
├── config.example.yaml           every path, account and queue name that was hardcoded
├── environment/                  conda environments and the Part 2 requirements
├── scripts/
│   ├── part1_comparative/        setup, slurm, python, stats, dark, snakemake, tests
│   └── part2_deep_learning/      phase1_esm2, phase2_contrastive
├── results/                      small result tables and figures (see exclusions above)
└── docs/                         closing report, exploratory findings, Phase 2 outcome, pipeline diagram
```
