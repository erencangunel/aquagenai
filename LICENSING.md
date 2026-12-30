# Licensing

## Code — MIT

The repository contains a pipeline, not a library with anything to protect, and MIT maximises
reuse. It is compatible with every dependency the code links against or imports: torch, fair-esm,
scikit-learn, pandas, numpy and matplotlib are BSD/MIT/Apache. HMMER (GPL-3), InterProScan
(Apache-2.0 with mixed-licence components) and OrthoFinder (GPL-3) are *invoked as external
programs*, not linked or redistributed, so their terms do not propagate to this code.

Two tools must never be vendored here: **SignalP 6.0** and **DeepLoc 2.1** are academic-use
downloads. The scripts call them; the repository must not contain them.

## Data — do not assume MIT

The licence above covers code only. The derived annotation tables are a different matter, and the
input terms conflict with a permissive release:

- **eggNOG 5.0 is CC BY-NC-SA 4.0** — non-commercial, share-alike. Its GO, COG and KEGG
  assignments are one of the three sources behind every consensus label, so the teacher labels,
  the trained model's targets and the final annotation table are all derivatives of it.
- InterPro, Pfam, GO, GOA and SwissProt are CC0 or CC BY 4.0 and impose no such restriction.
- NCBI RefSeq is public domain with attribution expected.

Consequences, in order of preference:

1. **Release derived data under CC BY-NC-SA 4.0.** Honest, immediate, and compatible with the
   strictest input. It does restrict commercial reuse of the tables.
2. **Regenerate the annotation layer without eggNOG** (InterPro + DIAMOND/SwissProt consensus
   only) and release that under CC BY 4.0. This changes the labels, so the model would have to be
   retrained and every metric recomputed.
3. **Release code only** and point users at the fetch scripts. No data licence question arises.

Until this is decided, no data file in `results/` should be described as MIT-licensed. State the
chosen data licence in the README before the repository is made public, and record the eggNOG
dependency next to it.

## Third-party components

`METHODS.md` §3 lists every tool and database with its version. Add a `LICENSES-THIRD-PARTY.md`
with one line per component and its licence before publication if the repository is to be
archived (Zenodo asks for it).
