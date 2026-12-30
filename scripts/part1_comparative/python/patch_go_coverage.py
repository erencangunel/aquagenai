#!/usr/bin/env python3
"""
GO coverage fix — teleost WGD pipeline.

BUG: build_protein_meta_table_specieswise.py (line 442) derives
     go_union = union(eggnog_go, interpro_go)
     but the `interpro_go` column is EMPTY. InterPro's GO terms live in
     `go_interpro` (populated later by merge_interpro_go.py). Result:
     has_any_go / pct_with_any_go collapse to ~8% (eggNOG-only) instead of ~76%.

ROOT: column-name mismatch (interpro_go vs go_interpro) + ordering
      (has_any_go computed before merge_interpro_go ran).

FIX: re-derive go_union / has_any_go from the already-correct `go_combined`
     column (eggNOG ∪ InterPro GO). Downstream tables (4b/4c/4d) and GO-slim
     columns already use go_combined and are CORRECT — no rebuild needed there.
     Only protein_meta's has_any_go and 4a's pct_with_any_go / pct_no_go change.

Run on HPC:
    source ${AQUAGENAI_WORK_ROOT}/config.sh
    conda activate $ML_ENV          # aquagenai-ml has pandas
    python3 patch_go_coverage.py
"""
import pandas as pd, sys, os

D = "${AQUAGENAI_WORK_ROOT}/results/tables/protein_meta"
IN  = os.path.join(D, "protein_meta_table_v5.tsv.gz")
OUT = os.path.join(D, "protein_meta_table_v6.tsv.gz")

def nonempty(s):
    return s.notna() & (s.astype(str).str.strip() != "") & \
           (s.astype(str).str.strip().str.lower() != "nan") & \
           (s.astype(str).str.strip() != "-")

print(f"[gofix] reading {IN} ...", flush=True)
df = pd.read_csv(IN, sep="\t", dtype=str, keep_default_na=False, na_values=[""])
N = len(df)
old = df["has_any_go"].astype(str).str.lower().isin(["true","1","yes"]).sum()

# --- the fix: derive from go_combined (already the correct eggNOG ∪ InterPro union) ---
has_go = nonempty(df["go_combined"])
df["go_union"]   = df["go_combined"]          # canonical GO set = combined
df["has_any_go"] = has_go

new = int(has_go.sum())
print(f"[gofix] has_any_go: {old:,} ({100*old/N:.1f}%)  ->  {new:,} ({100*new/N:.1f}%)", flush=True)

print(f"[gofix] writing {OUT} ...", flush=True)
df.to_csv(OUT, sep="\t", index=False, compression="gzip")

# --- re-derive the two broken 4a stats per species (report only) ---
g = df.groupby("species")
rep = pd.DataFrame({
    "n_proteins":      g.size(),
    "pct_with_any_go": 100 * g.apply(lambda x: nonempty(x["go_combined"]).mean()),
}).round(2)
rep.to_csv(os.path.join(D, "go_coverage_fixed_by_species.tsv"), sep="\t")
print("[gofix] per-species fixed GO coverage:\n", rep.to_string())
print("[gofix] DONE. Rebuild 4a from v6 (or patch pct_with_any_go/pct_no_go);"
      " 4b/4c/4d + GO-slim already correct.", flush=True)
