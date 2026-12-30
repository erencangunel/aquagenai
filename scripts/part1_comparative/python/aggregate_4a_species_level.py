#!/usr/bin/env python3
"""
FAZ 4a — Species-level aggregation table (21 satir).

Her tur icin genome-wide istatistikler. EDA/ML icin ana feature matrisi.

Input:
    $RESULTS/tables/protein_meta/protein_meta_table_v6.tsv.gz
    $RESULTS/tables/species_metadata.tsv
    $DATABASES/go/go-basic.obo
    $DATABASES/go/goslim_agr.obo

Output:
    $RESULTS/aggregation_tables/4a_species_level.tsv

NOT: goatools'a bagimli degil. OBO parser ve GO->slim mapping bu dosyada.
"""

from __future__ import annotations
import os
import re
from pathlib import Path
from collections import Counter
import pandas as pd

# Top-N Pfam (genom-genelinde en sik gorulen domain'ler)
TOP_N_PFAM = 50

GO_RE = re.compile(r"GO:\d+")
PF_RE = re.compile(r"PF\d+")


# ============================================================
# OBO PARSER (goatools yerine)
# ============================================================

def parse_obo(path: Path) -> dict[str, dict]:
    """
    [Term] bloklarini parse eder.
    Returns: {term_id: {'name': str, 'parents': set[str], 'namespace': str}}
    is_obsolete olan term'leri atlar.
    is_a + relationship:part_of -> parents.
    """
    terms: dict[str, dict] = {}
    current: dict | None = None
    in_term = False

    with open(path, "r", encoding="utf-8") as f:
        for raw in f:
            line = raw.rstrip("\n")
            if line.startswith("["):
                # Onceki term'i kaydet
                if in_term and current and "id" in current and not current.get("obsolete"):
                    terms[current["id"]] = {
                        "name": current.get("name", ""),
                        "parents": current.get("parents", set()),
                        "namespace": current.get("namespace", ""),
                    }
                if line.strip() == "[Term]":
                    current = {"parents": set()}
                    in_term = True
                else:
                    current = None
                    in_term = False
                continue
            if not in_term or current is None:
                continue
            if line.startswith("id: "):
                current["id"] = line[4:].strip()
            elif line.startswith("name: "):
                current["name"] = line[6:].strip()
            elif line.startswith("namespace: "):
                current["namespace"] = line[11:].strip()
            elif line.startswith("is_a: "):
                parent = line[6:].split("!", 1)[0].strip()
                current["parents"].add(parent)
            elif line.startswith("relationship: part_of "):
                parent = line[22:].split("!", 1)[0].strip()
                current["parents"].add(parent)
            elif line.startswith("is_obsolete: true"):
                current["obsolete"] = True

    # Son term
    if in_term and current and "id" in current and not current.get("obsolete"):
        terms[current["id"]] = {
            "name": current.get("name", ""),
            "parents": current.get("parents", set()),
            "namespace": current.get("namespace", ""),
        }

    return terms


def get_ancestors(term_id: str, dag: dict, cache: dict[str, set[str]]) -> set[str]:
    """is_a + part_of uzerinden tum atalari bul (kendi haric)."""
    if term_id in cache:
        return cache[term_id]
    if term_id not in dag:
        cache[term_id] = set()
        return cache[term_id]

    ancestors: set[str] = set()
    stack = list(dag[term_id]["parents"])
    seen = set()
    while stack:
        p = stack.pop()
        if p in seen or p not in dag:
            continue
        seen.add(p)
        ancestors.add(p)
        stack.extend(dag[p]["parents"])
    cache[term_id] = ancestors
    return ancestors


def map_to_slim(go_id: str, dag: dict, slim_set: set[str],
                cache: dict[str, set[str]]) -> set[str]:
    """
    Bir GO term'in slim ancestor'larini dondurur.
    Term'in kendisi slim'de ise onu da dahil eder.
    """
    if go_id not in dag:
        return set()
    ancestors = get_ancestors(go_id, dag, cache)
    candidates = ancestors | {go_id}
    return candidates & slim_set


# ============================================================
# PARSING HELPERS
# ============================================================

def parse_go_set(value) -> set[str]:
    if pd.isna(value) or not value:
        return set()
    return set(GO_RE.findall(str(value)))


def parse_pfam_set(value) -> set[str]:
    if pd.isna(value) or not value:
        return set()
    return set(PF_RE.findall(str(value)))


def parse_pfam_list(value) -> list[str]:
    """Multiplicity korunur (her hit ayri sayilir)."""
    if pd.isna(value) or not value:
        return []
    return PF_RE.findall(str(value))


# ============================================================
# MAIN
# ============================================================

def main() -> None:
    results   = Path(os.environ.get("RESULTS", "results"))
    databases = Path(os.environ.get("DATABASES",
                     "${AQUAGENAI_DATA_ROOT}/databases"))

    meta_path     = results / "tables/protein_meta/protein_meta_table_v6.tsv.gz"
    metadata_path = results / "tables/species_metadata.tsv"
    obo_full      = databases / "go/go-basic.obo"
    obo_slim      = databases / "go/goslim_agr.obo"
    out_dir       = results / "aggregation_tables"
    out_path      = out_dir / "4a_species_level.tsv"

    out_dir.mkdir(parents=True, exist_ok=True)

    # ---- LOAD ----
    print(f"[4a] meta yukleniyor: {meta_path}", flush=True)
    cols_needed = [
        "species", "protein_id", "gene_id", "product",
        "has_eggnog", "has_diamond", "has_interpro",
        "has_any_go", "has_any_kegg",
        "is_hypothetical_or_uncharacterized", "confidence_tier",
        "has_signal_peptide", "signalp_sp_prob",
        "domain_count", "unique_pfam_count", "pfam_ids",
        "go_combined",
    ]
    df = pd.read_csv(meta_path, sep="\t", usecols=cols_needed, low_memory=False)
    print(f"[4a] {len(df):,} protein, {df['species'].nunique()} species", flush=True)

    # bool tipleri normalize et
    for c in ["has_eggnog","has_diamond","has_interpro",
              "has_any_go","has_any_kegg",
              "is_hypothetical_or_uncharacterized","has_signal_peptide"]:
        if df[c].dtype == "object":
            df[c] = df[c].astype(str).str.lower().isin(["true","1","yes"])

    print(f"[4a] species metadata yukleniyor: {metadata_path}", flush=True)
    sp_meta = pd.read_csv(metadata_path, sep="\t")

    # ---- TOP-N PFAM (global) ----
    print("[4a] global Pfam frekansi hesaplaniyor...", flush=True)
    global_pfam_counter: Counter = Counter()
    for v in df["pfam_ids"]:
        global_pfam_counter.update(parse_pfam_list(v))
    top_pfams = [p for p, _ in global_pfam_counter.most_common(TOP_N_PFAM)]
    print(f"[4a] top-{TOP_N_PFAM} Pfam (ornekler): {top_pfams[:5]} ...", flush=True)

    # ---- GO SLIM (kendi parser) ----
    print(f"[4a] GO ontology yukleniyor (custom parser): {obo_full}", flush=True)
    godag = parse_obo(obo_full)
    print(f"[4a]   full DAG: {len(godag):,} term", flush=True)

    print(f"[4a] slim ontology yukleniyor: {obo_slim}", flush=True)
    slim_dag = parse_obo(obo_slim)
    all_slim_ids = set(slim_dag.keys())
    print(f"[4a]   slim DAG: {len(all_slim_ids)} term", flush=True)

    # Once unique GO setini cikar, sadece onlari map et (perf)
    all_unique_gos: set[str] = set()
    for v in df["go_combined"]:
        all_unique_gos.update(parse_go_set(v))
    print(f"[4a] {len(all_unique_gos):,} unique GO term map'lenecek", flush=True)

    go_to_slim: dict[str, set[str]] = {}
    slim_ids_used: set[str] = set()
    ancestor_cache: dict[str, set[str]] = {}

    for i, go in enumerate(all_unique_gos):
        if i % 5000 == 0 and i > 0:
            print(f"[4a]   slim map: {i:,} / {len(all_unique_gos):,}", flush=True)
        slim_anc = map_to_slim(go, godag, all_slim_ids, ancestor_cache)
        if slim_anc:
            go_to_slim[go] = slim_anc
            slim_ids_used.update(slim_anc)

    print(f"[4a] kullanilan slim term: {len(slim_ids_used)}", flush=True)
    slim_ids_sorted = sorted(slim_ids_used)

    # ---- PER-SPECIES AGGREGATION ----
    print("[4a] per-species aggregation...", flush=True)
    rows = []
    for sp, grp in df.groupby("species"):
        n_prot    = len(grp)
        n_gene    = grp["gene_id"].nunique()
        n_canon   = n_gene  # canonical = 1 per gene
        mean_isof = n_prot / n_gene if n_gene else 0

        row = {
            "species":              sp,
            "n_proteins":           n_prot,
            "n_genes":              n_gene,
            "n_canonical_proteins": n_canon,
            "mean_isoforms_per_gene": round(mean_isof, 3),

            # Annotation completeness
            "pct_with_eggnog":   100 * grp["has_eggnog"].mean(),
            "pct_with_diamond":  100 * grp["has_diamond"].mean(),
            "pct_with_interpro": 100 * grp["has_interpro"].mean(),
            "pct_with_any_go":   100 * grp["has_any_go"].mean(),
            "pct_with_any_kegg": 100 * grp["has_any_kegg"].mean(),

            # Quality proxies
            "pct_hypothetical_name": 100 * grp["is_hypothetical_or_uncharacterized"].mean(),
            "pct_no_go":             100 * (~grp["has_any_go"]).mean(),
            "mean_confidence_tier":  pd.to_numeric(grp["confidence_tier"],
                                                   errors="coerce").mean(),

            # Signal peptide
            "pct_signal_peptide":     100 * grp["has_signal_peptide"].mean(),
            "mean_signalp_sp_prob":   pd.to_numeric(grp["signalp_sp_prob"],
                                                    errors="coerce").mean(),

            # Domain stats
            "mean_domains_per_protein":     pd.to_numeric(grp["domain_count"],
                                                          errors="coerce").mean(),
            "mean_unique_pfam_per_protein": pd.to_numeric(grp["unique_pfam_count"],
                                                          errors="coerce").mean(),
            "pct_no_pfam": 100 * (pd.to_numeric(grp["unique_pfam_count"],
                                                errors="coerce").fillna(0) == 0).mean(),
        }

        # Top-N Pfam per-species frekansi (% protein with this Pfam)
        sp_pfam_counter: Counter = Counter()
        for v in grp["pfam_ids"]:
            sp_pfam_counter.update(parse_pfam_set(v))  # set: per-protein bir kez
        for pf in top_pfams:
            row[f"pfam_{pf}_pct"] = 100 * sp_pfam_counter.get(pf, 0) / n_prot

        # GO Slim per-species frekansi (% protein assigned to slim)
        if slim_ids_sorted:
            slim_counter: Counter = Counter()
            for gos_str in grp["go_combined"]:
                gos = parse_go_set(gos_str)
                if not gos:
                    continue
                protein_slims: set[str] = set()
                for g in gos:
                    protein_slims.update(go_to_slim.get(g, set()))
                slim_counter.update(protein_slims)
            for sid in slim_ids_sorted:
                name = slim_dag[sid]["name"] if sid in slim_dag else sid
                short_name = re.sub(r"[^A-Za-z0-9]+", "_", name).strip("_")[:40]
                col = f"goslim_{sid.replace(':','_')}_{short_name}_pct"
                row[col] = 100 * slim_counter.get(sid, 0) / n_prot

        rows.append(row)
        print(f"[4a]   {sp:30s}  n={n_prot:>6}  genes={n_gene:>6}  "
              f"GO%={row['pct_with_any_go']:5.1f}", flush=True)

    sp_df = pd.DataFrame(rows)

    # ---- METADATA MERGE ----
    final = sp_df.merge(sp_meta, on="species", how="left")
    print(f"\n[4a] final shape: {final.shape}", flush=True)

    # ---- WRITE ----
    final.to_csv(out_path, sep="\t", index=False)
    print(f"[4a] yazildi: {out_path}", flush=True)

    # Quick QC ozet
    print("\n[4a] === QUICK QC ===")
    print(final[["species","n_genes","n_proteins","pct_with_any_go",
                 "pct_signal_peptide","pct_hypothetical_name",
                 "lineage_clade"]].to_string(index=False))


if __name__ == "__main__":
    main()
