#!/usr/bin/env python3
"""
FAZ 4d - Functional category (GO Slim) aggregation (~50-100 satir).

Her GO Slim kategorisi icin: tur dagilimi, WGD imzasi, lineage spread,
domain association. Functional enrichment ve evolutionary analysis temeli.

Input:
    $RESULTS/tables/protein_meta/protein_meta_table_v6.tsv.gz
    $RESULTS/tables/species_metadata.tsv
    $DATABASES/go/go-basic.obo
    $DATABASES/go/goslim_agr.obo

Output:
    $RESULTS/aggregation_tables/4d_functional_category.tsv

NOT: 4a ile ayni OBO parser, sifir harici bagimlilik.
"""

from __future__ import annotations
import os
import re
from pathlib import Path
from collections import Counter, defaultdict
import pandas as pd

GO_RE = re.compile(r"GO:\d+")
PF_RE = re.compile(r"PF\d+")


# ============================================================
# OBO PARSER (4a ile ayni)
# ============================================================

def parse_obo(path: Path) -> dict[str, dict]:
    terms: dict[str, dict] = {}
    current: dict | None = None
    in_term = False

    with open(path, "r", encoding="utf-8") as f:
        for raw in f:
            line = raw.rstrip("\n")
            if line.startswith("["):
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

    if in_term and current and "id" in current and not current.get("obsolete"):
        terms[current["id"]] = {
            "name": current.get("name", ""),
            "parents": current.get("parents", set()),
            "namespace": current.get("namespace", ""),
        }
    return terms


def get_ancestors(term_id: str, dag: dict, cache: dict[str, set[str]]) -> set[str]:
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
    if go_id not in dag:
        return set()
    ancestors = get_ancestors(go_id, dag, cache)
    candidates = ancestors | {go_id}
    return candidates & slim_set


# ============================================================
# HELPERS
# ============================================================

def parse_go_set(value) -> set[str]:
    if pd.isna(value) or not value:
        return set()
    return set(GO_RE.findall(str(value)))


def parse_pfam_set(value) -> set[str]:
    if pd.isna(value) or not value:
        return set()
    return set(PF_RE.findall(str(value)))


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
    out_path      = out_dir / "4d_functional_category.tsv"
    out_dir.mkdir(parents=True, exist_ok=True)

    cols_needed = ["protein_id", "species", "pfam_ids", "go_combined"]
    print(f"[4d] meta yukleniyor: {meta_path}", flush=True)
    meta = pd.read_csv(meta_path, sep="\t", usecols=cols_needed, low_memory=False)
    print(f"[4d]   {len(meta):,} protein", flush=True)

    # Sadece GO'su olan proteinler
    meta_go = meta[meta["go_combined"].notna() &
                   (meta["go_combined"].astype(str).str.strip() != "")].copy()
    print(f"[4d]   GO'su olan: {len(meta_go):,}", flush=True)

    sp_meta = pd.read_csv(metadata_path, sep="\t")
    species_list = sp_meta["species"].tolist()
    sp_lineage  = dict(zip(sp_meta["species"], sp_meta["lineage_clade"]))
    sp_wgd_4r   = dict(zip(sp_meta["species"], sp_meta["has_4R_WGD"].astype(bool)))
    sp_wgd_ind  = dict(zip(sp_meta["species"], sp_meta["has_independent_WGD"].astype(bool)))
    sp_outg     = dict(zip(sp_meta["species"], sp_meta["is_outgroup"].astype(bool)))

    non_wgd_species = [s for s in species_list
                       if not sp_wgd_4r.get(s, False)
                       and not sp_wgd_ind.get(s, False)
                       and not sp_outg.get(s, False)]
    all_lineages = sorted(set(sp_meta["lineage_clade"].dropna()))

    # Per-species total protein count (normalization icin)
    sp_total_proteins = meta["species"].value_counts().to_dict()

    # ---- OBO ----
    print(f"[4d] full OBO yukleniyor: {obo_full}", flush=True)
    godag = parse_obo(obo_full)
    print(f"[4d]   {len(godag):,} term", flush=True)

    print(f"[4d] slim OBO yukleniyor: {obo_slim}", flush=True)
    slim_dag = parse_obo(obo_slim)
    all_slim_ids = set(slim_dag.keys())
    print(f"[4d]   {len(all_slim_ids)} slim term", flush=True)

    # Unique GO setini cikar
    all_unique_gos: set[str] = set()
    for v in meta_go["go_combined"]:
        all_unique_gos.update(parse_go_set(v))
    print(f"[4d] {len(all_unique_gos):,} unique GO term map'lenecek", flush=True)

    go_to_slim: dict[str, set[str]] = {}
    ancestor_cache: dict[str, set[str]] = {}
    for i, go in enumerate(all_unique_gos):
        if i % 5000 == 0 and i > 0:
            print(f"[4d]   slim map: {i:,} / {len(all_unique_gos):,}", flush=True)
        slim_anc = map_to_slim(go, godag, all_slim_ids, ancestor_cache)
        if slim_anc:
            go_to_slim[go] = slim_anc

    # ---- INDEX ----
    # slim_id -> Counter({species: protein_count})
    # slim_id -> Counter({pfam: occurrences})
    print("[4d] slim index'leri kuruluyor...", flush=True)
    slim_species_count: dict[str, Counter] = defaultdict(Counter)
    slim_pfam_count:    dict[str, Counter] = defaultdict(Counter)
    slim_total_proteins: Counter = Counter()
    slim_ids_used: set[str] = set()

    for _, r in meta_go.iterrows():
        sp = r["species"]
        gos = parse_go_set(r["go_combined"])
        if not gos:
            continue
        pfams = parse_pfam_set(r["pfam_ids"])

        # Bu protein hangi slim term'lerde temsil ediliyor
        protein_slims: set[str] = set()
        for g in gos:
            protein_slims.update(go_to_slim.get(g, set()))

        for sid in protein_slims:
            slim_species_count[sid][sp] += 1
            slim_total_proteins[sid] += 1
            slim_ids_used.add(sid)
            for pf in pfams:
                slim_pfam_count[sid][pf] += 1

    slim_ids_sorted = sorted(slim_ids_used)
    print(f"[4d] {len(slim_ids_sorted)} slim term kullanildi", flush=True)

    # ---- PER-SLIM ROW ----
    print("[4d] per-slim aggregation...", flush=True)
    rt_total = sp_total_proteins.get("rainbow_trout", 1)
    cs_total = sp_total_proteins.get("chinese_sucker", 1)
    nw_totals = {s: sp_total_proteins.get(s, 1) for s in non_wgd_species}

    rows = []
    for sid in slim_ids_sorted:
        sp_counts = slim_species_count[sid]
        present_species = [s for s, n in sp_counts.items() if n > 0]
        n_present = len(present_species)
        all_counts = [sp_counts.get(s, 0) for s in species_list]
        n_total = sum(all_counts)

        info = slim_dag.get(sid, {})
        row = {
            "slim_id":               sid,
            "slim_name":             info.get("name", ""),
            "namespace":             info.get("namespace", ""),
            "n_proteins_assigned":   n_total,
            "n_species_with":        n_present,
            "pct_species_present":   round(100 * n_present / len(species_list), 2),
            "mean_per_present":      round(sum(all_counts)/n_present, 2) if n_present else 0,
            "max_in_one_species":    max(all_counts) if all_counts else 0,
            "is_universal":          int(n_present == len(species_list)),
        }

        # Per-species
        for sp in species_list:
            row[f"count_{sp}"] = sp_counts.get(sp, 0)

        # WGD imzasi (raw count)
        rt = sp_counts.get("rainbow_trout", 0)
        cs = sp_counts.get("chinese_sucker", 0)
        nw_counts = [sp_counts.get(s, 0) for s in non_wgd_species]
        nw_present = [c for c in nw_counts if c > 0]
        mean_nw = (sum(nw_present)/len(nw_present)) if nw_present else 0.0

        row["count_rainbow_trout"]    = rt
        row["count_chinese_sucker"]   = cs
        row["mean_count_non_wgd"]     = round(mean_nw, 3)
        row["wgd_expansion_score_rt"] = round(rt / mean_nw, 3) if mean_nw > 0 else 0.0
        row["wgd_expansion_score_cs"] = round(cs / mean_nw, 3) if mean_nw > 0 else 0.0

        # Proteome-normalized WGD signal (bu kategori proteome'un % kaci?)
        pct_rt = 100 * rt / rt_total
        pct_cs = 100 * cs / cs_total
        nw_pcts = [100 * sp_counts.get(s, 0)/nw_totals.get(s, 1) for s in non_wgd_species]
        nw_pct_present = [p for p in nw_pcts if p > 0]
        mean_pct_nw = (sum(nw_pct_present)/len(nw_pct_present)) if nw_pct_present else 0.0

        row["pct_proteome_rt"]         = round(pct_rt, 3)
        row["pct_proteome_cs"]         = round(pct_cs, 3)
        row["mean_pct_proteome_nw"]    = round(mean_pct_nw, 3)
        # Eger pct_proteome_rt > mean_pct_proteome_nw ise: kategori RT proteome'unda fazla temsil ediliyor
        row["proteome_shift_rt"] = round(pct_rt - mean_pct_nw, 3)
        row["proteome_shift_cs"] = round(pct_cs - mean_pct_nw, 3)

        # Lineage dagilimi
        lineage_counts: Counter = Counter()
        present_lins: set[str] = set()
        for sp in species_list:
            lin = sp_lineage.get(sp)
            c = sp_counts.get(sp, 0)
            if lin and c > 0:
                lineage_counts[lin] += c
                present_lins.add(lin)
        dom_lin = lineage_counts.most_common(1)[0][0] if lineage_counts else ""
        row["n_lineages_present"]  = len(present_lins)
        row["dominant_lineage"]    = dom_lin
        for lin in all_lineages:
            col = f"pct_in_{re.sub(r'[^A-Za-z0-9]+', '_', lin)}"
            row[col] = round(100 * lineage_counts.get(lin, 0) / n_total, 2) if n_total else 0.0

        # Top associated Pfams
        top_pfams = slim_pfam_count[sid].most_common(3)
        row["top_associated_pfam_1"] = top_pfams[0][0] if len(top_pfams) > 0 else ""
        row["top_associated_pfam_2"] = top_pfams[1][0] if len(top_pfams) > 1 else ""
        row["top_associated_pfam_3"] = top_pfams[2][0] if len(top_pfams) > 2 else ""

        rows.append(row)

    df_out = pd.DataFrame(rows)
    print(f"[4d] final shape: {df_out.shape}", flush=True)

    df_out.to_csv(out_path, sep="\t", index=False)
    print(f"[4d] yazildi: {out_path}", flush=True)

    # ---- QUICK QC ----
    print("\n[4d] === QUICK QC ===")
    print(f"  toplam slim kategori:       {len(df_out):,}")
    print(f"  universal (21/21):          {df_out['is_universal'].sum():,}")
    print(f"  namespace dagilimi:")
    print(df_out["namespace"].value_counts().to_string())
    print()
    print("  En sik 10 fonksiyonel kategori:")
    print(df_out.nlargest(10, "n_proteins_assigned")[
        ["slim_id","slim_name","namespace","n_proteins_assigned","n_species_with"]
    ].to_string(index=False))
    print()
    print("  RT proteome shift en yuksek 10 kategori (% proteome RT - non-wgd):")
    print(df_out.nlargest(10, "proteome_shift_rt")[
        ["slim_id","slim_name","pct_proteome_rt","mean_pct_proteome_nw","proteome_shift_rt"]
    ].to_string(index=False))
    print()
    print("  CS proteome shift en yuksek 10 kategori:")
    print(df_out.nlargest(10, "proteome_shift_cs")[
        ["slim_id","slim_name","pct_proteome_cs","mean_pct_proteome_nw","proteome_shift_cs"]
    ].to_string(index=False))


if __name__ == "__main__":
    main()
