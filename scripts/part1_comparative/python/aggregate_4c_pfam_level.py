#!/usr/bin/env python3
"""
FAZ 4c - Pfam domain-level aggregation (~5-15k unique domain).

Her Pfam icin: tur-bazli sayim, WGD imzasi, lineage dagilimi,
co-occurrence context. Domain-level evolution ve seleksiyon analizinin temeli.

Input:
    $RESULTS/tables/protein_meta/protein_meta_table_v5.tsv.gz
    $RESULTS/tables/species_metadata.tsv

Output:
    $RESULTS/aggregation_tables/4c_pfam_level.tsv
"""

from __future__ import annotations
import os
import re
from pathlib import Path
from collections import Counter, defaultdict
import pandas as pd

PF_RE = re.compile(r"PF\d+")
GO_RE = re.compile(r"GO:\d+")


def parse_pfam_list(value) -> list[str]:
    """Multiplicity korunur (her hit ayri sayilir)."""
    if pd.isna(value) or not value:
        return []
    return PF_RE.findall(str(value))


def parse_pfam_set(value) -> set[str]:
    if pd.isna(value) or not value:
        return set()
    return set(PF_RE.findall(str(value)))


def parse_go_list(value) -> list[str]:
    if pd.isna(value) or not value:
        return []
    return GO_RE.findall(str(value))


def main() -> None:
    results = Path(os.environ.get("RESULTS", "results"))

    meta_path     = results / "tables/protein_meta/protein_meta_table_v5.tsv.gz"
    metadata_path = results / "tables/species_metadata.tsv"
    out_dir       = results / "aggregation_tables"
    out_path      = out_dir / "4c_pfam_level.tsv"
    out_dir.mkdir(parents=True, exist_ok=True)

    cols_needed = [
        "protein_id", "species", "pfam_ids", "go_combined",
        "is_hypothetical_or_uncharacterized", "confidence_tier",
    ]
    print(f"[4c] meta yukleniyor: {meta_path}", flush=True)
    meta = pd.read_csv(meta_path, sep="\t", usecols=cols_needed, low_memory=False)
    print(f"[4c]   {len(meta):,} protein", flush=True)

    if meta["is_hypothetical_or_uncharacterized"].dtype == "object":
        meta["is_hypothetical_or_uncharacterized"] = (
            meta["is_hypothetical_or_uncharacterized"].astype(str).str.lower()
            .isin(["true", "1", "yes"])
        )
    meta["confidence_tier"] = pd.to_numeric(meta["confidence_tier"], errors="coerce")

    # Sadece Pfam'i olan proteinleri al
    has_pfam_mask = meta["pfam_ids"].notna() & (meta["pfam_ids"].astype(str).str.strip() != "")
    meta_pf = meta[has_pfam_mask].copy()
    print(f"[4c]   Pfam'i olan: {len(meta_pf):,}", flush=True)

    # Species metadata
    sp_meta = pd.read_csv(metadata_path, sep="\t")
    species_list = sp_meta["species"].tolist()
    sp_lineage  = dict(zip(sp_meta["species"], sp_meta["lineage_clade"]))
    sp_wgd_4r   = dict(zip(sp_meta["species"], sp_meta["has_4R_WGD"].astype(bool)))
    sp_wgd_ind  = dict(zip(sp_meta["species"], sp_meta["has_independent_WGD"].astype(bool)))
    sp_outg     = dict(zip(sp_meta["species"], sp_meta["is_outgroup"].astype(bool)))

    wgd_species = [s for s in species_list
                   if sp_wgd_4r.get(s, False) or sp_wgd_ind.get(s, False)]
    non_wgd_species = [s for s in species_list
                       if not sp_wgd_4r.get(s, False)
                       and not sp_wgd_ind.get(s, False)
                       and not sp_outg.get(s, False)]
    all_lineages = sorted(set(sp_meta["lineage_clade"].dropna()))
    print(f"[4c] WGD turleri: {wgd_species}", flush=True)
    print(f"[4c] non-WGD ({len(non_wgd_species)}): teleostlar", flush=True)
    print(f"[4c] {len(all_lineages)} lineage", flush=True)

    # ---- INDEX BUILDING ----
    # pfam -> {species -> count}
    # pfam -> {host_protein_set}
    # pfam -> Counter of co-occurring pfams
    # pfam -> Counter of associated GO
    # pfam -> [confidence_tiers], [hypo_flags]
    print("[4c] pfam index'leri kuruluyor...", flush=True)

    pfam_species_count: dict[str, Counter] = defaultdict(Counter)
    pfam_protein_set:   dict[str, set]     = defaultdict(set)
    pfam_cooccur:       dict[str, Counter] = defaultdict(Counter)
    pfam_assoc_go:      dict[str, Counter] = defaultdict(Counter)
    pfam_host_tiers:    dict[str, list]    = defaultdict(list)
    pfam_host_hypo:     dict[str, int]     = defaultdict(int)
    pfam_host_count:    dict[str, int]     = defaultdict(int)

    n_processed = 0
    for _, r in meta_pf.iterrows():
        sp     = r["species"]
        pid    = r["protein_id"]
        pf_hits = parse_pfam_list(r["pfam_ids"])  # multiplicity dahil
        if not pf_hits:
            continue
        pf_set = set(pf_hits)
        gos    = parse_go_list(r["go_combined"])
        tier   = r["confidence_tier"]
        hypo   = bool(r["is_hypothetical_or_uncharacterized"])

        for pf in pf_hits:
            pfam_species_count[pf][sp] += 1

        for pf in pf_set:
            pfam_protein_set[pf].add(pid)
            pfam_host_count[pf] += 1
            if hypo:
                pfam_host_hypo[pf] += 1
            if tier is not None and not pd.isna(tier):
                pfam_host_tiers[pf].append(float(tier))
            for other in pf_set:
                if other != pf:
                    pfam_cooccur[pf][other] += 1
            for g in gos:
                pfam_assoc_go[pf][g] += 1

        n_processed += 1
        if n_processed % 50000 == 0:
            print(f"[4c]   {n_processed:,} protein islendi, {len(pfam_species_count):,} unique pfam",
                  flush=True)

    all_pfams = sorted(pfam_species_count.keys())
    print(f"[4c] toplam unique Pfam: {len(all_pfams):,}", flush=True)

    # ---- PER-PFAM ROW ----
    print("[4c] per-pfam aggregation...", flush=True)
    rows = []
    for i, pf in enumerate(all_pfams):
        sp_counts = pfam_species_count[pf]
        present_species = [s for s, n in sp_counts.items() if n > 0]
        n_present = len(present_species)
        all_counts = [sp_counts.get(s, 0) for s in species_list]
        n_total_hits = sum(all_counts)
        present_counts = [c for c in all_counts if c > 0]

        row = {
            "pfam_id":                 pf,
            "n_total_occurrences":     n_total_hits,
            "n_proteins_with_pfam":    pfam_host_count[pf],
            "n_species_present":       n_present,
            "pct_species_present":     round(100 * n_present / len(species_list), 2),
            "mean_count_per_present":  round(sum(present_counts) / n_present, 3) if n_present else 0,
            "median_count_per_present": sorted(present_counts)[len(present_counts)//2] if present_counts else 0,
            "max_in_one_species":      max(all_counts) if all_counts else 0,
            "is_universal":            int(n_present == len(species_list)),
            "is_species_specific":     int(n_present == 1),
        }

        # Per-species
        for sp in species_list:
            row[f"count_{sp}"] = sp_counts.get(sp, 0)

        # WGD imzasi
        rt = sp_counts.get("rainbow_trout", 0)
        cs = sp_counts.get("chinese_sucker", 0)
        nw_counts = [sp_counts.get(s, 0) for s in non_wgd_species]
        nw_present = [c for c in nw_counts if c > 0]
        mean_nw = (sum(nw_present) / len(nw_present)) if nw_present else 0.0

        row["count_rainbow_trout"]    = rt
        row["count_chinese_sucker"]   = cs
        row["mean_count_non_wgd"]     = round(mean_nw, 3)
        row["wgd_expansion_score_rt"] = round(rt / mean_nw, 3) if mean_nw > 0 else 0.0
        row["wgd_expansion_score_cs"] = round(cs / mean_nw, 3) if mean_nw > 0 else 0.0

        # Lineage dagilimi (toplam hit'lere gore)
        lineage_hits: Counter = Counter()
        present_lins: set[str] = set()
        for sp in species_list:
            lin = sp_lineage.get(sp)
            c = sp_counts.get(sp, 0)
            if lin and c > 0:
                lineage_hits[lin] += c
                present_lins.add(lin)
        dom_lin = lineage_hits.most_common(1)[0][0] if lineage_hits else ""
        row["n_lineages_present"]  = len(present_lins)
        row["dominant_lineage"]    = dom_lin
        row["is_lineage_specific"] = int(len(present_lins) == 1)
        for lin in all_lineages:
            col = f"pct_in_{re.sub(r'[^A-Za-z0-9]+', '_', lin)}"
            row[col] = round(100 * lineage_hits.get(lin, 0) / n_total_hits, 2) if n_total_hits else 0.0

        # Co-occurrence
        top_co = pfam_cooccur[pf].most_common(3)
        row["top_co_pfam_1"] = top_co[0][0] if len(top_co) > 0 else ""
        row["top_co_pfam_2"] = top_co[1][0] if len(top_co) > 1 else ""
        row["top_co_pfam_3"] = top_co[2][0] if len(top_co) > 2 else ""

        # Associated GO
        top_go = pfam_assoc_go[pf].most_common(3)
        row["top_associated_go_1"] = top_go[0][0] if len(top_go) > 0 else ""
        row["top_associated_go_2"] = top_go[1][0] if len(top_go) > 1 else ""
        row["top_associated_go_3"] = top_go[2][0] if len(top_go) > 2 else ""

        # Kalite proxy
        tiers = pfam_host_tiers[pf]
        row["mean_confidence_tier_hosts"] = round(sum(tiers)/len(tiers), 3) if tiers else None
        row["pct_hypothetical_hosts"]     = round(
            100 * pfam_host_hypo[pf] / pfam_host_count[pf], 2
        ) if pfam_host_count[pf] else 0.0

        rows.append(row)

        if (i+1) % 2000 == 0:
            print(f"[4c]   {i+1:,} / {len(all_pfams):,} pfam islendi", flush=True)

    df_out = pd.DataFrame(rows)
    print(f"[4c] final shape: {df_out.shape}", flush=True)

    df_out.to_csv(out_path, sep="\t", index=False)
    print(f"[4c] yazildi: {out_path}", flush=True)

    # ---- QUICK QC ----
    print("\n[4c] === QUICK QC ===")
    print(f"  toplam Pfam:                {len(df_out):,}")
    print(f"  universal (21/21):          {df_out['is_universal'].sum():,}")
    print(f"  species-specific:           {df_out['is_species_specific'].sum():,}")
    print(f"  lineage-specific:           {df_out['is_lineage_specific'].sum():,}")
    print(f"  RT expansion >2x non-wgd:   {(df_out['wgd_expansion_score_rt'] > 2.0).sum():,}")
    print(f"  CS expansion >2x non-wgd:   {(df_out['wgd_expansion_score_cs'] > 2.0).sum():,}")
    print()
    print("  En sik 10 Pfam (n_total_occurrences):")
    print(df_out.nlargest(10, "n_total_occurrences")[
        ["pfam_id","n_total_occurrences","n_species_present","dominant_lineage"]
    ].to_string(index=False))
    print()
    print("  En cok RT-expanded 10 Pfam:")
    print(df_out.nlargest(10, "wgd_expansion_score_rt")[
        ["pfam_id","count_rainbow_trout","mean_count_non_wgd","wgd_expansion_score_rt"]
    ].to_string(index=False))


if __name__ == "__main__":
    main()
