#!/usr/bin/env python3
"""
FAZ 4b - Orthogroup-level aggregation table (~24,000 satir).

Her OG icin: boyut, copy distribution, lineage spread, WGD imzasi,
fonksiyon konsensusu. CAFE5 ve gene family evolution analizinin temeli.

Input:
    $RESULTS/orthofinder/run/output/Results_*/Phylogenetic_Hierarchical_Orthogroups/N0.tsv
    $RESULTS/tables/protein_meta/protein_meta_table_v6.tsv.gz
    $RESULTS/tables/species_metadata.tsv

Output:
    $RESULTS/aggregation_tables/4b_orthogroup_level.tsv
"""

from __future__ import annotations
import os
import re
from pathlib import Path
from collections import Counter, defaultdict
import pandas as pd

GO_RE = re.compile(r"GO:\d+")
PF_RE = re.compile(r"PF\d+")


def parse_pfam_set(value) -> set[str]:
    if pd.isna(value) or not value:
        return set()
    return set(PF_RE.findall(str(value)))


def parse_go_set(value) -> set[str]:
    if pd.isna(value) or not value:
        return set()
    return set(GO_RE.findall(str(value)))


def parse_member_cell(cell) -> list[str]:
    """N0.tsv hucresinde virgul/bosluk ayirma."""
    if pd.isna(cell) or not cell:
        return []
    return [x.strip() for x in re.split(r"[,;\s]+", str(cell)) if x.strip()]


def main() -> None:
    results = Path(os.environ.get("RESULTS", "results"))

    # ---- N0.tsv bul ----
    n0_glob = list(results.glob(
        "orthofinder/run/output/Results_*/Phylogenetic_Hierarchical_Orthogroups/N0.tsv"
    ))
    if not n0_glob:
        # Fallback: basic Orthogroups.tsv
        n0_glob = list(results.glob(
            "orthofinder/run/output/Results_*/Orthogroups/Orthogroups.tsv"
        ))
        if not n0_glob:
            raise FileNotFoundError("N0.tsv veya Orthogroups.tsv bulunamadi")
        print(f"[4b] WARN: N0 yok, fallback: {n0_glob[0]}", flush=True)
    n0_path = n0_glob[0]
    print(f"[4b] yukleniyor: {n0_path}", flush=True)

    meta_path     = results / "tables/protein_meta/protein_meta_table_v6.tsv.gz"
    metadata_path = results / "tables/species_metadata.tsv"
    out_dir       = results / "aggregation_tables"
    out_path      = out_dir / "4b_orthogroup_level.tsv"
    out_dir.mkdir(parents=True, exist_ok=True)

    # ---- LOAD ----
    n0 = pd.read_csv(n0_path, sep="\t", dtype=str, low_memory=False)
    print(f"[4b] {len(n0):,} HOG yuklendi", flush=True)

    # HOG kolonu ile tur kolonlarini ayir
    id_col = "HOG" if "HOG" in n0.columns else n0.columns[0]
    meta_skip = {"HOG", "OG", "Gene Tree Parent Clade"}
    species_cols = [c for c in n0.columns if c not in meta_skip]
    print(f"[4b] {len(species_cols)} tur kolonu: {species_cols[:3]} ...", flush=True)

    # Protein meta (sadece gerekli kolonlar)
    cols_needed = [
        "protein_id", "species", "pfam_ids", "go_combined",
        "is_hypothetical_or_uncharacterized", "confidence_tier",
    ]
    print(f"[4b] meta yukleniyor: {meta_path}", flush=True)
    meta = pd.read_csv(meta_path, sep="\t", usecols=cols_needed, low_memory=False)
    print(f"[4b]   {len(meta):,} protein", flush=True)

    # bool normalize
    if meta["is_hypothetical_or_uncharacterized"].dtype == "object":
        meta["is_hypothetical_or_uncharacterized"] = (
            meta["is_hypothetical_or_uncharacterized"].astype(str).str.lower()
            .isin(["true", "1", "yes"])
        )
    meta["confidence_tier"] = pd.to_numeric(meta["confidence_tier"], errors="coerce")

    # protein_id -> {pfam_set, go_set, hypo, tier}
    print("[4b] protein -> annotation index yapiliyor...", flush=True)
    prot_info: dict[str, dict] = {}
    for _, r in meta.iterrows():
        prot_info[r["protein_id"]] = {
            "pfam": parse_pfam_set(r["pfam_ids"]),
            "go":   parse_go_set(r["go_combined"]),
            "hypo": bool(r["is_hypothetical_or_uncharacterized"]),
            "tier": r["confidence_tier"],
        }

    # Species metadata
    sp_meta = pd.read_csv(metadata_path, sep="\t")
    sp_lineage  = dict(zip(sp_meta["species"], sp_meta["lineage_clade"]))
    sp_wgd_4r   = dict(zip(sp_meta["species"], sp_meta["has_4R_WGD"].astype(bool)))
    sp_wgd_ind  = dict(zip(sp_meta["species"], sp_meta["has_independent_WGD"].astype(bool)))
    sp_outg     = dict(zip(sp_meta["species"], sp_meta["is_outgroup"].astype(bool)))

    # WGD ve non-WGD tur listeleri (outgroup haric, sadece teleostlar)
    wgd_species = [s for s in species_cols
                   if sp_wgd_4r.get(s, False) or sp_wgd_ind.get(s, False)]
    non_wgd_species = [s for s in species_cols
                       if not sp_wgd_4r.get(s, False)
                       and not sp_wgd_ind.get(s, False)
                       and not sp_outg.get(s, False)]
    print(f"[4b] WGD turleri: {wgd_species}", flush=True)
    print(f"[4b] non-WGD teleost ({len(non_wgd_species)}): {non_wgd_species[:3]} ...", flush=True)

    # Lineage listesi
    all_lineages = sorted(set(sp_meta["lineage_clade"].dropna()))
    print(f"[4b] {len(all_lineages)} lineage: {all_lineages}", flush=True)

    # ---- PER-OG AGGREGATION ----
    print("[4b] per-OG aggregation basliyor...", flush=True)
    rows = []
    n_total = len(n0)
    for i, r in n0.iterrows():
        og_id = r[id_col]

        # Per-species protein listeleri
        sp_proteins: dict[str, list[str]] = {}
        sp_copies: dict[str, int] = {}
        all_members: list[str] = []
        for sp in species_cols:
            members = parse_member_cell(r[sp])
            sp_proteins[sp] = members
            sp_copies[sp] = len(members)
            all_members.extend(members)

        n_total_prot = len(all_members)
        if n_total_prot == 0:
            continue

        present_species = [s for s, n in sp_copies.items() if n > 0]
        n_present = len(present_species)
        copies_list = [sp_copies[s] for s in present_species]

        # Base size & distribution
        row = {
            "orthogroup_id":        og_id,
            "og_size_total":        n_total_prot,
            "n_species_present":    n_present,
            "pct_species_present":  round(100 * n_present / len(species_cols), 2),
            "mean_copies":          round(sum(copies_list) / n_present, 3),
            "median_copies":        sorted(copies_list)[len(copies_list)//2],
            "max_copies":           max(copies_list),
            "is_universal":         int(n_present == len(species_cols)),
            "is_single_copy_universal": int(n_present == len(species_cols) and max(copies_list) == 1),
            "is_singleton":         int(n_total_prot == 1),
            "is_species_specific":  int(n_present == 1),
        }

        # Per-species copy counts
        for sp in species_cols:
            row[f"copies_{sp}"] = sp_copies[sp]

        # WGD signal
        rt_copies = sp_copies.get("rainbow_trout", 0)
        cs_copies = sp_copies.get("chinese_sucker", 0)
        non_wgd_copies = [sp_copies[s] for s in non_wgd_species]
        present_non_wgd = [c for c in non_wgd_copies if c > 0]
        mean_non_wgd = (sum(present_non_wgd) / len(present_non_wgd)) if present_non_wgd else 0.0

        row["copies_in_rainbow_trout"]  = rt_copies
        row["copies_in_chinese_sucker"] = cs_copies
        row["mean_copies_non_wgd"]      = round(mean_non_wgd, 3)
        row["wgd_retention_score_rt"]   = round(rt_copies / mean_non_wgd, 3) if mean_non_wgd > 0 else 0.0
        row["wgd_retention_score_cs"]   = round(cs_copies / mean_non_wgd, 3) if mean_non_wgd > 0 else 0.0
        # 4R retention isareti: rainbow_trout 2 kopya, non-wgd 1 kopya (klasik Ss4R imzasi)
        row["is_4R_retained_pair"]      = int(rt_copies == 2 and round(mean_non_wgd) == 1)
        row["is_cs_retained_pair"]      = int(cs_copies == 2 and round(mean_non_wgd) == 1)

        # Lineage distribution
        lineage_protein_counts: Counter = Counter()
        present_lineages: set[str] = set()
        for sp, members in sp_proteins.items():
            lin = sp_lineage.get(sp)
            if lin and members:
                lineage_protein_counts[lin] += len(members)
                present_lineages.add(lin)

        if lineage_protein_counts:
            dom_lin, _ = lineage_protein_counts.most_common(1)[0]
        else:
            dom_lin = ""
        row["n_lineages_present"]   = len(present_lineages)
        row["dominant_lineage"]     = dom_lin
        row["is_lineage_specific"]  = int(len(present_lineages) == 1)
        for lin in all_lineages:
            col = f"pct_in_{re.sub(r'[^A-Za-z0-9]+', '_', lin)}"
            row[col] = round(100 * lineage_protein_counts.get(lin, 0) / n_total_prot, 2)

        # Function consensus
        all_pfams: Counter = Counter()
        all_gos: Counter   = Counter()
        n_hypo = 0
        tiers: list[float] = []
        n_with_pfam = 0
        for pid in all_members:
            info = prot_info.get(pid)
            if info is None:
                continue
            if info["pfam"]:
                all_pfams.update(info["pfam"])
                n_with_pfam += 1
            if info["go"]:
                all_gos.update(info["go"])
            if info["hypo"]:
                n_hypo += 1
            if info["tier"] is not None and not pd.isna(info["tier"]):
                tiers.append(float(info["tier"]))

        if all_pfams:
            top_pfam, top_pfam_n = all_pfams.most_common(1)[0]
            row["consensus_pfam"]      = top_pfam
            row["pfam_consistency_pct"] = round(100 * top_pfam_n / n_total_prot, 2)
        else:
            row["consensus_pfam"]      = ""
            row["pfam_consistency_pct"] = 0.0
        row["n_unique_pfams"] = len(all_pfams)
        row["pct_with_pfam"]  = round(100 * n_with_pfam / n_total_prot, 2)

        # Top 3 GO term
        top_gos = [g for g, _ in all_gos.most_common(3)]
        row["consensus_top_go"]  = top_gos[0] if len(top_gos) > 0 else ""
        row["consensus_top3_go"] = ",".join(top_gos)
        row["n_unique_gos"]      = len(all_gos)

        # Quality
        row["pct_hypothetical"]    = round(100 * n_hypo / n_total_prot, 2)
        row["mean_confidence_tier"] = round(sum(tiers) / len(tiers), 3) if tiers else None

        rows.append(row)

        if (i+1) % 2000 == 0:
            print(f"[4b]   {i+1:,} / {n_total:,}", flush=True)

    print(f"[4b] {len(rows):,} OG islendi", flush=True)
    df_out = pd.DataFrame(rows)
    print(f"[4b] final shape: {df_out.shape}", flush=True)

    df_out.to_csv(out_path, sep="\t", index=False)
    print(f"[4b] yazildi: {out_path}", flush=True)

    # ---- QUICK QC ----
    print("\n[4b] === QUICK QC ===")
    print(f"  toplam OG:                 {len(df_out):,}")
    print(f"  universal (21/21):         {df_out['is_universal'].sum():,}")
    print(f"  single-copy universal:     {df_out['is_single_copy_universal'].sum():,}")
    print(f"  singleton:                 {df_out['is_singleton'].sum():,}")
    print(f"  species-specific:          {df_out['is_species_specific'].sum():,}")
    print(f"  lineage-specific:          {df_out['is_lineage_specific'].sum():,}")
    print(f"  4R-retained pair (rt=2):   {df_out['is_4R_retained_pair'].sum():,}")
    print(f"  cs-retained pair (cs=2):   {df_out['is_cs_retained_pair'].sum():,}")
    print()
    print("  dominant_lineage distribution:")
    print(df_out["dominant_lineage"].value_counts().head(10).to_string())


if __name__ == "__main__":
    main()
