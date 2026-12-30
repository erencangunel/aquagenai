#!/usr/bin/env python3
"""Step 1. Build the canonical protein index and the tool-coverage rows."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd

import common


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    common.ensure_dirs(cfg)
    common.set_seeds(int(cfg["seed"]))
    log = common.get_logger("01_build_index", cfg["paths"]["logs"] / "01_build_index.log")
    data = cfg["paths"]["data"]
    species = common.species_from_fasta(data)

    rows = []
    for name in species:
        ids, seqs = common.load_species_fasta(data / "proteins_canonical" / f"{name}.fa")
        for protein_id, seq in zip(ids, seqs):
            rows.append(
                {
                    "protein_id": protein_id,
                    "species": name,
                    "length": common.protein_length(seq),
                    "seq_hash": common.seq_hash(seq),
                }
            )
    proteins = pd.DataFrame(rows)
    log.info("canonical proteins=%d", len(proteins))
    if proteins["protein_id"].duplicated().any():
        n_dup = int(proteins["protein_id"].duplicated().sum())
        log.warning("duplicate protein_id across FASTA files: %d; keeping the first", n_dup)
        proteins = proteins.drop_duplicates("protein_id", keep="first")

    meta_cols = ["protein_id", "species", "product", "go_combined", "has_eggnog", "has_diamond", "has_interpro"]
    meta_cols += common.MEMBER_DB_COLUMNS
    meta = common.read_meta(data / "tables" / "protein_meta_table_v6.tsv.gz", meta_cols)
    before = len(meta)
    meta = meta.drop_duplicates("protein_id", keep="first")
    log.info("meta rows kept=%d dropped_duplicate_ids=%d", len(meta), before - len(meta))
    meta = meta.rename(columns={"species": "meta_species"})
    merged = proteins.merge(meta, on="protein_id", how="left", indicator=True)
    in_meta = merged["_merge"].eq("both")
    log.info("canonical proteins in meta=%d missing=%d", int(in_meta.sum()), int((~in_meta).sum()))
    species_mismatch = in_meta & merged["meta_species"].notna() & (merged["meta_species"] != merged["species"])
    log.info("species mismatches between FASTA filename and meta=%d", int(species_mismatch.sum()))

    for column in ("has_eggnog", "has_diamond", "has_interpro"):
        merged[column] = common.parse_bool_series(merged[column].where(in_meta, "False"))
    member_hit = pd.Series(False, index=merged.index)
    for column in common.MEMBER_DB_COLUMNS:
        member_hit = member_hit | merged[column].map(common.nonempty_member).fillna(False)
    merged["has_real_interpro"] = member_hit & in_meta
    merged["n_tools"] = (
        merged["has_eggnog"].astype(int) + merged["has_diamond"].astype(int) + merged["has_interpro"].astype(int)
    )
    merged["set"] = "unannotated"
    merged.loc[in_meta & (merged["n_tools"] == 3), "set"] = "consensus"
    merged.loc[in_meta & merged["n_tools"].isin([1, 2]), "set"] = "partial"
    merged.loc[in_meta & (merged["n_tools"] == 0), "set"] = "none"
    merged["dark_strict"] = in_meta & ~merged["has_eggnog"] & ~merged["has_diamond"] & ~merged["has_real_interpro"]
    merged["go_raw"] = merged["go_combined"].map(lambda value: common.parse_ids(value, common.GO_RE))
    merged["pfam_raw"] = merged["pfam_ids"].map(lambda value: common.parse_ids(value, common.PFAM_RE))
    merged["product"] = merged["product"].where(in_meta, "").fillna("").astype(str)

    hog_map = common.load_hog_map(data / "orthofinder" / "N0.tsv")
    merged["hog"] = merged["protein_id"].map(hog_map)
    missing_hog = merged["hog"].isna() | merged["hog"].eq("")
    merged.loc[missing_hog, "hog"] = "singleton_" + merged.loc[missing_hog, "protein_id"]
    log.info("proteins without an N0 HOG (singleton group)=%d", int(missing_hog.sum()))

    dark = pd.read_csv(
        data / "dark_proteome" / "dark_proteins.tsv.gz",
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    dark = dark.drop_duplicates("protein_id", keep="first")
    dark_tier = dict(zip(dark["protein_id"], dark["tier"]))
    merged["in_dark7852"] = merged["protein_id"].isin(set(dark["protein_id"]))
    merged["dark_tier"] = merged["protein_id"].map(dark_tier).fillna("")
    log.info("canonical proteins in dark_proteins.tsv.gz=%d (file rows=%d)", int(merged["in_dark7852"].sum()), len(dark))
    n_strict = int(merged["dark_strict"].sum())
    n_dark = int(merged["in_dark7852"].sum())
    file_n = len(dark)
    delta = abs(n_strict - file_n) / file_n if file_n else float("nan")
    log.info("dark_strict=%d dark_file=%d in_index=%d relative_count_diff=%.4f", n_strict, file_n, n_dark, delta)
    if delta > 0.01:
        log.warning("UYARI dark_strict count differs from 7852-file by more than 1%%")
    both = set(merged.loc[merged["dark_strict"], "protein_id"]) & set(dark["protein_id"])
    union = set(merged.loc[merged["dark_strict"], "protein_id"]) | set(dark["protein_id"])
    log.info("dark_strict vs file Jaccard=%.4f", len(both) / len(union) if union else float("nan"))

    counts = merged["set"].value_counts()
    total = len(merged)
    for name in ("consensus", "partial", "none", "unannotated"):
        n = int(counts.get(name, 0))
        log.info("set %s = %d (%.2f%%)", name, n, 100.0 * n / total)

    scope_all = pd.Series(True, index=merged.index)
    scope_excl = merged["species"] != "spotted_gar"
    # Tool rates use proteins that have a meta row. Unannotated proteins have no flags.
    annotated = merged["set"] != "unannotated"

    def row(row_id: str, description: str, positive: pd.Series) -> dict:
        def pack(mask: pd.Series) -> tuple[int, int, float]:
            denominator = int(mask.sum())
            hits = int((positive & mask).sum())
            return hits, denominator, (hits / denominator if denominator else float("nan"))

        hit_x, den_x, frac_x = pack(annotated & scope_excl)
        hit_i, den_i, frac_i = pack(annotated & scope_all)
        log.info(
            "coverage %s excl_gar=%.4f (%d/%d) incl_gar=%.4f (%d/%d)",
            row_id,
            frac_x,
            hit_x,
            den_x,
            frac_i,
            hit_i,
            den_i,
        )
        return {
            "row_id": row_id,
            "description": description,
            "n_pos_excl_gar": hit_x,
            "n_den_excl_gar": den_x,
            "frac_excl_gar": frac_x,
            "n_pos_incl_gar": hit_i,
            "n_den_incl_gar": den_i,
            "frac_incl_gar": frac_i,
        }

    coverage = pd.DataFrame(
        [
            row("interpro", "InterProScan", merged["has_interpro"]),
            row("eggnog", "eggNOG", merged["has_eggnog"]),
            row("diamond", "DIAMOND", merged["has_diamond"]),
            row("all_three", "all three tools", merged["n_tools"].eq(3)),
            row("none", "none of the three tools", merged["n_tools"].eq(0) & annotated),
        ]
    )
    coverage_path = cfg["paths"]["results"] / "coverage_table.tsv"
    coverage.to_csv(coverage_path, sep="\t", index=False)
    log.info("wrote %s", coverage_path)

    out = merged[
        [
            "protein_id",
            "species",
            "length",
            "seq_hash",
            "set",
            "dark_strict",
            "in_dark7852",
            "dark_tier",
            "hog",
            "go_raw",
            "pfam_raw",
            "product",
            "has_eggnog",
            "has_diamond",
            "has_interpro",
            "has_real_interpro",
            "n_tools",
        ]
    ].reset_index(drop=True)
    index_path = cfg["paths"]["work"] / "index" / "proteins.parquet"
    out.to_parquet(index_path, index=False)
    log.info("wrote %s rows=%d", index_path, len(out))
    common.record_step(
        cfg,
        "01_build_index",
        {
            "n_proteins": int(len(out)),
            "set_counts": {name: int(counts.get(name, 0)) for name in ("consensus", "partial", "none", "unannotated")},
            "dark_strict": n_strict,
            "dark_file": file_n,
            "dark_in_index": n_dark,
            "dark_count_relative_diff": delta,
        },
    )


if __name__ == "__main__":
    main()
