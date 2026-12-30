#!/usr/bin/env python3
"""Step 0. Inspect inputs and stop if the match checks fail."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd

import common

ASSUMPTIONS = """
AÇIK SORU / assumptions used by later steps:
- length and seq_hash ignore a trailing '*'; other nonstandard residues become X.
- 80/10/10 is two GroupShuffleSplit steps on HOGs.
- ReduceLROnPlateau follows val loss; early stopping follows mean val micro-AUPRC.
- empty product is not a named dark family; Jaccard(empty, empty) = 1.
- k-NN neighbours are restricted to mask=1 rows; weight = max(cosine, 0).
- one global Fmax threshold is shared by both heads.
- k-NN P>=0.80 thresholds are fit on val and stored beside the MLP thresholds.
- tool-flag columns are kept on the index because step 9 stratifies on them.
- AUPRC uses scores recomputed from the saved model, not the sparse call lists.
- AÇIK SORU: the spec pins fair-esm==0.4.0, but that release (2021) has no
  esm2_t33_650M_UR50D. The named loader shipped in fair-esm 2.0.0. The cluster
  blocks outbound downloads, and the project env already has fair-esm 2.0.0
  plus torch 2.6+cu124. That loader and those weights are what this run uses.
""".strip()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    common.ensure_dirs(cfg)
    common.set_seeds(int(cfg["seed"]))
    log = common.get_logger("00_inspect", cfg["paths"]["logs"] / "00_inspect.log")
    log.info(ASSUMPTIONS)
    data = cfg["paths"]["data"]
    meta_path = data / "tables" / "protein_meta_table_v6.tsv.gz"
    preview = pd.read_csv(meta_path, sep="\t", nrows=5, dtype=str, keep_default_na=False)
    columns = preview.columns.tolist()
    log.info("meta columns (%d): %s", len(columns), ", ".join(columns))
    log.info("meta first 5 rows:\n%s", preview.to_string(index=False))
    missing = [col for col in common.REQUIRED_META_COLUMNS if col not in columns]
    if missing:
        log.error("STOP missing required columns: %s", missing)
        raise SystemExit(1)
    log.info("all required meta columns are present")
    for column in ("pfam_ids", "go_combined"):
        log.info("first 10 raw %s values: %s", column, preview[column].tolist())
    sample = pd.read_csv(meta_path, sep="\t", usecols=["pfam_ids", "go_combined"], dtype=str, nrows=20000)
    for column in ("pfam_ids", "go_combined"):
        nonempty = sample[column].fillna("").astype(str)
        nonempty = nonempty[~nonempty.str.strip().isin({"", "nan", "None", "-"})].head(10)
        log.info("first non-empty %s examples (%d): %s", column, len(nonempty), nonempty.tolist())

    species = common.species_from_fasta(data)
    fasta_ids: dict[str, list[str]] = {}
    all_fasta: set[str] = set()
    replaced = 0
    residues = 0
    for name in species:
        ids, seqs = common.load_species_fasta(data / "proteins_canonical" / f"{name}.fa")
        fasta_ids[name] = ids
        all_fasta.update(ids)
        for seq in seqs:
            residues += common.protein_length(seq)
            replaced += common.n_replaced_residues(seq)
        log.info("fasta %s proteins=%d", name, len(ids))
    log.info("fasta total proteins=%d species=%d", sum(len(v) for v in fasta_ids.values()), len(species))
    log.info("nonstandard residues replaced by X: %d of %d (%.4f)", replaced, residues, replaced / residues if residues else 0)

    meta = common.read_meta(meta_path, ["protein_id", "species"])
    meta = meta.dropna(subset=["protein_id"])
    log.info("meta rows=%d unique protein_id=%d", len(meta), meta["protein_id"].nunique())
    by_species = {name: set(group["protein_id"]) for name, group in meta.groupby("species")}
    failed = False
    exempt = set(cfg["inspect"]["exempt_species"])
    min_match = float(cfg["inspect"]["min_fasta_meta_match"])
    for name in species:
        ids = fasta_ids[name]
        known = by_species.get(name, set())
        matched = sum(protein_id in known for protein_id in ids)
        rate = matched / len(ids) if ids else 0.0
        log.info("fasta-meta match %s = %.4f (%d/%d)", name, rate, matched, len(ids))
        if name not in exempt and rate < min_match:
            log.error("STOP %s match %.4f < %.4f", name, rate, min_match)
            failed = True
    if not failed:
        log.info("fasta-meta match passed (exempt: %s)", sorted(exempt))

    hog_map = common.load_hog_map(data / "orthofinder" / "N0.tsv")
    n0_ids = list(hog_map)
    in_fasta = sum(protein_id in all_fasta for protein_id in n0_ids)
    rate_n0 = in_fasta / len(n0_ids) if n0_ids else 0.0
    fasta_in_n0 = sum(protein_id in hog_map for protein_id in all_fasta) / len(all_fasta)
    log.info("N0 ids=%d fraction found in FASTA=%.4f", len(n0_ids), rate_n0)
    log.info("FASTA ids fraction found in N0=%.4f (reported, not the stop rule)", fasta_in_n0)
    min_n0 = float(cfg["inspect"]["min_n0_fasta_match"])
    if rate_n0 < min_n0:
        log.error("STOP N0-in-FASTA match %.4f < %.4f", rate_n0, min_n0)
        failed = True
    else:
        log.info("N0 match passed")
    common.record_step(
        cfg,
        "00_inspect",
        {
            "n_proteins": sum(len(v) for v in fasta_ids.values()),
            "n_species": len(species),
            "n0_in_fasta": rate_n0,
            "fasta_in_n0": fasta_in_n0,
            "nonstandard_residues": replaced,
            "passed": not failed,
        },
    )
    if failed:
        raise SystemExit(1)
    log.info("inspect passed")


if __name__ == "__main__":
    main()
