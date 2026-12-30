"""Step 18. Score every species with a locked Phase 2 model. ESM-2 is not rerun."""

from __future__ import annotations

import argparse
import json
import sys

import numpy as np
import pandas as pd
import torch

import common
import dataio
import infer
from metrics import apply_term_thresholds


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--model", required=True)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--species", default=None)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    log = common.get_logger("18_predict", cfg["paths"]["logs"] / f"18_{args.model}.log")
    lock = json.loads((cfg["paths"]["work"] / "models" / "locked_selection.json").read_text())
    if not lock.get("thresholds_locked_before_test"):
        log.error("thresholds are not locked")
        sys.exit(1)
    lam = 0.0 if args.model == "P2_semantic_BCE" else float(lock["lambda"])
    run = dataio.run_dir(cfg, args.model, args.seed, lam)
    thresholds = json.loads((run / "thresholds.json").read_text())
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    net, state, text = infer.load_checkpoint(run / "best.pt", device)
    if state["go_terms"] != dataio.load_terms(cfg):
        log.error("checkpoint vocabulary differs from the fixed GO list")
        sys.exit(1)
    terms = state["go_terms"]
    mean, std = dataio.load_scaler(cfg)
    proteins = dataio.load_proteins(cfg)
    species_list = sorted(proteins["species"].unique())
    if args.species:
        species_list = [args.species]
    phase1_preds = {path.stem: pd.read_parquet(path) for path in sorted((dataio.phase1(cfg) / "work" / "preds").glob("*.parquet"))}
    store = dataio.EmbeddingStore(cfg)
    for species in species_list:
        ids = proteins.loc[proteins["species"].eq(species), "protein_id"].astype(str).tolist()
        meta = proteins.loc[proteins["species"].eq(species)].reset_index(drop=True)
        log.info("predict %s n=%d", species, len(ids))
        raw = store.rows(ids)
        scores = infer.probabilities(net, text, dataio.apply_scaler(raw, mean, std), device)
        calls = apply_term_thresholds(scores, terms, thresholds["terms"])
        score_dir = cfg["paths"]["work"] / "scores" / args.model
        score_dir.mkdir(parents=True, exist_ok=True)
        np.save(score_dir / f"{species}.npy", scores.astype(np.float32))
        (score_dir / f"{species}.ids.txt").write_text("".join(f"{protein_id}\n" for protein_id in ids))
        p1 = phase1_preds[species].set_index("protein_id")
        rows = []
        for index, protein_id in enumerate(ids):
            called_idx = np.flatnonzero(calls[index])
            order = np.argsort(-scores[index])[:5]
            p1_row = p1.loc[protein_id]
            p1_go = common.term_list(p1_row["go_terms_called"])
            p1_pfam = common.term_list(p1_row["pfam_terms_called"])
            p2_go = [terms[col] for col in called_idx]
            rows.append(
                {
                    "protein_id": protein_id,
                    "species": species,
                    "set": meta.iloc[index]["set"],
                    "dark_tier": meta.iloc[index]["dark_tier"],
                    "hog": meta.iloc[index]["hog"],
                    "go_terms_called": p2_go,
                    "go_scores_called": [float(scores[index, col]) for col in called_idx],
                    "top5_go": ";".join(terms[int(col)] for col in order),
                    "top5_scores": ";".join(f"{float(scores[index, int(col)]):.6f}" for col in order),
                    "max_go_prob": float(scores[index].max()),
                    "phase1_go_terms_called": p1_go,
                    "phase1_pfam_terms_called": p1_pfam,
                    "phase1_any_called": bool(p1_go or p1_pfam),
                    "phase2_go_called": bool(p2_go),
                    "phase2_any_called": bool(p2_go or p1_pfam),
                }
            )
        out = cfg["paths"]["work"] / "predictions" / args.model
        out.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows).to_parquet(out / f"{species}.parquet", index=False)
        log.info("%s phase2_go=%d phase2_any=%d", species, sum(row["phase2_go_called"] for row in rows), sum(row["phase2_any_called"] for row in rows))
    log.info("predictions complete for %s", args.model)


if __name__ == "__main__":
    main()
