#!/usr/bin/env python3
"""Step 8. Apply the MLP and the k-NN baseline to every canonical protein."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

import common
import data
import models
import score
from metrics import apply_term_thresholds


def _top(terms: list[str], row: np.ndarray, k: int) -> str:
    order = np.argsort(-row)[:k]
    return ";".join(f"{terms[i]}|{row[i]:.6f}" for i in order)


def _called(terms: list[str], row: np.ndarray) -> list[str]:
    return [terms[i] for i in np.flatnonzero(row)]


def _above(terms: list[str], row: np.ndarray, floor: float) -> list[str]:
    hits = np.flatnonzero(row > floor)
    order = hits[np.argsort(-row[hits])]
    return [f"{terms[i]}|{row[i]:.6f}" for i in order]


def _fmax_call(go_row: np.ndarray, pfam_row: np.ndarray, threshold: float | None) -> bool:
    if threshold is None:
        return False
    return bool(go_row.max() >= threshold or pfam_row.max() >= threshold)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    parser.add_argument("--species", default=None)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    common.ensure_dirs(cfg)
    common.set_seeds(int(cfg["seed"]))
    log = common.get_logger("08_predict_all", cfg["paths"]["logs"] / "08_predict_all.log")
    go_terms, pfam_terms = data.load_terms(cfg)
    mlp_thresholds = common.read_json(cfg["paths"]["work"] / "models" / "thresholds.json")
    knn_thresholds = common.read_json(cfg["paths"]["work"] / "models" / "thresholds_knn.json")
    fmax_threshold = mlp_thresholds.get("global_fmax", {}).get("threshold")
    floor = float(cfg["predict"]["prob_floor"])
    top_k = int(cfg["predict"]["top_k"])
    species_list = common.species_from_fasta(cfg["paths"]["data"])
    if args.species is not None:
        if args.species not in species_list:
            raise SystemExit(f"unknown species {args.species}")
        species_list = [args.species]

    train_ids = (cfg["paths"]["work"] / "models" / "knn_train_ids.txt").read_text().splitlines()
    y_go, y_pfam, label_ids, mask = data.load_labels(cfg)
    go_train, pfam_train, mask_train = data.take_rows(
        label_ids,
        train_ids,
        y_go,
        y_pfam,
        mask[["mask_go", "mask_pfam"]].to_numpy(),
    )
    emb_index = data.embedding_index(cfg)
    train_x = data.load_embeddings(cfg, train_ids, emb_index)
    m_go = mask_train[:, 0].astype(bool)
    m_pfam = mask_train[:, 1].astype(bool)
    log.info(
        "k-NN reference train=%d mask_go=%d mask_pfam=%d",
        len(train_ids),
        int(m_go.sum()),
        int(m_pfam.sum()),
    )
    k = int(cfg["knn"]["k"])
    pred_dir = cfg["paths"]["work"] / "preds"
    for species in species_list:
        path = pred_dir / f"{species}.parquet"
        if path.exists() and not args.force:
            log.info("existing prediction %s", path)
            continue
        ids = (cfg["paths"]["work"] / "emb" / f"{species}.ids.txt").read_text().splitlines()
        log.info("predict %s n=%d", species, len(ids))
        query = data.load_embeddings(cfg, ids, emb_index)
        go_s, pfam_s = score.mlp_probabilities(cfg, ids, "mlp.pt", "scaler.npz")
        go_calls = apply_term_thresholds(go_s, go_terms, mlp_thresholds["terms"])
        pfam_calls = apply_term_thresholds(pfam_s, pfam_terms, mlp_thresholds["terms"])
        knn_go = models.knn_scores(query, train_x[m_go], go_train[m_go].astype(np.float32), k)
        knn_pfam = models.knn_scores(query, train_x[m_pfam], pfam_train[m_pfam].astype(np.float32), k)
        knn_go_calls = apply_term_thresholds(knn_go, go_terms, knn_thresholds["terms"])
        knn_pfam_calls = apply_term_thresholds(knn_pfam, pfam_terms, knn_thresholds["terms"])
        rows = []
        for i, protein_id in enumerate(ids):
            go_called = _called(go_terms, go_calls[i])
            pfam_called = _called(pfam_terms, pfam_calls[i])
            rows.append(
                {
                    "protein_id": protein_id,
                    "species": species,
                    "go_terms_called": go_called,
                    "pfam_terms_called": pfam_called,
                    "max_go_prob": float(go_s[i].max()),
                    "max_pfam_prob": float(pfam_s[i].max()),
                    "go_top5": _top(go_terms, go_s[i], top_k),
                    "pfam_top5": _top(pfam_terms, pfam_s[i], top_k),
                    "go_above_floor": _above(go_terms, go_s[i], floor),
                    "pfam_above_floor": _above(pfam_terms, pfam_s[i], floor),
                    "called_mlp": bool(go_called or pfam_called),
                    "called_mlp_fmax": _fmax_call(go_s[i], pfam_s[i], fmax_threshold),
                    "knn_go_terms_called": _called(go_terms, knn_go_calls[i]),
                    "knn_pfam_terms_called": _called(pfam_terms, knn_pfam_calls[i]),
                    "called_knn": bool(knn_go_calls[i].any() or knn_pfam_calls[i].any()),
                }
            )
        frame = pd.DataFrame(rows)
        path = pred_dir / f"{species}.parquet"
        frame.to_parquet(path, index=False)
        log.info(
            "%s mlp_called=%d fmax_called=%d knn_called=%d",
            species,
            int(frame["called_mlp"].sum()),
            int(frame["called_mlp_fmax"].sum()),
            int(frame["called_knn"].sum()),
        )
    log.info("predictions written for %d species", len(species_list))


if __name__ == "__main__":
    main()
