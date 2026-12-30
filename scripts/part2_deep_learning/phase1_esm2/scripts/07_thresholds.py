#!/usr/bin/env python3
"""Step 7. Choose thresholds on the validation split only."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np

import common
import data
import score
from metrics import fmax_grid, per_term_threshold, protein_fmax


def fit_terms(scores: np.ndarray, labels: np.ndarray, mask: np.ndarray, terms: list[str], cfg: dict, log, label: str) -> dict:
    keep = mask.astype(bool)
    y = labels[keep]
    s = scores[keep]
    min_precision = float(cfg["thresholds"]["min_precision"])
    min_tp = int(cfg["thresholds"]["min_tp"])
    info = {}
    enabled = 0
    for column, term in enumerate(terms):
        info[term] = per_term_threshold(s[:, column], y[:, column], min_precision, min_tp)
        enabled += int(info[term]["enabled"])
    log.info("%s enabled terms %d / %d at P>=%.2f and TP>=%d on val", label, enabled, len(terms), min_precision, min_tp)
    return info


def combined_matrix(go, pfam, m_go, m_pfam):
    """Stack heads and zero-out a head whose mask is off by dropping those columns per row.

    A masked head is encoded as all-zero truth and a score of -1 so it never
    passes a threshold in [0, 1] and never counts as a true term.
    """
    go_y = go.astype(np.float32).copy()
    pfam_y = pfam.astype(np.float32).copy()
    go_s = go.copy()
    pfam_s = pfam.copy()
    # The caller passes scores separately. This helper only builds Y with masks.
    return go_y, pfam_y


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    common.ensure_dirs(cfg)
    common.set_seeds(int(cfg["seed"]))
    log = common.get_logger("07_thresholds", cfg["paths"]["logs"] / "07_thresholds.log")
    split = data.load_split(cfg)
    val_ids = split.loc[split["split"] == "val", "protein_id"].tolist()
    go_terms, pfam_terms = data.load_terms(cfg)
    y_go, y_pfam, label_ids, mask = data.load_labels(cfg)
    go_y, pfam_y, mask_arr = data.take_rows(
        label_ids, val_ids, y_go, y_pfam, mask[["mask_go", "mask_pfam"]].to_numpy()
    )
    m_go = mask_arr[:, 0].astype(bool)
    m_pfam = mask_arr[:, 1].astype(bool)
    sources = {
        "mlp": lambda: score.mlp_probabilities(cfg, val_ids, "mlp.pt", "scaler.npz"),
        "knn": lambda: score.knn_probabilities(cfg, val_ids),
        "composition": lambda: score.mlp_probabilities(cfg, val_ids, "mlp_composition.pt", "scaler_composition.npz"),
        "prior": lambda: score.prior_probabilities(cfg, len(val_ids)),
    }
    grid = fmax_grid(float(cfg["evaluate"]["fmax_grid_step"]))
    model_dir = cfg["paths"]["work"] / "models"
    names = {
        "mlp": "thresholds.json",
        "knn": "thresholds_knn.json",
        "composition": "thresholds_composition.json",
        "prior": "thresholds_prior.json",
    }
    for name, producer in sources.items():
        log.info("scoring validation set with %s (%d proteins)", name, len(val_ids))
        go_s, pfam_s = producer()
        payload = {
            "terms": {},
            "global_fmax": {},
            "split": "val",
            "model": name,
        }
        payload["terms"].update({f"GO:{term[3:]}": None for term in []})
        go_info = fit_terms(go_s, go_y, m_go, go_terms, cfg, log, f"{name} GO")
        pfam_info = fit_terms(pfam_s, pfam_y, m_pfam, pfam_terms, cfg, log, f"{name} Pfam")
        payload["terms"] = {**go_info, **pfam_info}
        # Global Fmax uses both heads. Masked heads contribute neither truth nor predictions.
        y_go_m = np.where(m_go[:, None], go_y, 0)
        y_pfam_m = np.where(m_pfam[:, None], pfam_y, 0)
        s_go_m = np.where(m_go[:, None], go_s, -1.0)
        s_pfam_m = np.where(m_pfam[:, None], pfam_s, -1.0)
        y_all = np.concatenate([y_go_m, y_pfam_m], axis=1)
        s_all = np.concatenate([s_go_m, s_pfam_m], axis=1)
        known = m_go | m_pfam
        payload["global_fmax"] = protein_fmax(y_all[known], s_all[known], grid)
        payload["global_fmax_go"] = protein_fmax(y_go_m[m_go], s_go_m[m_go], grid) if m_go.any() else {}
        payload["global_fmax_pfam"] = protein_fmax(y_pfam_m[m_pfam], s_pfam_m[m_pfam], grid) if m_pfam.any() else {}
        log.info("%s global Fmax threshold=%s fmax=%s", name, payload["global_fmax"].get("threshold"), payload["global_fmax"].get("fmax"))
        common.write_json(model_dir / names[name], payload)
    log.info("validation thresholds written; test was not used")
    common.record_step(cfg, "07_thresholds", {"models": list(names), "n_val": len(val_ids)})


if __name__ == "__main__":
    main()
