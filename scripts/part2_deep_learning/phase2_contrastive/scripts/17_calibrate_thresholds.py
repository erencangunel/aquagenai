"""Step 17. Choose GO thresholds on validation scores only."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

import common
import dataio
import infer
from metrics import curve_table, fmax_grid, per_term_threshold, pooled_calibration, protein_fmax


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    log = common.get_logger("17_calibrate", cfg["paths"]["logs"] / "17_calibrate.log")
    lock_path = cfg["paths"]["work"] / "models" / "locked_selection.json"
    if not lock_path.is_file():
        log.error("locked_selection.json is missing")
        sys.exit(1)
    lock = json.loads(lock_path.read_text())
    lam = float(lock["lambda"])
    runs = [
        ("P2_semantic_CL", 42, lam),
        ("P2_semantic_BCE", 42, 0.0),
        ("P2_random_CL", 42, lam),
        ("P2_shuffled_CL", 42, lam),
    ]
    y_val = np.load(cfg["paths"]["work"] / "cache" / "val_y.npy")
    x_val = np.load(cfg["paths"]["work"] / "cache" / "val_x.npy", mmap_mode="r")
    terms = dataio.load_terms(cfg)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    mask = np.ones(len(y_val), dtype=bool)
    grid = fmax_grid(float(cfg["fmax_grid_step"]))
    cal_rows = []
    curve_rows = []
    hashes = {}
    for model_name, seed, model_lam in runs:
        run = dataio.run_dir(cfg, model_name, seed, model_lam)
        checkpoint = run / "best.pt"
        if not checkpoint.is_file():
            log.error("missing %s", checkpoint)
            sys.exit(1)
        log.info("scoring val %s", checkpoint)
        net, _state, text = infer.load_checkpoint(checkpoint, device)
        scores = infer.probabilities(net, text, x_val, device)
        np.save(run / "val_scores.npy", scores.astype(np.float32))
        info = {}
        wilson = {}
        for col, term in enumerate(terms):
            info[term] = per_term_threshold(scores[:, col], y_val[:, col], float(cfg["target_val_precision"]), int(cfg["min_val_true_positives"]), wilson=False)
            wilson[term] = per_term_threshold(scores[:, col], y_val[:, col], float(cfg["target_val_precision"]), int(cfg["min_val_true_positives"]), wilson=True)
        fmax = protein_fmax(y_val, scores, grid)
        payload = {"model": model_name, "seed": seed, "lambda": model_lam, "split": "val", "terms": info, "global_fmax": fmax}
        wilson_payload = {"model": model_name, "seed": seed, "lambda": model_lam, "split": "val", "terms": wilson, "note": "Wilson lower bound assumes independent proteins. HOGs are dependent, so this is an extra filter, not a guarantee."}
        common.write_json(run / "thresholds.json", payload)
        common.write_json(run / "thresholds_wilson.json", wilson_payload)
        hashes[model_name] = {"thresholds_sha256": common.sha256_file(run / "thresholds.json"), "checkpoint_sha256": common.sha256_file(checkpoint)}
        enabled = sum(1 for item in info.values() if item["enabled"])
        log.info("%s enabled=%d/%d val_fmax=%s", model_name, enabled, len(terms), fmax.get("fmax"))
        calib = pooled_calibration(y_val, scores, 10)
        cal_rows.append({"model": model_name, "ece": calib["ece"], "brier": calib["brier"], "n": int(y_val.size)})
        for item in calib["bins"]:
            item = dict(item)
            item["model"] = model_name
            cal_rows.append(item)
        for item in curve_table(y_val[mask], scores[mask], grid):
            item["model"] = model_name
            item["split"] = "val"
            curve_rows.append(item)
    lock["threshold_hashes"] = hashes
    lock["thresholds_locked_before_test"] = True
    common.write_json(lock_path, lock)
    common.atomic_write_text(cfg["paths"]["results"] / "calibration.tsv", pd.DataFrame(cal_rows).to_csv(sep="\t", index=False))
    common.atomic_write_text(cfg["paths"]["results"] / "precision_coverage_curve.tsv", pd.DataFrame(curve_rows).to_csv(sep="\t", index=False))
    log.info("validation thresholds locked")


if __name__ == "__main__":
    main()
