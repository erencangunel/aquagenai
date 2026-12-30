#!/usr/bin/env python3
"""Step 6. Frequency prior, frozen k-NN train sample, and composition MLP."""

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
from metrics import micro_auprc


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    common.ensure_dirs(cfg)
    common.set_seeds(int(cfg["seed"]))
    log = common.get_logger("06_baselines", cfg["paths"]["logs"] / "06_baselines.log")
    split = data.load_split(cfg)
    go_terms, pfam_terms = data.load_terms(cfg)
    train_ids = split.loc[split["split"] == "train", "protein_id"].tolist()
    val_ids = split.loc[split["split"] == "val", "protein_id"].tolist()
    y_go, y_pfam, label_ids, mask = data.load_labels(cfg)
    go_t, pfam_t, mask_t = data.take_rows(
        label_ids, train_ids, y_go, y_pfam, mask[["mask_go", "mask_pfam"]].to_numpy()
    )
    go_v, pfam_v, mask_v = data.take_rows(
        label_ids, val_ids, y_go, y_pfam, mask[["mask_go", "mask_pfam"]].to_numpy()
    )
    m_go = mask_t[:, 0].astype(bool)
    m_pfam = mask_t[:, 1].astype(bool)
    go_rate = models.positive_rates(go_t.astype(np.float32), m_go)
    pfam_rate = models.positive_rates(pfam_t.astype(np.float32), m_pfam)
    model_dir = cfg["paths"]["work"] / "models"
    np.savez_compressed(model_dir / "prior.npz", go=go_rate, pfam=pfam_rate, go_terms=np.array(go_terms), pfam_terms=np.array(pfam_terms))
    log.info(
        "prior GO rate min=%.4f median=%.4f max=%.4f; Pfam min=%.4f median=%.4f max=%.4f",
        go_rate.min(),
        np.median(go_rate),
        go_rate.max(),
        pfam_rate.min(),
        np.median(pfam_rate),
        pfam_rate.max(),
    )
    prior_go = np.repeat(go_rate[None, :], len(val_ids), axis=0)
    prior_pfam = np.repeat(pfam_rate[None, :], len(val_ids), axis=0)
    log.info(
        "val micro-AUPRC prior GO=%.4f Pfam=%.4f",
        micro_auprc(go_v, prior_go, mask_v[:, 0]),
        micro_auprc(pfam_v, prior_pfam, mask_v[:, 1]),
    )

    rng = np.random.default_rng(int(cfg["seed"]))
    max_train = int(cfg["knn"]["max_train"])
    if len(train_ids) > max_train:
        chosen = np.sort(rng.choice(len(train_ids), size=max_train, replace=False))
        knn_ids = [train_ids[i] for i in chosen]
        log.info("k-NN train subsampled from %d to %d", len(train_ids), len(knn_ids))
    else:
        knn_ids = list(train_ids)
        log.info("k-NN uses all %d train proteins", len(knn_ids))
    (model_dir / "knn_train_ids.txt").write_text("".join(f"{protein_id}\n" for protein_id in knn_ids))

    log.info("training composition MLP (20 AA + 400 dipeptides + log length)")
    seq_train = data.load_sequences(cfg, train_ids)
    seq_val = data.load_sequences(cfg, val_ids)
    x_train = models.composition_features(seq_train)
    x_val = models.composition_features(seq_val)
    mean, std = models.fit_scaler(x_train)
    model, history = models.train_mlp(
        models.apply_scaler(x_train, mean, std),
        go_t.astype(np.float32),
        pfam_t.astype(np.float32),
        m_go.astype(np.float32),
        m_pfam.astype(np.float32),
        models.apply_scaler(x_val, mean, std),
        go_v.astype(np.float32),
        pfam_v.astype(np.float32),
        mask_v[:, 0].astype(np.float32),
        mask_v[:, 1].astype(np.float32),
        cfg,
        log,
    )
    data.save_torch_model(
        model_dir / "mlp_composition.pt",
        model,
        {
            "in_dim": 421,
            "n_go": len(go_terms),
            "n_pfam": len(pfam_terms),
            "dropout": float(cfg["train"]["dropout"]),
            "go_terms": go_terms,
            "pfam_terms": pfam_terms,
        },
    )
    np.savez_compressed(model_dir / "scaler_composition.npz", mean=mean, std=std)
    pd.DataFrame(history).to_csv(cfg["paths"]["results"] / "training_log_composition.tsv", sep="\t", index=False)
    best = max(history, key=lambda row: row["val_auprc_mean"] if np.isfinite(row["val_auprc_mean"]) else -1)
    log.info("composition best epoch=%d mean val micro-AUPRC=%.4f", best["epoch"], best["val_auprc_mean"])
    common.record_step(
        cfg,
        "06_baselines",
        {
            "knn_train": len(knn_ids),
            "train_before_subsample": len(train_ids),
            "prior_go_median": float(np.median(go_rate)),
            "prior_pfam_median": float(np.median(pfam_rate)),
            "composition_best_val_auprc": float(best["val_auprc_mean"]),
            "val_prior_go_auprc": float(micro_auprc(go_v, prior_go, mask_v[:, 0])),
            "val_prior_pfam_auprc": float(micro_auprc(pfam_v, prior_pfam, mask_v[:, 1])),
        },
    )


if __name__ == "__main__":
    main()
