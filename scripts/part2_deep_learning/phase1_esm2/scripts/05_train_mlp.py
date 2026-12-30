#!/usr/bin/env python3
"""Step 5. Train the ESM-2 MLP. Early stopping uses validation micro-AUPRC."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import common
import data
import models


def _aligned(cfg, protein_ids: list[str]):
    y_go, y_pfam, label_ids, mask = data.load_labels(cfg)
    go, pfam, mask_arr = data.take_rows(
        label_ids,
        protein_ids,
        y_go,
        y_pfam,
        mask[["mask_go", "mask_pfam"]].to_numpy(),
    )
    x = data.load_embeddings(cfg, protein_ids)
    return x, go.astype(np.float32), pfam.astype(np.float32), mask_arr[:, 0].astype(np.float32), mask_arr[:, 1].astype(np.float32)


def save_curves(history: list[dict], path: Path) -> None:
    frame = pd.DataFrame(history)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    axes[0].plot(frame["epoch"], frame["train_loss"], label="train loss", color=common.COLORS["mlp"])
    axes[0].plot(frame["epoch"], frame["val_loss"], label="val loss", color=common.COLORS["knn"])
    axes[0].set_xlabel("Epoch")
    axes[0].set_ylabel("Masked BCE loss")
    axes[0].legend()
    axes[1].plot(frame["epoch"], frame["val_auprc_go"], label="val GO micro-AUPRC", color=common.COLORS["eggnog"])
    axes[1].plot(frame["epoch"], frame["val_auprc_pfam"], label="val Pfam micro-AUPRC", color=common.COLORS["diamond"])
    axes[1].plot(frame["epoch"], frame["val_auprc_mean"], label="mean", color=common.COLORS["mlp"])
    axes[1].set_xlabel("Epoch")
    axes[1].set_ylabel("Micro-AUPRC")
    axes[1].set_ylim(0, 1)
    axes[1].legend()
    fig.savefig(path, dpi=300)
    plt.close(fig)


def train_matrix(cfg, x_train, y_go, y_pfam, m_go, m_pfam, x_val, y_go_v, y_pfam_v, m_go_v, m_pfam_v, log, in_label: str):
    mean, std = models.fit_scaler(x_train)
    x_train_s = models.apply_scaler(x_train, mean, std)
    x_val_s = models.apply_scaler(x_val, mean, std)
    model, history = models.train_mlp(
        x_train_s,
        y_go,
        y_pfam,
        m_go,
        m_pfam,
        x_val_s,
        y_go_v,
        y_pfam_v,
        m_go_v,
        m_pfam_v,
        cfg,
        log,
    )
    return model, history, mean, std


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    common.ensure_dirs(cfg)
    common.set_seeds(int(cfg["seed"]))
    log = common.get_logger("05_train_mlp", cfg["paths"]["logs"] / "05_train_mlp.log")
    split = data.load_split(cfg)
    go_terms, pfam_terms = data.load_terms(cfg)
    train_ids = split.loc[split["split"] == "train", "protein_id"].tolist()
    val_ids = split.loc[split["split"] == "val", "protein_id"].tolist()
    log.info("loading embeddings train=%d val=%d", len(train_ids), len(val_ids))
    x_train, y_go, y_pfam, m_go, m_pfam = _aligned(cfg, train_ids)
    x_val, y_go_v, y_pfam_v, m_go_v, m_pfam_v = _aligned(cfg, val_ids)
    model, history, mean, std = train_matrix(
        cfg, x_train, y_go, y_pfam, m_go, m_pfam, x_val, y_go_v, y_pfam_v, m_go_v, m_pfam_v, log, "esm"
    )
    best = max(history, key=lambda row: row["val_auprc_mean"] if np.isfinite(row["val_auprc_mean"]) else -1)
    model_dir = cfg["paths"]["work"] / "models"
    data.save_torch_model(
        model_dir / "mlp.pt",
        model,
        {
            "in_dim": int(x_train.shape[1]),
            "n_go": len(go_terms),
            "n_pfam": len(pfam_terms),
            "dropout": float(cfg["train"]["dropout"]),
            "go_terms": go_terms,
            "pfam_terms": pfam_terms,
            "best_epoch": int(best["epoch"]),
            "best_val_auprc": float(best["val_auprc_mean"]),
        },
    )
    np.savez_compressed(model_dir / "scaler.npz", mean=mean, std=std)
    hist_path = cfg["paths"]["results"] / "training_log.tsv"
    pd.DataFrame(history).to_csv(hist_path, sep="\t", index=False)
    fig_path = cfg["paths"]["results"] / "figures" / "training_curves.png"
    save_curves(history, fig_path)
    log.info("best epoch=%d mean val micro-AUPRC=%.4f", best["epoch"], best["val_auprc_mean"])
    log.info("wrote %s and %s", model_dir / "mlp.pt", fig_path)
    common.record_step(
        cfg,
        "05_train_mlp",
        {"best_epoch": int(best["epoch"]), "best_val_auprc_mean": float(best["val_auprc_mean"]), "epochs_ran": len(history)},
    )


if __name__ == "__main__":
    main()
