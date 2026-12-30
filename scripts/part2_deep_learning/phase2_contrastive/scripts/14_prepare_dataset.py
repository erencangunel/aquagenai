"""Step 14. Align Phase 1 rows and cache the masked train/val matrices.

The split is not rebuilt. Standardization is the Phase 1 scaler. A refit is
computed only to measure agreement.
"""

from __future__ import annotations

import argparse
import sys

import numpy as np
import pandas as pd

import common
import dataio


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    log = common.get_logger("14_prepare_dataset", cfg["paths"]["logs"] / "14_prepare_dataset.log")
    proteins = dataio.load_proteins(cfg)
    y_go, label_ids, mask_go = dataio.load_labels(cfg)
    if not np.array_equal(label_ids, proteins["protein_id"].astype(str).to_numpy()):
        log.error("label protein_id order does not match proteins.parquet")
        sys.exit(1)
    split = dataio.load_split(cfg)
    split_map = dict(zip(split["protein_id"].astype(str), split["split"].astype(str)))
    proteins = proteins.copy()
    proteins["split"] = proteins["protein_id"].astype(str).map(split_map).fillna("")
    manifest = proteins[["protein_id", "species", "hog", "split"]].copy()
    manifest.insert(0, "row_id", np.arange(len(manifest), dtype=np.int64))
    manifest["mask_go"] = mask_go
    manifest_path = cfg["paths"]["work"] / "labels" / "dataset_manifest.tsv"
    common.atomic_write_text(manifest_path, manifest.to_csv(sep="\t", index=False))
    log.info("manifest rows=%d", len(manifest))

    train = (proteins["split"] == "train").to_numpy()
    val = (proteins["split"] == "val").to_numpy()
    if int(train.sum()) == 0 or int(val.sum()) == 0:
        log.error("train or val split is empty")
        sys.exit(1)
    mean_refit, std_refit, n_refit = _refit_scaler(cfg, proteins.loc[train, "protein_id"].astype(str).tolist(), log)
    mean, std = dataio.load_scaler(cfg)
    delta_mean = float(np.max(np.abs(mean_refit - mean)))
    delta_std = float(np.max(np.abs(std_refit - std)))
    log.info("scaler refit n=%d max_abs_mean=%.6e max_abs_std=%.6e", n_refit, delta_mean, delta_std)
    if delta_mean > 1e-4 or delta_std > 1e-4:
        log.warning(
            "AÇIK SORU: refit disagrees with Phase 1 scaler beyond 1e-4. Training keeps the Phase 1 scaler so both phases share one standardization."
        )
    scaler_path = cfg["paths"]["work"] / "models" / "scaler_phase1.npz"
    np.savez_compressed(scaler_path, mean=mean, std=std)
    common.write_json(
        cfg["paths"]["work"] / "labels" / "scaler_comparison.json",
        {"n_train": n_refit, "max_abs_mean": delta_mean, "max_abs_std": delta_std, "used": "phase1_scaler"},
    )

    train_keep = train & mask_go
    val_keep = val & mask_go
    _write_split_cache(cfg, proteins, y_go, mean, std, train_keep, "train", log)
    _write_split_cache(cfg, proteins, y_go, mean, std, val_keep, "val", log)
    freq = y_go[train_keep].mean(axis=0).astype(np.float64)
    terms = dataio.load_terms(cfg)
    freq_frame = pd.DataFrame(
        {
            "go_id": terms,
            "train_positives": y_go[train_keep].sum(axis=0).astype(int),
            "train_masked": int(train_keep.sum()),
            "frequency": freq,
        }
    )
    common.atomic_write_text(cfg["paths"]["work"] / "labels" / "train_term_frequency.tsv", freq_frame.to_csv(sep="\t", index=False))
    _log_examples(cfg, proteins, y_go, terms, train_keep, log)
    _smoke(cfg, log)
    common.atomic_write_text(cfg["paths"]["work"] / "labels" / "14_prepare_dataset.done", "ok\n")
    log.info("dataset cache ready train_mask=%d val_mask=%d", int(train_keep.sum()), int(val_keep.sum()))


def _refit_scaler(cfg: dict, protein_ids: list[str], log) -> tuple[np.ndarray, np.ndarray, int]:
    store = dataio.EmbeddingStore(cfg)
    dim = int(cfg["protein_dim"])
    total = np.zeros(dim, dtype=np.float64)
    total_sq = np.zeros(dim, dtype=np.float64)
    seen = 0
    chunk = 8192
    for start in range(0, len(protein_ids), chunk):
        block = store.rows(protein_ids[start : start + chunk]).astype(np.float64)
        total += block.sum(axis=0)
        total_sq += np.square(block).sum(axis=0)
        seen += len(block)
        if start == 0:
            log.info("scaler refit chunk shape=%s", block.shape)
    mean = total / seen
    var = np.maximum(total_sq / seen - np.square(mean), 0.0)
    std = np.sqrt(var).astype(np.float32)
    std[std < 1e-6] = 1.0
    return mean.astype(np.float32), std, seen


def _write_split_cache(cfg, proteins, y_go, mean, std, keep, name: str, log) -> None:
    ids = proteins.loc[keep, "protein_id"].astype(str).tolist()
    store = dataio.EmbeddingStore(cfg)
    x = dataio.apply_scaler(store.rows(ids), mean, std)
    y = y_go[keep].astype(np.uint8)
    cache = cfg["paths"]["work"] / "cache"
    cache.mkdir(parents=True, exist_ok=True)
    np.save(cache / f"{name}_x.npy", x)
    np.save(cache / f"{name}_y.npy", y)
    (cache / f"{name}_ids.txt").write_text("".join(f"{protein_id}\n" for protein_id in ids))
    log.info("cached %s x=%s y=%s finite=%s", name, x.shape, y.shape, bool(np.isfinite(x).all()))


def _log_examples(cfg, proteins, y_go, terms, train_keep, log) -> None:
    rng = np.random.default_rng(int(cfg["seed"]))
    rows = np.flatnonzero(train_keep)
    chosen = rng.choice(rows, size=5, replace=False)
    for row in chosen:
        raw = common.term_list(proteins.iloc[int(row)]["go_raw"])
        positive = [terms[col] for col in np.flatnonzero(y_go[int(row)])]
        log.info("example protein=%s raw_go=%s matrix_positive=%s", proteins.iloc[int(row)]["protein_id"], ",".join(raw), ",".join(positive))


def _smoke(cfg, log) -> None:
    import torch

    from model import SemanticModel, bce_loss, contrastive_loss, logit

    x = np.load(cfg["paths"]["work"] / "cache" / "train_x.npy", mmap_mode="r")[:1024]
    y = np.load(cfg["paths"]["work"] / "cache" / "train_y.npy", mmap_mode="r")[:1024]
    text = np.load(cfg["paths"]["work"] / "text" / "go_embeddings.npy")
    freq = pd.read_csv(cfg["paths"]["work"] / "labels" / "train_term_frequency.tsv", sep="\t")
    net = SemanticModel(
        int(cfg["protein_dim"]),
        int(text.shape[1]),
        int(cfg["hidden_dim"]),
        int(cfg["latent_dim"]),
        float(cfg["dropout"]),
        torch.tensor(logit(freq["frequency"].to_numpy())),
    )
    opt = torch.optim.AdamW(net.parameters(), lr=float(cfg["lr"]), weight_decay=float(cfg["weight_decay"]))
    xb = torch.tensor(np.asarray(x), dtype=torch.float32)
    yb = torch.tensor(np.asarray(y), dtype=torch.float32)
    tb = torch.tensor(text, dtype=torch.float32)
    net.train()
    opt.zero_grad(set_to_none=True)
    logits, sim = net(xb, tb)
    loss = bce_loss(logits, yb) + float(cfg["lambda_primary"]) * contrastive_loss(sim, yb, float(cfg["contrastive_temperature"]))
    if not torch.isfinite(loss):
        log.error("smoke loss is not finite")
        sys.exit(1)
    loss.backward()
    protein_grad = net.protein[0].weight.grad
    text_grad = net.text[0].weight.grad
    if protein_grad is None or text_grad is None or float(protein_grad.abs().sum()) == 0 or float(text_grad.abs().sum()) == 0:
        log.error("smoke test: a projection did not receive a gradient")
        sys.exit(1)
    if tb.grad is not None:
        log.error("frozen text embeddings received a gradient")
        sys.exit(1)
    empty = torch.zeros_like(yb[:4])
    empty_loss = contrastive_loss(sim[:4].detach(), empty, float(cfg["contrastive_temperature"]))
    if float(empty_loss) != 0.0:
        log.error("contrastive loss on rows with no positives is %s", float(empty_loss))
        sys.exit(1)
    opt.step()
    log.info("smoke ok loss=%.6f logits=%s", float(loss), tuple(logits.shape))
    common.write_json(cfg["paths"]["work"] / "models" / "_smoke" / "smoke.json", {"loss": float(loss), "logits": list(logits.shape)})


if __name__ == "__main__":
    main()
