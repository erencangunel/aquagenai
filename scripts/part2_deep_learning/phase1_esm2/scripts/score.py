"""Score a list of proteins with the saved MLP, k-NN, prior, or composition model."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import torch

import data
import models


def _device() -> torch.device:
    return torch.device("cuda" if torch.cuda.is_available() else "cpu")


def mlp_probabilities(cfg: dict, protein_ids: list[str], model_name: str, scaler_name: str) -> tuple[np.ndarray, np.ndarray]:
    model_path = cfg["paths"]["work"] / "models" / model_name
    scaler_path = cfg["paths"]["work"] / "models" / scaler_name
    scaler = np.load(scaler_path)
    if model_name == "mlp_composition.pt":
        sequences = data.load_sequences(cfg, protein_ids)
        matrix = models.composition_features(sequences)
    else:
        matrix = data.load_embeddings(cfg, protein_ids)
    matrix = models.apply_scaler(matrix, scaler["mean"], scaler["std"])
    model, _payload = data.load_torch_model(model_path)
    device = _device()
    model.to(device)
    return models.predict_logits(model, matrix, int(cfg["train"]["batch_size"]), device)


def prior_probabilities(cfg: dict, n_rows: int) -> tuple[np.ndarray, np.ndarray]:
    rates = np.load(cfg["paths"]["work"] / "models" / "prior.npz")
    go = np.repeat(rates["go"][None, :], n_rows, axis=0)
    pfam = np.repeat(rates["pfam"][None, :], n_rows, axis=0)
    return go, pfam


def knn_probabilities(cfg: dict, protein_ids: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """k-NN against the frozen train subsample. One search per head, mask=1 only."""
    models_dir = cfg["paths"]["work"] / "models"
    train_ids = (models_dir / "knn_train_ids.txt").read_text().splitlines()
    y_go, y_pfam, label_ids, mask = data.load_labels(cfg)
    go_train, pfam_train, mask_train = data.take_rows(
        label_ids,
        train_ids,
        y_go,
        y_pfam,
        mask[["mask_go", "mask_pfam"]].to_numpy(),
    )
    mask_go = mask_train[:, 0].astype(bool)
    mask_pfam = mask_train[:, 1].astype(bool)
    emb_index = data.embedding_index(cfg)
    train_x = data.load_embeddings(cfg, train_ids, emb_index)
    query_x = data.load_embeddings(cfg, protein_ids, emb_index)
    k = int(cfg["knn"]["k"])
    go_scores = models.knn_scores(query_x, train_x[mask_go], go_train[mask_go].astype(np.float32), k)
    pfam_scores = models.knn_scores(query_x, train_x[mask_pfam], pfam_train[mask_pfam].astype(np.float32), k)
    return go_scores, pfam_scores


def head_arrays(bundle: tuple[np.ndarray, np.ndarray], head: str) -> np.ndarray:
    go, pfam = bundle
    if head == "go":
        return go
    if head == "pfam":
        return pfam
    raise KeyError(head)


def load_thresholds(path: Path) -> dict:
    import json

    payload = json.loads(path.read_text())
    return payload
