"""MLP, masked loss, and the k-NN / frequency baselines."""

from __future__ import annotations

import logging

import numpy as np
import torch
from torch import nn
from torch.utils.data import DataLoader, TensorDataset

from metrics import micro_auprc


class MLP(nn.Module):
    def __init__(self, in_dim: int, n_go: int, n_pfam: int, dropout: float = 0.3):
        super().__init__()
        if n_go <= 0 or n_pfam <= 0:
            raise ValueError(f"Both heads need at least one term (go={n_go}, pfam={n_pfam})")
        self.trunk = nn.Sequential(
            nn.Linear(in_dim, 512),
            nn.LayerNorm(512),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(512, 256),
            nn.LayerNorm(256),
            nn.ReLU(),
            nn.Dropout(dropout),
        )
        self.head_go = nn.Linear(256, n_go)
        self.head_pfam = nn.Linear(256, n_pfam)

    def forward(self, x: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        hidden = self.trunk(x)
        return self.head_go(hidden), self.head_pfam(hidden)


def masked_bce_with_logits(
    logits: torch.Tensor,
    target: torch.Tensor,
    mask: torch.Tensor,
) -> torch.Tensor:
    keep = mask.bool()
    if int(keep.sum()) == 0:
        return logits.sum() * 0.0
    return nn.functional.binary_cross_entropy_with_logits(logits[keep], target[keep])


def _loader(
    x: np.ndarray,
    y_go: np.ndarray,
    y_pfam: np.ndarray,
    m_go: np.ndarray,
    m_pfam: np.ndarray,
    batch_size: int,
    shuffle: bool,
    seed: int,
) -> DataLoader:
    dataset = TensorDataset(
        torch.from_numpy(np.ascontiguousarray(x, dtype=np.float32)),
        torch.from_numpy(np.ascontiguousarray(y_go, dtype=np.float32)),
        torch.from_numpy(np.ascontiguousarray(y_pfam, dtype=np.float32)),
        torch.from_numpy(np.ascontiguousarray(m_go, dtype=np.float32)),
        torch.from_numpy(np.ascontiguousarray(m_pfam, dtype=np.float32)),
    )
    generator = torch.Generator()
    generator.manual_seed(seed)
    return DataLoader(
        dataset,
        batch_size=batch_size,
        shuffle=shuffle,
        generator=generator if shuffle else None,
        drop_last=False,
    )


@torch.no_grad()
def predict_logits(
    model: nn.Module,
    x: np.ndarray,
    batch_size: int,
    device: torch.device,
) -> tuple[np.ndarray, np.ndarray]:
    model.eval()
    go_parts = []
    pfam_parts = []
    for start in range(0, len(x), batch_size):
        batch = torch.from_numpy(np.ascontiguousarray(x[start : start + batch_size], dtype=np.float32))
        batch = batch.to(device)
        go_logits, pfam_logits = model(batch)
        go_parts.append(torch.sigmoid(go_logits).float().cpu().numpy())
        pfam_parts.append(torch.sigmoid(pfam_logits).float().cpu().numpy())
    return np.vstack(go_parts), np.vstack(pfam_parts)


def train_mlp(
    x_train: np.ndarray,
    y_go: np.ndarray,
    y_pfam: np.ndarray,
    m_go: np.ndarray,
    m_pfam: np.ndarray,
    x_val: np.ndarray,
    y_go_val: np.ndarray,
    y_pfam_val: np.ndarray,
    m_go_val: np.ndarray,
    m_pfam_val: np.ndarray,
    cfg: dict,
    logger: logging.Logger,
) -> tuple[MLP, list[dict]]:
    train_cfg = cfg["train"]
    seed = int(cfg["seed"])
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    logger.info("training device=%s train_rows=%d val_rows=%d", device, len(x_train), len(x_val))
    model = MLP(
        in_dim=x_train.shape[1],
        n_go=y_go.shape[1],
        n_pfam=y_pfam.shape[1],
        dropout=float(train_cfg["dropout"]),
    ).to(device)
    optimizer = torch.optim.AdamW(
        model.parameters(),
        lr=float(train_cfg["lr"]),
        weight_decay=float(train_cfg["weight_decay"]),
    )
    scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(
        optimizer,
        mode="min",
        patience=int(train_cfg["plateau_patience"]),
        factor=float(train_cfg["plateau_factor"]),
    )
    train_loader = _loader(
        x_train, y_go, y_pfam, m_go, m_pfam, int(train_cfg["batch_size"]), True, seed
    )
    val_loader = _loader(
        x_val,
        y_go_val,
        y_pfam_val,
        m_go_val,
        m_pfam_val,
        int(train_cfg["batch_size"]),
        False,
        seed,
    )
    history: list[dict] = []
    best_state = None
    best_score = -1.0
    stale = 0
    min_delta = float(train_cfg["early_stop_min_delta"])
    patience = int(train_cfg["early_stop_patience"])
    for epoch in range(1, int(train_cfg["max_epochs"]) + 1):
        model.train()
        losses = []
        for batch in train_loader:
            bx, bgo, bpf, bmgo, bmpf = [item.to(device) for item in batch]
            optimizer.zero_grad(set_to_none=True)
            go_logits, pfam_logits = model(bx)
            loss = masked_bce_with_logits(go_logits, bgo, bmgo) + masked_bce_with_logits(
                pfam_logits, bpf, bmpf
            )
            loss.backward()
            optimizer.step()
            losses.append(float(loss.detach().cpu()))
        model.eval()
        with torch.no_grad():
            val_go_logits = []
            val_pfam_logits = []
            val_losses = []
            for batch in val_loader:
                bx, bgo, bpf, bmgo, bmpf = [item.to(device) for item in batch]
                go_logits, pfam_logits = model(bx)
                loss = masked_bce_with_logits(go_logits, bgo, bmgo) + masked_bce_with_logits(
                    pfam_logits, bpf, bmpf
                )
                val_losses.append(float(loss.detach().cpu()))
                val_go_logits.append(torch.sigmoid(go_logits).float().cpu().numpy())
                val_pfam_logits.append(torch.sigmoid(pfam_logits).float().cpu().numpy())
        go_scores = np.vstack(val_go_logits)
        pfam_scores = np.vstack(val_pfam_logits)
        auprc_go = micro_auprc(y_go_val, go_scores, m_go_val)
        auprc_pfam = micro_auprc(y_pfam_val, pfam_scores, m_pfam_val)
        parts = [value for value in (auprc_go, auprc_pfam) if np.isfinite(value)]
        auprc_mean = float(np.mean(parts)) if parts else float("nan")
        train_loss = float(np.mean(losses)) if losses else float("nan")
        val_loss = float(np.mean(val_losses)) if val_losses else float("nan")
        scheduler.step(val_loss)
        lr = float(optimizer.param_groups[0]["lr"])
        row = {
            "epoch": epoch,
            "train_loss": train_loss,
            "val_loss": val_loss,
            "val_auprc_go": auprc_go,
            "val_auprc_pfam": auprc_pfam,
            "val_auprc_mean": auprc_mean,
            "lr": lr,
        }
        history.append(row)
        logger.info(
            "epoch %d train_loss=%.4f val_loss=%.4f val_auprc_go=%.4f val_auprc_pfam=%.4f mean=%.4f lr=%.2e",
            epoch,
            train_loss,
            val_loss,
            auprc_go,
            auprc_pfam,
            auprc_mean,
            lr,
        )
        if np.isfinite(auprc_mean) and auprc_mean > best_score + min_delta:
            best_score = auprc_mean
            stale = 0
            best_state = {key: value.detach().cpu().clone() for key, value in model.state_dict().items()}
        else:
            stale += 1
            if stale >= patience:
                logger.info("early stopping at epoch %d (best mean val micro-AUPRC %.4f)", epoch, best_score)
                break
    if best_state is None:
        raise RuntimeError("Training produced no finite validation AUPRC.")
    model.load_state_dict(best_state)
    return model, history


def fit_scaler(x_train: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    mean = x_train.mean(axis=0).astype(np.float32)
    std = x_train.std(axis=0).astype(np.float32)
    std[std < 1e-6] = 1.0
    return mean, std


def apply_scaler(x: np.ndarray, mean: np.ndarray, std: np.ndarray) -> np.ndarray:
    return ((x - mean) / std).astype(np.float32)


def positive_rates(y: np.ndarray, mask: np.ndarray) -> np.ndarray:
    keep = mask.astype(bool)
    if int(keep.sum()) == 0:
        return np.zeros(y.shape[1], dtype=np.float32)
    return y[keep].mean(axis=0).astype(np.float32)


def knn_scores(
    query: np.ndarray,
    train: np.ndarray,
    train_y: np.ndarray,
    k: int,
    batch_size: int = 4096,
) -> np.ndarray:
    """Cosine k-NN. Scores are similarity-weighted label averages.

    train is already restricted to rows whose head mask is 1.
    Similarity is clipped at 0. If every neighbour has similarity 0, the
    score falls back to a uniform average of those neighbours.
    Uses faiss IndexFlatIP when faiss imports; otherwise a NumPy matmul.
    """
    n_terms = train_y.shape[1] if train_y.ndim == 2 else 0
    if len(train) == 0 or len(query) == 0:
        return np.zeros((len(query), n_terms), dtype=np.float32)
    k_use = min(k, len(train))
    train_norm = np.ascontiguousarray(_l2_normalize(train.astype(np.float32)))
    labels_all = np.ascontiguousarray(train_y.astype(np.float32))
    torch_scores = _knn_scores_torch(query, train_norm, labels_all, k_use, max(batch_size, 8192))
    if torch_scores is not None:
        _announce_knn("torch-cuda")
        return torch_scores
    try:
        import faiss
    except ImportError:
        faiss = None
    index = None
    if faiss is not None:
        index = faiss.IndexFlatIP(train_norm.shape[1])
        index.add(train_norm)
        _announce_knn("faiss")
    else:
        _announce_knn("numpy")
    out = np.zeros((len(query), n_terms), dtype=np.float32)
    for start in range(0, len(query), batch_size):
        block = np.ascontiguousarray(query[start : start + batch_size], dtype=np.float32)
        block_norm = np.ascontiguousarray(_l2_normalize(block))
        if index is not None:
            gathered_sim, neighbors = index.search(block_norm, k_use)
        else:
            similarity = block_norm @ train_norm.T
            neighbors = np.argpartition(-similarity, k_use - 1, axis=1)[:, :k_use]
            gathered_sim = np.take_along_axis(similarity, neighbors, axis=1)
        weights = np.clip(gathered_sim, 0.0, None).astype(np.float32)
        weight_sum = weights.sum(axis=1, keepdims=True)
        uniform = np.full_like(weights, 1.0 / k_use)
        weights = np.where(weight_sum > 0, weights / np.maximum(weight_sum, 1e-12), uniform)
        labels = labels_all[neighbors]
        out[start : start + len(block)] = (labels * weights[:, :, None]).sum(axis=1)
    return out


def _announce_knn(backend: str) -> None:
    if getattr(_announce_knn, "done", False):
        return
    print(f"k-NN backend={backend}", flush=True)
    _announce_knn.done = True


def _knn_scores_torch(query, train_norm, labels_all, k_use: int, batch_size: int):
    """Exact cosine k-NN on the GPU. Returns None when CUDA is unavailable."""
    import torch

    if not torch.cuda.is_available():
        return None
    device = torch.device("cuda")
    try:
        train_t = torch.from_numpy(train_norm).to(device)
        labels_t = torch.from_numpy(labels_all).to(device)
    except torch.cuda.OutOfMemoryError:
        torch.cuda.empty_cache()
        return None
    out = np.empty((len(query), labels_all.shape[1]), dtype=np.float32)
    start = 0
    current = batch_size
    while start < len(query):
        stop = min(start + current, len(query))
        try:
            block = torch.from_numpy(np.ascontiguousarray(query[start:stop], dtype=np.float32)).to(device)
            block = torch.nn.functional.normalize(block, dim=1)
            similarity = block @ train_t.T
            values, neighbors = torch.topk(similarity, k_use, dim=1)
            weights = values.clamp(min=0)
            weight_sum = weights.sum(dim=1, keepdim=True)
            uniform = torch.full_like(weights, 1.0 / k_use)
            weights = torch.where(weight_sum > 0, weights / weight_sum.clamp(min=1e-12), uniform)
            gathered = labels_t[neighbors]
            scores = (gathered * weights.unsqueeze(-1)).sum(dim=1)
            out[start:stop] = scores.float().cpu().numpy()
            start = stop
        except torch.cuda.OutOfMemoryError:
            torch.cuda.empty_cache()
            if current <= 256:
                raise
            current //= 2
    return out


def _l2_normalize(x: np.ndarray) -> np.ndarray:
    norms = np.linalg.norm(x, axis=1, keepdims=True)
    norms[norms == 0] = 1.0
    return x / norms


def composition_features(sequences: list[str]) -> np.ndarray:
    """20 amino-acid frequencies, 400 dipeptide frequencies, log(length)."""
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    index = {aa: i for i, aa in enumerate(alphabet)}
    out = np.zeros((len(sequences), 421), dtype=np.float32)
    for row, seq in enumerate(sequences):
        length = len(seq)
        if length == 0:
            continue
        counts = np.zeros(20, dtype=np.float32)
        for char in seq:
            pos = index.get(char)
            if pos is not None:
                counts[pos] += 1
        out[row, :20] = counts / length
        if length >= 2:
            dipeptides = np.zeros(400, dtype=np.float32)
            for left, right in zip(seq, seq[1:]):
                i = index.get(left)
                j = index.get(right)
                if i is None or j is None:
                    continue
                dipeptides[i * 20 + j] += 1
            out[row, 20:420] = dipeptides / (length - 1)
        out[row, 420] = np.log(length)
    return out
