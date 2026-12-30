"""Protein-function alignment model. The sentence encoder is not a parameter."""

from __future__ import annotations

import math

import numpy as np
import torch
from torch import nn


def l2_normalize(matrix: torch.Tensor, eps: float = 1e-8) -> torch.Tensor:
    return matrix / matrix.norm(dim=-1, keepdim=True).clamp_min(eps)


class SemanticModel(nn.Module):
    def __init__(self, protein_dim: int, text_dim: int, hidden_dim: int, latent_dim: int, dropout: float, bias_init: torch.Tensor):
        super().__init__()
        self.protein = nn.Sequential(
            nn.Linear(protein_dim, hidden_dim),
            nn.LayerNorm(hidden_dim),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden_dim, latent_dim),
        )
        self.text = nn.Sequential(
            nn.Linear(text_dim, latent_dim),
            nn.LayerNorm(latent_dim),
        )
        self.log_scale = nn.Parameter(torch.tensor(math.log(10.0), dtype=torch.float32))
        self.bias = nn.Parameter(bias_init.detach().float().clone())

    def scale(self) -> torch.Tensor:
        return self.log_scale.exp().clamp(1.0, 100.0)

    def project_protein(self, proteins: torch.Tensor) -> torch.Tensor:
        return l2_normalize(self.protein(proteins))

    def project_text(self, text: torch.Tensor) -> torch.Tensor:
        return l2_normalize(self.text(text))

    def forward(self, proteins: torch.Tensor, text: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        z_protein = self.project_protein(proteins)
        z_text = self.project_text(text)
        similarity = z_protein @ z_text.T
        logits = self.scale() * similarity + self.bias
        return logits, similarity


def contrastive_loss(similarity: torch.Tensor, labels: torch.Tensor, tau: float) -> torch.Tensor:
    """Multi-positive protein-to-function loss. Other known positives are not negatives."""
    positive = labels.bool()
    n_pos = positive.sum(dim=1)
    has_pos = n_pos > 0
    if int(has_pos.sum()) == 0:
        return similarity.new_zeros(())
    u = similarity / tau
    neg_u = u.masked_fill(positive, float("-inf"))
    has_neg = torch.isfinite(neg_u).any(dim=1)
    lse_neg = torch.logsumexp(neg_u, dim=1, keepdim=True)
    log_q = u - torch.logaddexp(u, lse_neg)
    log_q = log_q.masked_fill(~positive, 0.0)
    per = -(log_q.sum(dim=1) / n_pos.clamp(min=1).float())
    active = has_pos
    # All-positive rows contribute 0 and stay in the mean.
    per = torch.where(has_neg, per, torch.zeros_like(per))
    return per[active].mean()


def bce_loss(logits: torch.Tensor, labels: torch.Tensor) -> torch.Tensor:
    return nn.functional.binary_cross_entropy_with_logits(logits, labels.float())


def logit(p: np.ndarray) -> np.ndarray:
    p = np.clip(p.astype(np.float64), 1e-4, 1.0 - 1e-4)
    return np.log(p / (1.0 - p)).astype(np.float32)


def derangement(n: int, seed: int) -> tuple[np.ndarray, int]:
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)
    fixed = int(np.sum(perm == np.arange(n)))
    for index in range(n):
        if perm[index] != index:
            continue
        swap = (index + 1) % n
        perm[index], perm[swap] = perm[swap], perm[index]
    if int(np.sum(perm == np.arange(n))) != 0 or len(set(perm.tolist())) != n:
        raise RuntimeError("derangement repair failed")
    return perm.astype(np.int64), fixed


class Phase1MLP(nn.Module):
    """Read-only copy of the Phase 1 trunk. Used to rescore, not to retrain."""

    def __init__(self, in_dim: int, n_go: int, n_pfam: int, dropout: float):
        super().__init__()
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

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.head_go(self.trunk(x))
