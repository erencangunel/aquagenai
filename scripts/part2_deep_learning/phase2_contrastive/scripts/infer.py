"""Load a Phase 2 checkpoint and score standardized embeddings."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import torch

from model import SemanticModel


def load_checkpoint(path: Path, device: torch.device) -> tuple[SemanticModel, dict, np.ndarray]:
    state = torch.load(path, map_location=device, weights_only=False)
    text_name = {
        "P2_semantic_BCE": "go_embeddings.npy",
        "P2_semantic_CL": "go_embeddings.npy",
        "P2_random_CL": "go_embeddings_random.npy",
        "P2_shuffled_CL": "go_embeddings_shuffled.npy",
    }[state["model_name"]]
    text_path = Path(state["encoder_manifest"]).parent / text_name
    text = np.load(text_path).astype(np.float32)
    weight = state["model"]["protein.0.weight"]
    net = SemanticModel(
        int(weight.shape[1]),
        int(text.shape[1]),
        int(weight.shape[0]),
        int(state["model"]["protein.4.weight"].shape[0]),
        0.0,
        torch.zeros(text.shape[0]),
    )
    net.load_state_dict(state["model"])
    net.to(device)
    net.eval()
    return net, state, text


def probabilities(net: SemanticModel, text: np.ndarray, features: np.ndarray, device: torch.device, batch: int = 4096) -> np.ndarray:
    text_t = torch.tensor(text, dtype=torch.float32, device=device)
    use_bf16 = device.type == "cuda" and torch.cuda.is_bf16_supported()
    out = []
    with torch.no_grad():
        z_text = net.project_text(text_t)
        for start in range(0, len(features), batch):
            xb = torch.tensor(np.asarray(features[start : start + batch]), dtype=torch.float32, device=device)
            with torch.autocast(device_type=device.type, dtype=torch.bfloat16, enabled=use_bf16):
                z_protein = net.project_protein(xb)
                logits = net.scale() * (z_protein @ z_text.T) + net.bias
            out.append(torch.sigmoid(logits.float()).cpu().numpy())
    return np.concatenate(out, axis=0)
