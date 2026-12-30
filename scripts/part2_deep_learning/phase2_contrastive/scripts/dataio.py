"""Read-only access to Phase 1 matrices. Row order is checked, never assumed."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

import common


def phase1(cfg: dict) -> Path:
    return Path(cfg["phase1_root"])


def read_terms(path: Path) -> list[str]:
    return [line.strip() for line in path.read_text().splitlines() if line.strip()]


def load_proteins(cfg: dict) -> pd.DataFrame:
    return pd.read_parquet(phase1(cfg) / "work" / "index" / "proteins.parquet")


def load_split(cfg: dict) -> pd.DataFrame:
    return pd.read_parquet(phase1(cfg) / "work" / "split" / "split.parquet")


def load_terms(cfg: dict) -> list[str]:
    return read_terms(phase1(cfg) / "work" / "labels" / "go_slim_terms.txt")


def load_labels(cfg: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    with np.load(phase1(cfg) / "work" / "labels" / "Y_go.npz", allow_pickle=True) as store:
        y = np.asarray(store["Y"])
        ids = store["protein_id"].astype(str)
        terms = [str(term) for term in store["terms"].tolist()]
    mask = pd.read_parquet(phase1(cfg) / "work" / "labels" / "mask.parquet")
    if terms != load_terms(cfg):
        raise RuntimeError("Y_go terms differ from go_slim_terms.txt")
    if not np.array_equal(ids, mask["protein_id"].astype(str).to_numpy()):
        raise RuntimeError("Y_go protein_id order differs from mask.parquet")
    return y, ids, mask["mask_go"].to_numpy().astype(bool)


def load_scaler(cfg: dict) -> tuple[np.ndarray, np.ndarray]:
    store = np.load(phase1(cfg) / "work" / "models" / "scaler.npz")
    return store["mean"].astype(np.float32), store["std"].astype(np.float32)


def embedding_index(cfg: dict) -> dict[str, tuple[str, int]]:
    mapping: dict[str, tuple[str, int]] = {}
    emb = phase1(cfg) / "work" / "emb"
    for path in sorted(emb.glob("*.ids.txt")):
        species = path.name[: -len(".ids.txt")]
        for row, protein_id in enumerate(path.read_text().splitlines()):
            if protein_id:
                mapping[protein_id] = (species, row)
    return mapping


class EmbeddingStore:
    def __init__(self, cfg: dict):
        self.cfg = cfg
        self.index = embedding_index(cfg)
        self._maps: dict[str, np.ndarray] = {}

    def _array(self, species: str) -> np.ndarray:
        if species not in self._maps:
            path = phase1(self.cfg) / "work" / "emb" / f"{species}.npy"
            self._maps[species] = np.load(path, mmap_mode="r")
        return self._maps[species]

    def rows(self, protein_ids: list[str]) -> np.ndarray:
        missing = [protein_id for protein_id in protein_ids if protein_id not in self.index]
        if missing:
            raise RuntimeError(f"{len(missing)} proteins have no embedding, e.g. {missing[0]}")
        grouped: dict[str, list[tuple[int, int]]] = {}
        for row, protein_id in enumerate(protein_ids):
            species, emb_row = self.index[protein_id]
            grouped.setdefault(species, []).append((row, emb_row))
        out = np.empty((len(protein_ids), int(self.cfg["protein_dim"])), dtype=np.float32)
        for species, pairs in grouped.items():
            array = self._array(species)
            dest = np.array([row for row, _ in pairs], dtype=np.int64)
            src = np.array([col for _, col in pairs], dtype=np.int64)
            out[dest] = np.asarray(array[src], dtype=np.float32)
        return out


def apply_scaler(x: np.ndarray, mean: np.ndarray, std: np.ndarray) -> np.ndarray:
    return ((x - mean) / std).astype(np.float32)


def run_dir(cfg: dict, model: str, seed: int, lam: float) -> Path:
    name = f"seed_{seed}/lambda_{lam:g}"
    path = cfg["paths"]["work"] / "models" / model / name
    path.mkdir(parents=True, exist_ok=True)
    return path
