"""Load index, labels, split, and embeddings aligned to a protein-id list."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

import common


def load_index(cfg: dict) -> pd.DataFrame:
    path = cfg["paths"]["work"] / "index" / "proteins.parquet"
    frame = pd.read_parquet(path)
    return frame


def load_split(cfg: dict) -> pd.DataFrame:
    return pd.read_parquet(cfg["paths"]["work"] / "split" / "split.parquet")


def load_terms(cfg: dict) -> tuple[list[str], list[str]]:
    labels = cfg["paths"]["work"] / "labels"
    return common.read_term_list(labels / "go_slim_terms.txt"), common.read_term_list(labels / "pfam_terms.txt")


def load_labels(cfg: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray, pd.DataFrame]:
    labels = cfg["paths"]["work"] / "labels"
    # protein_id was saved as an object array. NumPy 2 refuses that unless
    # allow_pickle is set. These files are written by this pipeline.
    go = np.load(labels / "Y_go.npz", allow_pickle=True)
    pfam = np.load(labels / "Y_pfam.npz", allow_pickle=True)
    if not np.array_equal(go["protein_id"], pfam["protein_id"]):
        raise RuntimeError("GO and Pfam label rows are not aligned")
    mask = pd.read_parquet(labels / "mask.parquet")
    if not np.array_equal(mask["protein_id"].to_numpy(), go["protein_id"]):
        raise RuntimeError("mask rows are not aligned with label matrices")
    return go["Y"], pfam["Y"], go["protein_id"], mask


def take_rows(protein_ids: np.ndarray, wanted: list[str], *arrays: np.ndarray) -> list[np.ndarray]:
    position = {protein_id: i for i, protein_id in enumerate(protein_ids.tolist())}
    missing = [protein_id for protein_id in wanted if protein_id not in position]
    if missing:
        raise RuntimeError(f"{len(missing)} proteins are missing from the label matrix, e.g. {missing[0]}")
    index = np.array([position[protein_id] for protein_id in wanted], dtype=np.int64)
    return [array[index] for array in arrays]


def embedding_index(cfg: dict) -> dict[str, tuple[str, int]]:
    work = cfg["paths"]["work"] / "emb"
    mapping: dict[str, tuple[str, int]] = {}
    for path in sorted(work.glob("*.ids.txt")):
        species = path.name[: -len(".ids.txt")]
        ids = path.read_text().splitlines()
        for row, protein_id in enumerate(ids):
            mapping[protein_id] = (species, row)
    return mapping


def load_embeddings(cfg: dict, protein_ids: list[str], index: dict[str, tuple[str, int]] | None = None) -> np.ndarray:
    if index is None:
        index = embedding_index(cfg)
    missing = [protein_id for protein_id in protein_ids if protein_id not in index]
    if missing:
        raise RuntimeError(f"{len(missing)} proteins have no embedding, e.g. {missing[0]}")
    grouped: dict[str, list[tuple[int, int]]] = {}
    for row, protein_id in enumerate(protein_ids):
        species, emb_row = index[protein_id]
        grouped.setdefault(species, []).append((row, emb_row))
    out = np.empty((len(protein_ids), 1280), dtype=np.float32)
    emb_dir = cfg["paths"]["work"] / "emb"
    for species, pairs in grouped.items():
        array = np.load(emb_dir / f"{species}.npy", mmap_mode="r")
        rows = np.array([row for row, _ in pairs], dtype=np.int64)
        cols = np.array([col for _, col in pairs], dtype=np.int64)
        out[rows] = np.asarray(array[cols], dtype=np.float32)
    return out


def load_sequences(cfg: dict, protein_ids: list[str]) -> list[str]:
    needed = set(protein_ids)
    found: dict[str, str] = {}
    data = cfg["paths"]["data"]
    for species in common.species_from_fasta(data):
        ids, seqs = common.load_species_fasta(data / "proteins_canonical" / f"{species}.fa")
        for protein_id, seq in zip(ids, seqs):
            if protein_id in needed:
                found[protein_id] = common.clean_sequence(seq)
        if len(found) == len(needed):
            break
    missing = [protein_id for protein_id in protein_ids if protein_id not in found]
    if missing:
        raise RuntimeError(f"{len(missing)} sequences missing, e.g. {missing[0]}")
    return [found[protein_id] for protein_id in protein_ids]


def save_torch_model(path: Path, model, extra: dict) -> None:
    import torch

    payload = {"state_dict": model.state_dict(), **extra}
    path.parent.mkdir(parents=True, exist_ok=True)
    torch.save(payload, path)


def load_torch_model(path: Path, device: str = "cpu"):
    import torch

    from models import MLP

    try:
        payload = torch.load(path, map_location=device, weights_only=False)
    except TypeError:
        payload = torch.load(path, map_location=device)
    model = MLP(payload["in_dim"], payload["n_go"], payload["n_pfam"], payload["dropout"])
    model.load_state_dict(payload["state_dict"])
    model.eval()
    return model, payload
