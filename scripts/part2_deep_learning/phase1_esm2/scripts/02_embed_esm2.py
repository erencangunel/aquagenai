#!/usr/bin/env python3
"""Step 2. Frozen ESM-2 mean embeddings, one species at a time."""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np

import common


def _allow_fair_esm_torch_load() -> None:
    """fair-esm checkpoints pickle argparse.Namespace.

    PyTorch 2.6 defaults torch.load to weights_only=True and rejects that
    object. This process only loads the official ESM-2 checkpoint.
    """
    import torch

    if getattr(torch.load, "_teleost_wrapped", False):
        return
    original = torch.load

    def _load(*args, **kwargs):
        kwargs["weights_only"] = False
        return original(*args, **kwargs)

    _load._teleost_wrapped = True
    torch.load = _load


def download_weights() -> None:
    import esm

    _allow_fair_esm_torch_load()
    esm.pretrained.esm2_t33_650M_UR50D()


def load_esm(repr_layer: int):
    import esm
    import torch

    _allow_fair_esm_torch_load()
    model, alphabet = esm.pretrained.esm2_t33_650M_UR50D()
    model.eval()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    if device.type == "cuda":
        major, _minor = torch.cuda.get_device_capability(device)
        dtype = torch.bfloat16 if major >= 8 else torch.float16
    else:
        dtype = torch.float32
    model = model.to(device=device, dtype=dtype)
    converter = alphabet.get_batch_converter()
    return model, converter, device, dtype, repr_layer


def _embed_token_batch(model, converter, sequences: list[str], device, dtype, repr_layer: int) -> np.ndarray:
    import torch

    batch = [(str(i), seq) for i, seq in enumerate(sequences)]
    _labels, strings, tokens = converter(batch)
    for original, converted in zip(sequences, strings):
        if converted != original:
            raise RuntimeError("ESM batch converter altered a window; refusing to embed a truncated sequence")
    tokens = tokens.to(device)
    with torch.no_grad():
        output = model(tokens, repr_layers=[repr_layer], return_contacts=False)
    representation = output["representations"][repr_layer]
    vectors = np.empty((len(sequences), representation.shape[-1]), dtype=np.float32)
    for i, seq in enumerate(strings):
        length = len(seq)
        residue = representation[i, 1 : length + 1]
        if residue.shape[0] != length:
            raise RuntimeError(f"residue axis {residue.shape[0]} != sequence length {length}")
        vectors[i] = residue.float().mean(dim=0).cpu().numpy()
    return vectors


def embed_windows(model, converter, windows: list[dict], device, dtype, repr_layer: int, budget: int, log) -> int:
    """Fill windows[i]['vector']. Returns the toks budget actually used after OOM retries."""
    order = sorted(range(len(windows)), key=lambda i: len(windows[i]["seq"]))
    cursor = 0

    def run(indices: list[int], local_budget: int) -> int:
        if not indices:
            return local_budget
        sequences = [windows[i]["seq"] for i in indices]
        cost = sum(len(seq) + 2 for seq in sequences)
        if cost > local_budget and len(indices) > 1:
            mid = len(indices) // 2
            local_budget = run(indices[:mid], local_budget)
            return run(indices[mid:], local_budget)
        try:
            vectors = _embed_token_batch(model, converter, sequences, device, dtype, repr_layer)
        except Exception as exc:
            import torch

            oom = isinstance(exc, torch.cuda.OutOfMemoryError) or "out of memory" in str(exc).lower()
            if not oom:
                raise
            torch.cuda.empty_cache()
            if len(indices) == 1:
                raise RuntimeError(f"OOM on a single window of length {len(sequences[0])}") from exc
            local_budget = max(512, local_budget // 2)
            log.warning("CUDA OOM; toks_per_batch reduced to %d", local_budget)
            mid = len(indices) // 2
            local_budget = run(indices[:mid], local_budget)
            return run(indices[mid:], local_budget)
        if vectors.shape[1] != 1280:
            raise RuntimeError(f"expected 1280-d embeddings, got {vectors.shape[1]}")
        for index, vector in zip(indices, vectors):
            windows[index]["vector"] = vector
        return local_budget

    while cursor < len(order):
        batch: list[int] = []
        tokens = 0
        while cursor < len(order):
            index = order[cursor]
            cost = len(windows[index]["seq"]) + 2
            if batch and tokens + cost > budget:
                break
            batch.append(index)
            tokens += cost
            cursor += 1
        budget = run(batch, budget)
    return budget


def protein_vectors(ids: list[str], sequences: list[str], model, converter, device, dtype, cfg, log) -> tuple[np.ndarray, int]:
    window = int(cfg["embed"]["window"])
    stride = int(cfg["embed"]["stride"])
    budget = int(cfg["embed"]["toks_per_batch"])
    layer = int(cfg["embed"]["repr_layer"])
    pieces: list[dict] = []
    owners: list[int] = []
    n_windowed = 0
    for protein_index, (protein_id, raw) in enumerate(zip(ids, sequences)):
        cleaned = common.clean_sequence(raw)
        if not cleaned:
            raise RuntimeError(f"empty sequence after cleaning: {protein_id}")
        spans = common.windows(len(cleaned), window, stride)
        if len(spans) > 1:
            n_windowed += 1
        for start, end in spans:
            pieces.append({"seq": cleaned[start:end], "weight": float(end - start), "protein": protein_index})
            owners.append(protein_index)
    log.info("windows=%d proteins_windowed=%d toks_per_batch=%d", len(pieces), n_windowed, budget)
    budget = embed_windows(model, converter, pieces, device, dtype, layer, budget, log)
    acc = np.zeros((len(ids), 1280), dtype=np.float64)
    weight = np.zeros(len(ids), dtype=np.float64)
    for piece in pieces:
        if "vector" not in piece:
            raise RuntimeError("a window was not embedded")
        acc[piece["protein"]] += piece["vector"] * piece["weight"]
        weight[piece["protein"]] += piece["weight"]
    if np.any(weight <= 0):
        raise RuntimeError("a protein received zero embedding weight")
    return (acc / weight[:, None]).astype(np.float32), n_windowed


def sanity_check(ids, sequences, matrix, model, converter, device, dtype, cfg, log) -> None:
    rng = np.random.default_rng(int(cfg["seed"]))
    n_check = min(int(cfg["embed"]["sanity_n"]), len(ids))
    chosen = rng.choice(len(ids), size=n_check, replace=False)
    floor = float(cfg["embed"]["sanity_min_cosine"])
    for index in chosen:
        single, _n = protein_vectors(
            [ids[index]],
            [sequences[index]],
            model,
            converter,
            device,
            dtype,
            cfg,
            log,
        )
        score = common.cosine(matrix[index], single[0])
        log.info("sanity %s cosine=%.6f", ids[index], score)
        if score <= floor:
            raise RuntimeError(f"sanity cosine {score:.6f} <= {floor} for {ids[index]}")


def outputs_ok(npy_path: Path, ids_path: Path, n_proteins: int) -> bool:
    if not npy_path.exists() or not ids_path.exists():
        return False
    ids = [line for line in ids_path.read_text().splitlines() if line]
    array = np.load(npy_path, mmap_mode="r")
    return len(ids) == n_proteins and array.shape == (n_proteins, 1280) and array.dtype == np.float16


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    parser.add_argument("--species", default=None)
    parser.add_argument("--download-only", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    common.ensure_dirs(cfg)
    common.set_seeds(int(cfg["seed"]))
    if args.download_only:
        download_weights()
        print("ESM-2 weights downloaded")
        return
    species_list = common.species_from_fasta(cfg["paths"]["data"])
    species = args.species
    if species is None and "SLURM_ARRAY_TASK_ID" in __import__("os").environ:
        species = species_list[int(__import__("os").environ["SLURM_ARRAY_TASK_ID"])]
    if species is None:
        raise SystemExit("pass --species or run under a SLURM array")
    if species not in species_list:
        raise SystemExit(f"unknown species {species}")
    log = common.get_logger(f"02_{species}", cfg["paths"]["logs"] / f"02_embed_{species}.log")
    fasta = cfg["paths"]["data"] / "proteins_canonical" / f"{species}.fa"
    ids, sequences = common.load_species_fasta(fasta)
    npy_path = cfg["paths"]["work"] / "emb" / f"{species}.npy"
    ids_path = cfg["paths"]["work"] / "emb" / f"{species}.ids.txt"
    model, converter, device, dtype, _layer = load_esm(int(cfg["embed"]["repr_layer"]))
    log.info("device=%s dtype=%s proteins=%d", device, dtype, len(ids))
    if args.force or not outputs_ok(npy_path, ids_path, len(ids)):
        started = time.perf_counter()
        matrix, n_windowed = protein_vectors(ids, sequences, model, converter, device, dtype, cfg, log)
        if not np.isfinite(matrix).all():
            raise RuntimeError("embedding contains NaN or inf")
        np.save(npy_path, matrix.astype(np.float16))
        ids_path.write_text("".join(f"{protein_id}\n" for protein_id in ids))
        elapsed = time.perf_counter() - started
        log.info(
            "wrote %s rows=%d windowed_proteins=%d seconds=%.1f proteins_per_s=%.2f",
            npy_path,
            len(ids),
            n_windowed,
            elapsed,
            len(ids) / elapsed if elapsed else float("nan"),
        )
    else:
        log.info("existing embedding has the right shape; running the sanity check")
    saved_ids = [line for line in ids_path.read_text().splitlines() if line]
    if saved_ids != ids:
        raise RuntimeError("embedding id order does not match the FASTA")
    saved = np.load(npy_path).astype(np.float32)
    if saved.shape != (len(ids), 1280):
        raise RuntimeError(f"saved shape {saved.shape} != {(len(ids), 1280)}")
    if not np.isfinite(saved).all():
        raise RuntimeError("saved embedding contains NaN or inf")
    sanity_check(ids, sequences, saved, model, converter, device, dtype, cfg, log)
    log.info("species %s passed", species)


if __name__ == "__main__":
    main()
