"""Step 13. Freeze GO text embeddings. The encoder is not trained."""

from __future__ import annotations

import argparse
import sys

import numpy as np
import pandas as pd

import common
import model


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    log = common.get_logger("13_embed_go_text", cfg["paths"]["logs"] / "13_embed_go_text.log")
    text_dir = cfg["paths"]["work"] / "text"
    frame = pd.read_csv(text_dir / "go_text.tsv", sep="\t")
    if frame["go_id"].duplicated().any() or frame["term_idx"].tolist() != list(range(len(frame))):
        log.error("go_text.tsv order is not the fixed vocabulary order")
        sys.exit(1)
    path = common.text_model_path(cfg)
    if not (path / "model.safetensors").is_file():
        log.error("pinned text model missing at %s", path)
        sys.exit(1)
    import os

    os.environ["TRANSFORMERS_OFFLINE"] = "1"
    os.environ["HF_HUB_OFFLINE"] = "1"
    from sentence_transformers import SentenceTransformer

    device = "cuda" if _cuda() else "cpu"
    encoder = SentenceTransformer(str(path), device=device, local_files_only=True)
    encoder.eval()
    texts = frame["final_text"].tolist()
    first = _encode(encoder, texts)
    second = _encode(encoder, texts[:8])
    if first.shape[0] != len(texts):
        log.error("encoder dropped terms: %s vs %d", first.shape, len(texts))
        sys.exit(1)
    expected = int(cfg["text_expected_dim"])
    if first.shape[1] != expected:
        log.error("text dim %s != expected %s", first.shape[1], expected)
        sys.exit(1)
    if not np.isfinite(first).all():
        log.error("text embeddings contain non-finite values")
        sys.exit(1)
    delta = float(np.max(np.abs(first[:8] - second)))
    log.info("repeat-encode max abs diff=%.3e", delta)
    if delta > 1e-5:
        log.error("text encoder is not repeatable within 1e-5")
        sys.exit(1)
    np.save(text_dir / "go_embeddings.npy", first.astype(np.float32))
    (text_dir / "go_embedding_ids.txt").write_text("".join(f"{term}\n" for term in frame["go_id"]))
    rng = np.random.default_rng(int(cfg["seed"]))
    random_vec = rng.normal(size=first.shape).astype(np.float32)
    random_vec /= np.linalg.norm(random_vec, axis=1, keepdims=True).clip(min=1e-8)
    np.save(text_dir / "go_embeddings_random.npy", random_vec)
    perm, fixed = model.derangement(len(frame), int(cfg["seed"]))
    shuffled = first[perm].astype(np.float32)
    np.save(text_dir / "go_embeddings_shuffled.npy", shuffled)
    common.write_json(
        text_dir / "text_controls.json",
        {
            "random_seed": int(cfg["seed"]),
            "random_distribution": "normal(0,1) then L2 row-normalize",
            "shuffle_seed": int(cfg["seed"]),
            "shuffle_fixed_points_before_repair": fixed,
            "shuffle_fixed_points_after_repair": 0,
            "permutation": perm.tolist(),
        },
    )
    manifest = {
        "model": cfg["text_model"],
        "revision": cfg["text_model_revision"],
        "license": cfg["text_model_license"],
        "local_path": str(path),
        "output_dim": int(first.shape[1]),
        "n_terms": int(first.shape[0]),
        "local_files_only": True,
        "normalize_module_in_shipped_model": True,
        "weights_sha256": common.sha256_file(path / "model.safetensors"),
        "repeat_max_abs_diff": delta,
        "device": device,
    }
    common.write_json(text_dir / "text_encoder_manifest.json", manifest)
    log.info("wrote embeddings %s", first.shape)
    common.atomic_write_text(text_dir / "13_embed_go_text.done", "ok\n")


def _encode(encoder, texts: list[str]) -> np.ndarray:
    import torch

    with torch.no_grad():
        array = encoder.encode(texts, batch_size=64, convert_to_numpy=True, show_progress_bar=False, normalize_embeddings=False)
    return np.asarray(array, dtype=np.float32)


def _cuda() -> bool:
    import torch

    return bool(torch.cuda.is_available())


if __name__ == "__main__":
    main()
