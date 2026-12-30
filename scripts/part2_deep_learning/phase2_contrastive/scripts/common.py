"""Shared config and IO for Phase 2. Phase 1 files are never written."""

from __future__ import annotations

import hashlib
import json
import logging
import os
from pathlib import Path

import yaml

ROOT_KEYS = ("work", "results", "logs")


def project_root(config_path: Path) -> Path:
    return config_path.resolve().parent


def load_config(path: str | Path) -> dict:
    config_path = Path(path).resolve()
    with config_path.open() as handle:
        cfg = yaml.safe_load(handle)
    root = project_root(config_path)
    cfg["config_path"] = config_path
    cfg["phase2_root"] = root
    phase1 = Path(cfg["phase1_root"]).resolve()
    cfg["phase1_root"] = phase1
    cfg["paths"] = {key: (root / cfg["paths"][key]).resolve() for key in ROOT_KEYS}
    for key in ROOT_KEYS:
        cfg["paths"][key].mkdir(parents=True, exist_ok=True)
    return cfg


def get_logger(name: str, log_file: Path) -> logging.Logger:
    log_file.parent.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    logger.propagate = False
    formatter = logging.Formatter("%(asctime)s %(levelname)s %(message)s")
    file_handler = logging.FileHandler(log_file)
    file_handler.setFormatter(formatter)
    stream_handler = logging.StreamHandler()
    stream_handler.setFormatter(formatter)
    logger.addHandler(file_handler)
    logger.addHandler(stream_handler)
    return logger


def atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + f".{os.getpid()}.tmp")
    temporary.write_text(text)
    temporary.replace(path)


def write_json(path: Path, payload: dict) -> None:
    atomic_write_text(path, json.dumps(payload, indent=2, sort_keys=True) + "\n")


def sha256_file(path: Path, chunk: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            block = handle.read(chunk)
            if not block:
                break
            digest.update(block)
    return digest.hexdigest()


def file_fingerprint(path: Path, hash_content: bool = True) -> dict:
    stat = path.stat()
    record = {
        "path": str(path),
        "bytes": int(stat.st_size),
        "mtime_ns": int(stat.st_mtime_ns),
    }
    if hash_content:
        record["sha256"] = sha256_file(path)
    return record


def set_seeds(seed: int) -> None:
    import random

    import numpy as np

    random.seed(seed)
    np.random.seed(seed)
    os.environ["PYTHONHASHSEED"] = str(seed)


def text_model_path(cfg: dict) -> Path:
    raw = cfg.get("text_model_local_path")
    if not raw:
        raise RuntimeError("text_model_local_path is empty")
    path = Path(raw)
    if not path.is_absolute():
        path = cfg["phase2_root"] / path
    return path.resolve()


def jaccard(left: set[str], right: set[str]) -> float:
    if not left and not right:
        return 1.0
    union = left | right
    if not union:
        return 1.0
    return len(left & right) / len(union)


def config_fingerprint(cfg: dict) -> str:
    payload = {
        key: cfg[key]
        for key in (
            "seed",
            "protein_dim",
            "latent_dim",
            "hidden_dim",
            "dropout",
            "text_model",
            "text_model_revision",
            "batch_size",
            "lr",
            "weight_decay",
            "max_epochs",
            "plateau_patience",
            "plateau_factor",
            "early_stop_patience",
            "early_stop_min_delta",
            "contrastive_temperature",
            "lambda_primary",
            "lambda_candidates",
            "selection",
            "macro_min_positives",
        )
        if key in cfg
    }
    raw = json.dumps(payload, sort_keys=True, default=str)
    return hashlib.sha256(raw.encode()).hexdigest()


def term_list(value) -> list[str]:
    """Parquet reloads list columns as ndarrays. An ndarray has no truth value."""
    import numpy as np

    if value is None:
        return []
    if isinstance(value, float) and np.isnan(value):
        return []
    if isinstance(value, np.ndarray):
        if value.size == 0:
            return []
        return [str(item) for item in value.tolist() if item is not None and str(item)]
    if isinstance(value, (list, tuple, set)):
        return [str(item) for item in value if item is not None and str(item)]
    text = str(value)
    return [text] if text and text != "nan" else []
