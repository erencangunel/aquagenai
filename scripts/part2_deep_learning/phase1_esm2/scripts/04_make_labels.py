#!/usr/bin/env python3
"""Step 4. GO-slim and Pfam label spaces from the training split only."""

from __future__ import annotations

import argparse
import os
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

import common


def load_slim_mapper(go_basic: Path, go_slim: Path):
    from goatools.obo_parser import GODag
    from goatools.mapslim import mapslim

    devnull = open(os.devnull, "w")
    godag = GODag(str(go_basic), optional_attrs={"relationship"}, prt=devnull, load_obsolete=False)
    slimdag = GODag(str(go_slim), optional_attrs={"relationship"}, prt=devnull, load_obsolete=False)
    cache: dict[str, set[str]] = {}

    def to_slim(term: str, roots: set[str]) -> set[str]:
        cached = cache.get(term)
        if cached is not None:
            return cached
        if term not in godag:
            cache[term] = set()
            return cache[term]
        try:
            direct, ancestors = mapslim(term, godag, slimdag)
            mapped = set()
            for item in list(direct) + list(ancestors):
                item_id = item if isinstance(item, str) else getattr(item, "id", str(item))
                if item_id not in roots:
                    mapped.add(item_id)
        except Exception:
            mapped = set()
        cache[term] = mapped
        return mapped

    return to_slim, cache


def as_terms(value) -> list[str]:
    """Parquet reloads list columns as ndarrays. An ndarray has no truth value."""
    if value is None:
        return []
    if isinstance(value, np.ndarray):
        if value.size == 0:
            return []
        return [str(item) for item in value.tolist() if item is not None and str(item)]
    if isinstance(value, (list, tuple, set)):
        return [str(item) for item in value if item is not None and str(item)]
    if isinstance(value, float) and np.isnan(value):
        return []
    text = str(value)
    return [text] if text and text != "nan" else []


def ranked(counter: Counter, limit: int | None) -> list[tuple[str, int]]:
    ordered = sorted(counter.items(), key=lambda item: (-item[1], item[0]))
    if limit is not None:
        ordered = ordered[:limit]
    return ordered


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    common.ensure_dirs(cfg)
    common.set_seeds(int(cfg["seed"]))
    log = common.get_logger("04_make_labels", cfg["paths"]["logs"] / "04_make_labels.log")
    proteins = pd.read_parquet(cfg["paths"]["work"] / "index" / "proteins.parquet")
    split = pd.read_parquet(cfg["paths"]["work"] / "split" / "split.parquet")
    train_ids = set(split.loc[split["split"] == "train", "protein_id"])
    is_train = proteins["protein_id"].isin(train_ids).to_numpy()
    log.info("train proteins in index=%d", int(is_train.sum()))
    roots = set(cfg["labels"]["go_roots"])
    mapper, cache = load_slim_mapper(
        cfg["paths"]["data"] / "go" / "go-basic.obo",
        cfg["paths"]["data"] / "go" / "goslim_generic.obo",
    )
    go_lists = [as_terms(value) for value in proteins["go_raw"].tolist()]
    pfam_lists = [as_terms(value) for value in proteins["pfam_raw"].tolist()]
    go_counts: Counter = Counter()
    pfam_counts: Counter = Counter()
    unknown_go = 0
    for train_row, go_raw, pfam_raw in zip(is_train, go_lists, pfam_lists):
        if not train_row:
            continue
        if go_raw:
            slim: set[str] = set()
            for term in go_raw:
                mapped = mapper(term, roots)
                if not mapped:
                    unknown_go += 1
                slim |= mapped
            go_counts.update(slim)
        if pfam_raw:
            pfam_counts.update(set(pfam_raw))
    min_pos = int(cfg["labels"]["go_min_train_positives"])
    go_ranked = [(term, count) for term, count in ranked(go_counts, None) if count >= min_pos]
    pfam_ranked = ranked(pfam_counts, int(cfg["labels"]["pfam_top_k"]))
    if not go_ranked or not pfam_ranked:
        raise SystemExit(f"empty label space go={len(go_ranked)} pfam={len(pfam_ranked)}")
    go_terms = [term for term, _count in go_ranked]
    pfam_terms = [term for term, _count in pfam_ranked]
    log.info("GO-slim terms with >=%d train positives: %d", min_pos, len(go_terms))
    log.info("rarest kept GO term %s count=%d", go_terms[-1], go_ranked[-1][1])
    log.info("Pfam terms kept=%d; 1000th (last) positive count=%d", len(pfam_terms), pfam_ranked[-1][1])
    log.info("unique GO terms seen while mapping=%d unmapped annotations=%d", len(cache), unknown_go)
    label_dir = cfg["paths"]["work"] / "labels"
    (label_dir / "go_slim_terms.txt").write_text("".join(f"{term}\n" for term in go_terms))
    (label_dir / "pfam_terms.txt").write_text("".join(f"{term}\n" for term in pfam_terms))

    go_index = {term: i for i, term in enumerate(go_terms)}
    pfam_index = {term: i for i, term in enumerate(pfam_terms)}
    n = len(proteins)
    y_go = np.zeros((n, len(go_terms)), dtype=np.uint8)
    y_pfam = np.zeros((n, len(pfam_terms)), dtype=np.uint8)
    mask_go = np.zeros(n, dtype=np.uint8)
    mask_pfam = np.zeros(n, dtype=np.uint8)
    for i, (go_raw, pfam_raw) in enumerate(zip(go_lists, pfam_lists)):
        if go_raw:
            mask_go[i] = 1
            for term in go_raw:
                for slim_term in mapper(term, roots):
                    column = go_index.get(slim_term)
                    if column is not None:
                        y_go[i, column] = 1
        if pfam_raw:
            mask_pfam[i] = 1
            for term in pfam_raw:
                column = pfam_index.get(term)
                if column is not None:
                    y_pfam[i, column] = 1
    protein_ids = proteins["protein_id"].to_numpy()
    np.savez_compressed(label_dir / "Y_go.npz", Y=y_go, protein_id=protein_ids, terms=np.array(go_terms))
    np.savez_compressed(label_dir / "Y_pfam.npz", Y=y_pfam, protein_id=protein_ids, terms=np.array(pfam_terms))
    mask = pd.DataFrame({"protein_id": protein_ids, "mask_go": mask_go.astype(bool), "mask_pfam": mask_pfam.astype(bool)})
    mask.to_parquet(label_dir / "mask.parquet", index=False)
    log.info(
        "mask_go=1 %d (%.2f%%) mask_pfam=1 %d (%.2f%%)",
        int(mask_go.sum()),
        100.0 * mask_go.mean(),
        int(mask_pfam.sum()),
        100.0 * mask_pfam.mean(),
    )
    log.info("train GO positives per term: min=%d median=%.0f max=%d", go_ranked[-1][1], np.median([c for _, c in go_ranked]), go_ranked[0][1])
    common.record_step(
        cfg,
        "04_make_labels",
        {
            "n_go": len(go_terms),
            "n_pfam": len(pfam_terms),
            "pfam_last_positive_count": int(pfam_ranked[-1][1]),
            "go_min_positive_count": int(go_ranked[-1][1]),
            "mask_go": int(mask_go.sum()),
            "mask_pfam": int(mask_pfam.sum()),
        },
    )


if __name__ == "__main__":
    main()
