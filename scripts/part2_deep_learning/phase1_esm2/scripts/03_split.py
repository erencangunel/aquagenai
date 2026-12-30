#!/usr/bin/env python3
"""Step 3. HOG-grouped 80/10/10 split of consensus proteins."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd
from sklearn.model_selection import GroupShuffleSplit

import common


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    common.ensure_dirs(cfg)
    common.set_seeds(int(cfg["seed"]))
    log = common.get_logger("03_split", cfg["paths"]["logs"] / "03_split.log")
    proteins = pd.read_parquet(cfg["paths"]["work"] / "index" / "proteins.parquet")
    consensus = proteins.loc[proteins["set"] == "consensus"].reset_index(drop=True)
    if consensus.empty:
        raise SystemExit("no consensus proteins; refusing to split")
    if (consensus["species"] == "spotted_gar").any():
        raise SystemExit("spotted_gar is in the consensus set; refusing to train on it")
    groups = consensus["hog"].astype(str).to_numpy()
    indices = np.arange(len(consensus))
    seed = int(cfg["seed"])
    holdout = float(cfg["split"]["holdout_fraction"])
    within = float(cfg["split"]["test_within_holdout"])
    outer = GroupShuffleSplit(n_splits=1, test_size=holdout, random_state=seed)
    train_idx, hold_idx = next(outer.split(indices, groups=groups))
    inner = GroupShuffleSplit(n_splits=1, test_size=within, random_state=seed)
    val_rel, test_rel = next(inner.split(hold_idx, groups=groups[hold_idx]))
    val_idx = hold_idx[val_rel]
    test_idx = hold_idx[test_rel]
    split = pd.Series("train", index=consensus.index)
    split.iloc[val_idx] = "val"
    split.iloc[test_idx] = "test"
    consensus = consensus.assign(split=split.to_numpy())
    common.assert_hogs_disjoint(
        {
            "train": consensus.loc[consensus["split"] == "train", "hog"],
            "val": consensus.loc[consensus["split"] == "val", "hog"],
            "test": consensus.loc[consensus["split"] == "test", "hog"],
        }
    )
    out = consensus[["protein_id", "species", "hog", "split"]].reset_index(drop=True)
    path = cfg["paths"]["work"] / "split" / "split.parquet"
    out.to_parquet(path, index=False)
    log.info("wrote %s", path)
    for name, part in out.groupby("split"):
        log.info(
            "split %s proteins=%d hogs=%d fraction=%.4f",
            name,
            len(part),
            part["hog"].nunique(),
            len(part) / len(out),
        )
        counts = part["species"].value_counts()
        log.info("species distribution %s: %s", name, counts.to_dict())
    common.record_step(
        cfg,
        "03_split",
        {
            "n_consensus": int(len(out)),
            "counts": {name: int((out["split"] == name).sum()) for name in ("train", "val", "test")},
            "hogs": {name: int(out.loc[out["split"] == name, "hog"].nunique()) for name in ("train", "val", "test")},
        },
    )


if __name__ == "__main__":
    main()
