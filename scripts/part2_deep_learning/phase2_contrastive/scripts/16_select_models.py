"""Step 16. Lock the validation-only semantic_CL choice. Test files are not read."""

from __future__ import annotations

import argparse
import hashlib
import json
import sys

import pandas as pd

import common


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    log = common.get_logger("16_select", cfg["paths"]["logs"] / "16_select_models.log")
    root = cfg["paths"]["work"] / "models" / "P2_semantic_CL" / "seed_42"
    rows = []
    for lam in cfg["lambda_candidates"]:
        path = root / f"lambda_{float(lam):g}" / "history.tsv"
        if not path.is_file():
            log.error("missing validation history %s", path)
            sys.exit(1)
        history = pd.read_csv(path, sep="\t")
        best = _best_row(history, float(cfg["selection"]["near_tie_delta"]))
        checkpoint = path.parent / "best.pt"
        rows.append(
            {
                "model": "P2_semantic_CL",
                "seed": 42,
                "lambda": float(lam),
                "epoch": int(best["epoch"]),
                "val_micro": float(best["val_micro"]),
                "val_macro": float(best["val_macro"]),
                "checkpoint": str(checkpoint),
                "checkpoint_sha256": common.sha256_file(checkpoint),
            }
        )
    frame = pd.DataFrame(rows).sort_values(["val_micro", "val_macro", "lambda"], ascending=[False, False, True])
    chosen = frame.iloc[0]
    bce_hist = cfg["paths"]["work"] / "models" / "P2_semantic_BCE" / "seed_42" / "lambda_0" / "history.tsv"
    if bce_hist.is_file():
        bce = _best_row(pd.read_csv(bce_hist, sep="\t"), float(cfg["selection"]["near_tie_delta"]))
        extra = {
            "model": "P2_semantic_BCE",
            "seed": 42,
            "lambda": 0.0,
            "epoch": int(bce["epoch"]),
            "val_micro": float(bce["val_micro"]),
            "val_macro": float(bce["val_macro"]),
            "checkpoint": str(bce_hist.parent / "best.pt"),
            "checkpoint_sha256": common.sha256_file(bce_hist.parent / "best.pt"),
        }
        frame = pd.concat([frame, pd.DataFrame([extra])], ignore_index=True)
    common.atomic_write_text(cfg["paths"]["results"] / "model_selection_val.tsv", frame.to_csv(sep="\t", index=False))
    payload = {
        "criterion": cfg["selection"],
        "plateau_monitor": cfg["plateau_monitor"],
        "model": "P2_semantic_CL",
        "seed": 42,
        "lambda": float(chosen["lambda"]),
        "val_micro": float(chosen["val_micro"]),
        "val_macro": float(chosen["val_macro"]),
        "checkpoint": chosen["checkpoint"],
        "checkpoint_sha256": chosen["checkpoint_sha256"],
        "test_was_read": False,
        "note": "Phase 1 test was already seen in the previous project. This lock is validation-only and the later test comparison is a retrospective shared benchmark.",
    }
    text = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    payload["lock_sha256"] = hashlib.sha256(text.encode()).hexdigest()
    common.write_json(cfg["paths"]["work"] / "models" / "locked_selection.json", payload)
    log.info("locked lambda=%s val_micro=%.6f val_macro=%.6f", payload["lambda"], payload["val_micro"], payload["val_macro"])


def _best_row(history: pd.DataFrame, delta: float) -> pd.Series:
    best = None
    for row in history.itertuples(index=False):
        if best is None or row.val_micro > best.val_micro + delta:
            best = row
        elif abs(row.val_micro - best.val_micro) <= delta and row.val_macro > best.val_macro:
            best = row
    if best is None:
        raise RuntimeError("empty history")
    return pd.Series(best._asdict())


if __name__ == "__main__":
    main()
