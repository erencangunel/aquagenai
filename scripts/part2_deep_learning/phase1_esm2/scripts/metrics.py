"""Thresholds, AUPRC, and CAFA-style protein-centric Fmax.

Masked rows (mask == 0) are unknown, not negative, and are dropped before
any metric. Thresholds are chosen only from the rows passed in, which the
callers restrict to the validation split.
"""

from __future__ import annotations

import numpy as np


def masked_rows(y: np.ndarray, scores: np.ndarray, mask: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    keep = mask.astype(bool)
    return y[keep], scores[keep]


def micro_auprc(y: np.ndarray, scores: np.ndarray, mask: np.ndarray) -> float:
    y_m, s_m = masked_rows(y, scores, mask)
    if y_m.size == 0 or y_m.sum() == 0 or y_m.sum() == y_m.size:
        return float("nan")
    from sklearn.metrics import average_precision_score

    return float(average_precision_score(y_m.ravel(), s_m.ravel()))


def macro_auprc(
    y: np.ndarray,
    scores: np.ndarray,
    mask: np.ndarray,
    min_positives: int,
) -> tuple[float, int, list[float]]:
    y_m, s_m = masked_rows(y, scores, mask)
    per_term: list[float] = []
    used = 0
    if y_m.size == 0:
        return float("nan"), 0, per_term
    from sklearn.metrics import average_precision_score
    for col in range(y_m.shape[1]):
        positives = int(y_m[:, col].sum())
        if positives < min_positives:
            per_term.append(float("nan"))
            continue
        if positives == len(y_m):
            per_term.append(float("nan"))
            continue
        per_term.append(float(average_precision_score(y_m[:, col], s_m[:, col])))
        used += 1
    if used == 0:
        return float("nan"), 0, per_term
    present = [value for value in per_term if np.isfinite(value)]
    return float(np.mean(present)), used, per_term


def per_term_threshold(
    scores: np.ndarray,
    labels: np.ndarray,
    min_precision: float,
    min_tp: int,
) -> dict:
    """Smallest threshold with precision >= min_precision and TP >= min_tp."""
    labels = labels.astype(np.int8)
    n_pos = int(labels.sum())
    disabled = {
        "threshold": None,
        "val_precision": None,
        "val_recall": None,
        "n_val_pos": n_pos,
        "n_tp": 0,
        "enabled": False,
    }
    if scores.size == 0 or n_pos == 0:
        return disabled
    order = np.argsort(-scores, kind="mergesort")
    ordered_scores = scores[order]
    ordered_labels = labels[order]
    tp = 0
    fp = 0
    best = None
    index = 0
    n = len(ordered_scores)
    while index < n:
        threshold = float(ordered_scores[index])
        while index < n and ordered_scores[index] == threshold:
            if ordered_labels[index] == 1:
                tp += 1
            else:
                fp += 1
            index += 1
        predicted = tp + fp
        precision = tp / predicted if predicted else 0.0
        if precision >= min_precision and tp >= min_tp:
            recall = tp / n_pos if n_pos else 0.0
            best = {
                "threshold": threshold,
                "val_precision": float(precision),
                "val_recall": float(recall),
                "n_val_pos": n_pos,
                "n_tp": int(tp),
                "enabled": True,
            }
    return best if best is not None else disabled


def apply_term_thresholds(
    scores: np.ndarray,
    terms: list[str],
    term_info: dict,
) -> np.ndarray:
    """Boolean calls. Disabled terms never fire."""
    calls = np.zeros(scores.shape, dtype=bool)
    for col, term in enumerate(terms):
        info = term_info.get(term)
        if not info or not info.get("enabled"):
            continue
        threshold = info["threshold"]
        calls[:, col] = scores[:, col] >= threshold
    return calls


def protein_fmax(
    y: np.ndarray,
    scores: np.ndarray,
    grid: np.ndarray,
) -> dict:
    """CAFA protein-centric Fmax.

    Precision averages proteins that have at least one prediction.
    Recall averages proteins that have at least one true term.
    """
    y = y.astype(bool)
    n_true = y.sum(axis=1)
    has_truth = n_true > 0
    if int(has_truth.sum()) == 0:
        return {
            "threshold": None,
            "fmax": float("nan"),
            "precision": float("nan"),
            "recall": float("nan"),
        }
    best = {
        "threshold": None,
        "fmax": -1.0,
        "precision": float("nan"),
        "recall": float("nan"),
    }
    for threshold in grid:
        pred = scores >= threshold
        tp = np.logical_and(pred, y).sum(axis=1)
        n_pred = pred.sum(axis=1)
        predicted = n_pred > 0
        if int(predicted.sum()) == 0:
            precision = 0.0
        else:
            precision = float((tp[predicted] / n_pred[predicted]).mean())
        recall = float((tp[has_truth] / n_true[has_truth]).mean())
        if precision + recall == 0:
            fscore = 0.0
        else:
            fscore = 2 * precision * recall / (precision + recall)
        if fscore > best["fmax"]:
            best = {
                "threshold": float(threshold),
                "fmax": float(fscore),
                "precision": precision,
                "recall": recall,
            }
    return best


def protein_operating_point(y: np.ndarray, calls: np.ndarray) -> dict:
    """Protein-centric precision, recall, and coverage at a fixed call matrix."""
    y = y.astype(bool)
    calls = calls.astype(bool)
    n_true = y.sum(axis=1)
    tp = np.logical_and(calls, y).sum(axis=1)
    n_pred = calls.sum(axis=1)
    has_truth = n_true > 0
    predicted = n_pred > 0
    n = len(y)
    coverage = float(predicted.mean()) if n else float("nan")
    if int(predicted.sum()) == 0:
        precision = 0.0
    else:
        precision = float((tp[predicted] / n_pred[predicted]).mean())
    if int(has_truth.sum()) == 0:
        recall = float("nan")
    else:
        recall = float((tp[has_truth] / n_true[has_truth]).mean())
    return {
        "precision": precision,
        "recall": recall,
        "coverage": coverage,
        "n_proteins": int(n),
        "n_called": int(predicted.sum()),
        "n_with_truth": int(has_truth.sum()),
    }


def fmax_grid(step: float) -> np.ndarray:
    return np.round(np.arange(step, 1.0, step), 5)


def curve_table(y: np.ndarray, scores: np.ndarray, grid: np.ndarray) -> list[dict]:
    rows = []
    y_bool = y.astype(bool)
    n_true = y_bool.sum(axis=1)
    has_truth = n_true > 0
    n = len(y)
    for threshold in grid:
        pred = scores >= threshold
        tp = np.logical_and(pred, y_bool).sum(axis=1)
        n_pred = pred.sum(axis=1)
        predicted = n_pred > 0
        precision = 0.0 if int(predicted.sum()) == 0 else float((tp[predicted] / n_pred[predicted]).mean())
        recall = (
            float("nan")
            if int(has_truth.sum()) == 0
            else float((tp[has_truth] / n_true[has_truth]).mean())
        )
        coverage = float(predicted.mean()) if n else float("nan")
        rows.append(
            {
                "threshold": float(threshold),
                "precision": precision,
                "recall": recall,
                "coverage": coverage,
            }
        )
    return rows
