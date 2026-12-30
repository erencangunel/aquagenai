"""GO metrics. Masked rows are unknown, not negatives. Thresholds use the rows passed in."""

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


def macro_auprc(y: np.ndarray, scores: np.ndarray, mask: np.ndarray, min_positives: int) -> tuple[float, int, list[float]]:
    y_m, s_m = masked_rows(y, scores, mask)
    per_term: list[float] = []
    used = 0
    if y_m.size == 0:
        return float("nan"), 0, per_term
    from sklearn.metrics import average_precision_score

    for col in range(y_m.shape[1]):
        positives = int(y_m[:, col].sum())
        if positives < min_positives or positives == len(y_m):
            per_term.append(float("nan"))
            continue
        per_term.append(float(average_precision_score(y_m[:, col], s_m[:, col])))
        used += 1
    if used == 0:
        return float("nan"), 0, per_term
    present = [value for value in per_term if np.isfinite(value)]
    return float(np.mean(present)), used, per_term


def per_term_threshold(scores: np.ndarray, labels: np.ndarray, min_precision: float, min_tp: int, wilson: bool = False) -> dict:
    """Smallest threshold whose grouped ties meet precision (or Wilson lower bound) and TP."""
    labels = labels.astype(np.int8)
    n_pos = int(labels.sum())
    disabled = {
        "threshold": None,
        "val_precision": None,
        "val_recall": None,
        "n_val_pos": n_pos,
        "n_tp": 0,
        "n_called": 0,
        "wilson_lower": None,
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
        lower = wilson_lower(tp, predicted)
        ok = tp >= min_tp and (lower >= min_precision if wilson else precision >= min_precision)
        if ok:
            best = {
                "threshold": threshold,
                "val_precision": float(precision),
                "val_recall": float(tp / n_pos) if n_pos else 0.0,
                "n_val_pos": n_pos,
                "n_tp": int(tp),
                "n_called": int(predicted),
                "wilson_lower": float(lower),
                "enabled": True,
            }
    return best if best is not None else disabled


def wilson_lower(tp: int, n: int, z: float = 1.959963984540054) -> float:
    if n <= 0:
        return 0.0
    p = tp / n
    denom = 1.0 + z * z / n
    center = p + z * z / (2.0 * n)
    margin = z * np.sqrt(p * (1.0 - p) / n + z * z / (4.0 * n * n))
    return float((center - margin) / denom)


def apply_term_thresholds(scores: np.ndarray, terms: list[str], term_info: dict) -> np.ndarray:
    calls = np.zeros(scores.shape, dtype=bool)
    for col, term in enumerate(terms):
        info = term_info.get(term)
        if not info or not info.get("enabled") or info.get("threshold") is None:
            continue
        calls[:, col] = scores[:, col] >= float(info["threshold"])
    return calls


def protein_fmax(y: np.ndarray, scores: np.ndarray, grid: np.ndarray) -> dict:
    y = y.astype(bool)
    n_true = y.sum(axis=1)
    has_truth = n_true > 0
    if int(has_truth.sum()) == 0:
        return {"threshold": None, "fmax": float("nan"), "precision": float("nan"), "recall": float("nan")}
    best = {"threshold": None, "fmax": -1.0, "precision": float("nan"), "recall": float("nan")}
    for threshold in grid:
        pred = scores >= threshold
        tp = np.logical_and(pred, y).sum(axis=1)
        n_pred = pred.sum(axis=1)
        predicted = n_pred > 0
        precision = 0.0 if int(predicted.sum()) == 0 else float((tp[predicted] / n_pred[predicted]).mean())
        recall = float((tp[has_truth] / n_true[has_truth]).mean())
        fscore = 0.0 if precision + recall == 0 else 2 * precision * recall / (precision + recall)
        if fscore > best["fmax"]:
            best = {"threshold": float(threshold), "fmax": float(fscore), "precision": precision, "recall": recall}
    return best


def protein_operating_point(y: np.ndarray, calls: np.ndarray) -> dict:
    y = y.astype(bool)
    calls = calls.astype(bool)
    n_true = y.sum(axis=1)
    tp = np.logical_and(calls, y).sum(axis=1)
    n_pred = calls.sum(axis=1)
    has_truth = n_true > 0
    predicted = n_pred > 0
    n = len(y)
    coverage = float(predicted.mean()) if n else float("nan")
    precision = 0.0 if int(predicted.sum()) == 0 else float((tp[predicted] / n_pred[predicted]).mean())
    recall = float("nan") if int(has_truth.sum()) == 0 else float((tp[has_truth] / n_true[has_truth]).mean())
    mean_terms = float(n_pred.mean()) if n else float("nan")
    return {
        "precision": precision,
        "recall": recall,
        "coverage": coverage,
        "mean_terms_called": mean_terms,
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
        recall = float("nan") if int(has_truth.sum()) == 0 else float((tp[has_truth] / n_true[has_truth]).mean())
        rows.append(
            {
                "threshold": float(threshold),
                "precision": precision,
                "recall": recall,
                "coverage": float(predicted.mean()) if n else float("nan"),
            }
        )
    return rows


def pooled_calibration(y: np.ndarray, scores: np.ndarray, n_bins: int = 10) -> dict:
    """Equal-frequency bins on pooled masked probabilities. Teacher labels, not dark truth."""
    y = y.astype(np.float64).ravel()
    scores = scores.astype(np.float64).ravel()
    if y.size == 0:
        return {"ece": float("nan"), "brier": float("nan"), "bins": []}
    brier = float(np.mean((scores - y) ** 2))
    order = np.argsort(scores, kind="mergesort")
    y = y[order]
    scores = scores[order]
    edges = np.linspace(0, len(scores), n_bins + 1).astype(int)
    bins = []
    ece = 0.0
    for index in range(n_bins):
        start, stop = int(edges[index]), int(edges[index + 1])
        if stop <= start:
            continue
        confidence = float(scores[start:stop].mean())
        accuracy = float(y[start:stop].mean())
        weight = (stop - start) / len(scores)
        ece += weight * abs(accuracy - confidence)
        bins.append({"bin": index, "n": int(stop - start), "confidence": confidence, "positive_rate": accuracy})
    return {"ece": float(ece), "brier": brier, "bins": bins}
