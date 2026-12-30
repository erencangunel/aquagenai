#!/usr/bin/env python3
"""Step 9. Test, partial, and dark evaluation. Thresholds stay those fit on val."""

from __future__ import annotations

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
import pandas as pd

import common
import data
import score
from metrics import (
    apply_term_thresholds,
    curve_table,
    fmax_grid,
    macro_auprc,
    micro_auprc,
    protein_fmax,
    protein_operating_point,
)


def _combo(eggnog: bool, diamond: bool, interpro: bool) -> str:
    parts = []
    if eggnog:
        parts.append("eggnog")
    if diamond:
        parts.append("diamond")
    if interpro:
        parts.append("interpro")
    return "+".join(parts) if parts else "none"


def _metric_rows(model: str, head: str, y, scores, mask, terms, term_info, grid, min_pos) -> tuple[dict, list[dict]]:
    keep = mask.astype(bool)
    micro = micro_auprc(y, scores, mask)
    macro, n_macro, per_term = macro_auprc(y, scores, mask, min_pos)
    calls = apply_term_thresholds(scores, terms, term_info)
    if int(keep.sum()) == 0:
        operating = {"precision": float("nan"), "recall": float("nan"), "coverage": float("nan"), "n_proteins": 0, "n_called": 0, "n_with_truth": 0}
        fmax = {"threshold": None, "fmax": float("nan"), "precision": float("nan"), "recall": float("nan")}
    else:
        operating = protein_operating_point(y[keep], calls[keep])
        fmax = protein_fmax(y[keep], scores[keep], grid)
    row = {
        "model": model,
        "head": head,
        "micro_auprc": micro,
        "macro_auprc": macro,
        "n_terms_macro": n_macro,
        "fmax": fmax["fmax"],
        "fmax_threshold_on_this_split": fmax["threshold"],
        "fmax_precision": fmax["precision"],
        "fmax_recall": fmax["recall"],
        "precision_at_val_threshold": operating["precision"],
        "recall_at_val_threshold": operating["recall"],
        "coverage_at_val_threshold": operating["coverage"],
        "n_proteins_masked": operating["n_proteins"],
        "n_called": operating["n_called"],
        "note": "fmax_threshold_on_this_split is a metric on this split; calls use the validation threshold",
    }
    per_rows = []
    y_m = y[keep]
    for column, term in enumerate(terms):
        positives = int(y_m[:, column].sum()) if len(y_m) else 0
        per_rows.append(
            {
                "model": model,
                "head": head,
                "term": term,
                "auprc": per_term[column] if column < len(per_term) else float("nan"),
                "n_positives": positives,
                "included_in_macro": positives >= min_pos and np.isfinite(per_term[column] if column < len(per_term) else np.nan),
            }
        )
    return row, per_rows


def _labels_for(ids, y_go, y_pfam, label_ids, mask):
    go, pfam, mask_arr = data.take_rows(label_ids, ids, y_go, y_pfam, mask[["mask_go", "mask_pfam"]].to_numpy())
    return go, pfam, mask_arr[:, 0].astype(bool), mask_arr[:, 1].astype(bool)


def _coverage_row(row_id, description, called: pd.Series, scope: pd.Series) -> dict:
    def pack(mask):
        den = int(mask.sum())
        hit = int((called & mask).sum())
        return hit, den, (hit / den if den else float("nan"))

    hx, dx, fx = pack(scope)
    ha, da, fa = pack(pd.Series(True, index=scope.index))
    return {
        "row_id": row_id,
        "description": description,
        "n_pos_excl_gar": hx,
        "n_den_excl_gar": dx,
        "frac_excl_gar": fx,
        "n_pos_incl_gar": ha,
        "n_den_incl_gar": da,
        "frac_incl_gar": fa,
    }


def _term_list(value) -> list[str]:
    """Parquet reloads list columns as ndarrays. An ndarray has no truth value."""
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


def _parse_top(text: str) -> list[tuple[str, float]]:
    if not isinstance(text, str) or text == "":
        return []
    out = []
    for piece in text.split(";"):
        term, _, raw = piece.rpartition("|")
        if not term:
            continue
        out.append((term, float(raw)))
    return out


def _family_jaccard(family_sets: list[list[set[str]]], rng: np.random.Generator, n_perm: int) -> dict:
    def mean_pairwise(sets: list[set[str]]) -> float:
        total = 0.0
        pairs = 0
        for i in range(len(sets)):
            for j in range(i + 1, len(sets)):
                total += common.jaccard(sets[i], sets[j])
                pairs += 1
        return total / pairs if pairs else float("nan")

    per_family = [mean_pairwise(sets) for sets in family_sets if len(sets) >= 2]
    observed = float(np.mean(per_family)) if per_family else float("nan")
    pool: list[tuple[int, set[str]]] = []
    for family_index, sets in enumerate(family_sets):
        for term_set in sets:
            pool.append((family_index, term_set))
    by_family: dict[int, list[set[str]]] = defaultdict(list)
    for family_index, term_set in pool:
        by_family[family_index].append(term_set)
    family_ids = list(by_family)
    nulls = []
    if not np.isfinite(observed) or len(family_ids) < 2:
        return {"observed": observed, "null_mean": float("nan"), "null_std": float("nan"), "pvalue": float("nan"), "n_families": len(per_family), "n_perm": 0}
    for _ in range(n_perm):
        stats = []
        for family_index, sets in enumerate(family_sets):
            n = len(sets)
            if n < 2:
                continue
            others = [item for item in family_ids if item != family_index]
            if len(others) >= n:
                picked = rng.choice(others, size=n, replace=False)
                drawn = [by_family[int(item)][int(rng.integers(0, len(by_family[int(item)])))] for item in picked]
            else:
                candidates = [term_set for item, term_set in pool if item != family_index]
                if len(candidates) < n:
                    continue
                choice = rng.choice(len(candidates), size=n, replace=False)
                drawn = [candidates[int(i)] for i in choice]
            stats.append(mean_pairwise(drawn))
        if stats:
            nulls.append(float(np.mean(stats)))
    nulls_arr = np.array(nulls, dtype=np.float64)
    pvalue = (1 + int(np.sum(nulls_arr >= observed))) / (len(nulls_arr) + 1)
    return {
        "observed": observed,
        "null_mean": float(nulls_arr.mean()) if len(nulls_arr) else float("nan"),
        "null_std": float(nulls_arr.std()) if len(nulls_arr) else float("nan"),
        "pvalue": float(pvalue),
        "n_families": len(per_family),
        "n_perm": int(len(nulls_arr)),
        "null_values": nulls_arr,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    common.ensure_dirs(cfg)
    common.set_seeds(int(cfg["seed"]))
    log = common.get_logger("09_evaluate", cfg["paths"]["logs"] / "09_evaluate.log")
    log.info("Thresholds were fit on validation. Test Fmax is a curve metric, not a threshold selection.")
    proteins = data.load_index(cfg)
    split = data.load_split(cfg)
    go_terms, pfam_terms = data.load_terms(cfg)
    y_go, y_pfam, label_ids, mask = data.load_labels(cfg)
    grid = fmax_grid(float(cfg["evaluate"]["fmax_grid_step"]))
    min_pos = int(cfg["evaluate"]["macro_min_positives"])
    model_dir = cfg["paths"]["work"] / "models"
    thresholds = {
        "mlp": common.read_json(model_dir / "thresholds.json"),
        "knn": common.read_json(model_dir / "thresholds_knn.json"),
        "prior": common.read_json(model_dir / "thresholds_prior.json"),
        "composition": common.read_json(model_dir / "thresholds_composition.json"),
    }
    producers = {
        "mlp": lambda ids: score.mlp_probabilities(cfg, ids, "mlp.pt", "scaler.npz"),
        "knn": lambda ids: score.knn_probabilities(cfg, ids),
        "prior": lambda ids: score.prior_probabilities(cfg, len(ids)),
        "composition": lambda ids: score.mlp_probabilities(cfg, ids, "mlp_composition.pt", "scaler_composition.npz"),
    }

    test_ids = split.loc[split["split"] == "test", "protein_id"].tolist()
    log.info("test proteins=%d", len(test_ids))
    go_y, pfam_y, m_go, m_pfam = _labels_for(test_ids, y_go, y_pfam, label_ids, mask)
    metric_rows = []
    per_term_rows = []
    curves = []
    test_scores = {}
    for model_name, producer in producers.items():
        log.info("scoring test with %s", model_name)
        go_s, pfam_s = producer(test_ids)
        test_scores[model_name] = (go_s, pfam_s)
        for head, y, s, m, terms in (
            ("go", go_y, go_s, m_go, go_terms),
            ("pfam", pfam_y, pfam_s, m_pfam, pfam_terms),
        ):
            row, per_rows = _metric_rows(model_name, head, y, s, m, terms, thresholds[model_name]["terms"], grid, min_pos)
            metric_rows.append(row)
            if model_name == "mlp":
                per_term_rows.extend(per_rows)
            log.info(
                "test %s %s micro-AUPRC=%.4f macro-AUPRC=%.4f fmax=%.4f P80_precision=%.4f P80_recall=%.4f coverage=%.4f",
                model_name,
                head,
                row["micro_auprc"],
                row["macro_auprc"],
                row["fmax"],
                row["precision_at_val_threshold"],
                row["recall_at_val_threshold"],
                row["coverage_at_val_threshold"],
            )
        if model_name == "mlp":
            for split_name, y_head, s_head, m_head in (("test_go", go_y, go_s, m_go), ("test_pfam", pfam_y, pfam_s, m_pfam)):
                keep = m_head.astype(bool)
                for point in curve_table(y_head[keep], s_head[keep], grid):
                    point["split"] = split_name
                    point["model"] = "mlp"
                    curves.append(point)
    val_ids = split.loc[split["split"] == "val", "protein_id"].tolist()
    log.info("scoring val MLP for the precision-coverage curve (%d)", len(val_ids))
    val_go_y, val_pfam_y, val_m_go, val_m_pfam = _labels_for(val_ids, y_go, y_pfam, label_ids, mask)
    val_go_s, val_pfam_s = producers["mlp"](val_ids)
    for split_name, y_head, s_head, m_head in (
        ("val_go", val_go_y, val_go_s, val_m_go),
        ("val_pfam", val_pfam_y, val_pfam_s, val_m_pfam),
    ):
        keep = m_head.astype(bool)
        for point in curve_table(y_head[keep], s_head[keep], grid):
            point["split"] = split_name
            point["model"] = "mlp"
            curves.append(point)

    results = cfg["paths"]["results"]
    pd.DataFrame(metric_rows).to_csv(results / "metrics_test.tsv", sep="\t", index=False)
    pd.DataFrame(per_term_rows).to_csv(results / "metrics_test_per_term.tsv", sep="\t", index=False)
    pd.DataFrame(curves).to_csv(results / "precision_coverage_curve.tsv", sep="\t", index=False)

    partial = proteins.loc[proteins["set"] == "partial"].copy()
    partial_ids = partial["protein_id"].tolist()
    log.info("partial proteins=%d", len(partial_ids))
    shared = set(partial["hog"]) & set(split.loc[split["split"] == "train", "hog"])
    log.info("partial proteins whose HOG is also in train=%d (kept; proteins themselves were not trained on)", int(partial["hog"].isin(shared).sum()))
    p_go, p_pfam, p_m_go, p_m_pfam = _labels_for(partial_ids, y_go, y_pfam, label_ids, mask)
    partial = partial.reset_index(drop=True)
    partial["combo"] = [
        _combo(bool(e), bool(d), bool(i))
        for e, d, i in zip(partial["has_eggnog"], partial["has_diamond"], partial["has_interpro"])
    ]
    partial_rows = []
    for model_name, producer in producers.items():
        log.info("scoring partial with %s", model_name)
        go_s, pfam_s = producer(partial_ids)
        for combo in sorted(partial["combo"].unique()):
            sel = (partial["combo"] == combo).to_numpy()
            for head, y, s, m, terms in (
                ("go", p_go, go_s, p_m_go, go_terms),
                ("pfam", p_pfam, pfam_s, p_m_pfam, pfam_terms),
            ):
                row, _per = _metric_rows(
                    model_name,
                    head,
                    y[sel],
                    s[sel],
                    m[sel],
                    terms,
                    thresholds[model_name]["terms"],
                    grid,
                    min_pos,
                )
                row["tool_combo"] = combo
                partial_rows.append(row)
        for head, y, s, m, terms in (
            ("go", p_go, go_s, p_m_go, go_terms),
            ("pfam", p_pfam, pfam_s, p_m_pfam, pfam_terms),
        ):
            row, _per = _metric_rows(model_name, head, y, s, m, terms, thresholds[model_name]["terms"], grid, min_pos)
            row["tool_combo"] = "all_partial"
            partial_rows.append(row)
    pd.DataFrame(partial_rows).to_csv(results / "metrics_partial.tsv", sep="\t", index=False)

    pred_frames = [pd.read_parquet(path) for path in sorted((cfg["paths"]["work"] / "preds").glob("*.parquet"))]
    preds = pd.concat(pred_frames, ignore_index=True)
    merged = proteins.merge(preds, on=["protein_id", "species"], how="left", validate="one_to_one")
    if merged["called_mlp"].isna().any():
        raise RuntimeError("some proteins have no prediction row")

    dark = merged.loc[merged["in_dark7852"]].copy()
    log.info("dark proteins in index with predictions=%d", len(dark))
    dark_rows = []

    def add_dark(scope: str, tier: str, species: str, frame: pd.DataFrame) -> None:
        n = len(frame)
        called = int(frame["called_mlp"].sum()) if n else 0
        dark_rows.append(
            {
                "record_type": "coverage",
                "scope": scope,
                "tier": tier,
                "species": species,
                "n_proteins": n,
                "n_called_go": int(frame["go_terms_called"].map(lambda v: len(v) > 0).sum()) if n else 0,
                "n_called_pfam": int(frame["pfam_terms_called"].map(lambda v: len(v) > 0).sum()) if n else 0,
                "n_called_either": called,
                "coverage_either": called / n if n else float("nan"),
                "term": "",
                "term_name": "",
                "n_proteins_with_term": 0,
                "rank": 0,
            }
        )

    add_dark("all", "all", "all", dark)
    for tier, frame in dark.groupby("dark_tier"):
        add_dark("tier", str(tier), "all", frame)
    for species, frame in dark.groupby("species"):
        add_dark("species", "all", str(species), frame)
    pfam_names = common.read_pfam_names(cfg["paths"]["data"] / "tables" / "pfam_id2name.tsv")
    go_counter: dict[str, int] = defaultdict(int)
    pfam_counter: dict[str, int] = defaultdict(int)
    for terms in dark["go_terms_called"]:
        for term in _term_list(terms):
            go_counter[term] += 1
    for terms in dark["pfam_terms_called"]:
        for term in _term_list(terms):
            pfam_counter[term] += 1
    for rank, (term, count) in enumerate(sorted(go_counter.items(), key=lambda item: (-item[1], item[0]))[: int(cfg["evaluate"]["dark_top_terms"])], start=1):
        dark_rows.append(
            {
                "record_type": "top_go",
                "scope": "all",
                "tier": "all",
                "species": "all",
                "n_proteins": len(dark),
                "n_called_go": 0,
                "n_called_pfam": 0,
                "n_called_either": 0,
                "coverage_either": float("nan"),
                "term": term,
                "term_name": term,
                "n_proteins_with_term": count,
                "rank": rank,
            }
        )
    for rank, (term, count) in enumerate(sorted(pfam_counter.items(), key=lambda item: (-item[1], item[0]))[: int(cfg["evaluate"]["dark_top_terms"])], start=1):
        dark_rows.append(
            {
                "record_type": "top_pfam",
                "scope": "all",
                "tier": "all",
                "species": "all",
                "n_proteins": len(dark),
                "n_called_go": 0,
                "n_called_pfam": 0,
                "n_called_either": 0,
                "coverage_either": float("nan"),
                "term": term,
                "term_name": pfam_names.get(term, ""),
                "n_proteins_with_term": count,
                "rank": rank,
            }
        )
    pd.DataFrame(dark_rows).to_csv(results / "metrics_dark.tsv", sep="\t", index=False)

    b2_hogs = set(pd.read_csv(cfg["paths"]["data"] / "dark_proteome" / "dark_families_B2.tsv", sep="\t", dtype=str)["hog"])
    b2 = dark.loc[dark["hog"].isin(b2_hogs)]
    families = []
    top1_families = []
    family_rows = []
    for hog, frame in b2.groupby("hog"):
        sets = [set(_term_list(terms)) for terms in frame["go_terms_called"]]
        if len(sets) >= 2:
            families.append(sets)
            pair_sum = 0.0
            pairs = 0
            for i in range(len(sets)):
                for j in range(i + 1, len(sets)):
                    pair_sum += common.jaccard(sets[i], sets[j])
                    pairs += 1
            family_rows.append({"record": "family_thresholded", "hog": hog, "n_prot": len(sets), "mean_jaccard": pair_sum / pairs, "analysis": "thresholded"})
        below = []
        for terms, top in zip(frame["go_terms_called"], frame["go_top5"]):
            if _term_list(terms):
                continue
            parsed = _parse_top(top)
            if parsed:
                below.append({parsed[0][0]})
        if len(below) >= 2:
            top1_families.append(below)
    rng = np.random.default_rng(int(cfg["seed"]))
    n_perm = int(cfg["evaluate"]["n_permutations"])
    thresholded = _family_jaccard(families, rng, n_perm)
    top1 = _family_jaccard(top1_families, rng, n_perm)
    log.info(
        "B2 thresholded Jaccard observed=%.4f null=%.4f p=%.4g families=%d",
        thresholded["observed"],
        thresholded["null_mean"],
        thresholded["pvalue"],
        thresholded["n_families"],
    )
    log.info(
        "B2 top1-below-threshold Jaccard observed=%.4f null=%.4f p=%.4g families=%d",
        top1["observed"],
        top1["null_mean"],
        top1["pvalue"],
        top1["n_families"],
    )
    summary_rows = []
    for analysis, result in (("thresholded", thresholded), ("top1_below_threshold", top1)):
        summary_rows.append(
            {
                "record": "summary",
                "hog": "",
                "n_prot": result["n_families"],
                "mean_jaccard": result["observed"],
                "analysis": analysis,
                "null_mean": result["null_mean"],
                "null_std": result["null_std"],
                "pvalue": result["pvalue"],
                "n_perm": result["n_perm"],
            }
        )
    pd.concat([pd.DataFrame(summary_rows), pd.DataFrame(family_rows)], ignore_index=True).to_csv(
        results / "dark_family_consistency.tsv", sep="\t", index=False
    )
    np.savez_compressed(
        results / "dark_family_null.npz",
        thresholded=thresholded.get("null_values", np.array([])),
        top1=top1.get("null_values", np.array([])),
        thresholded_observed=thresholded["observed"],
        top1_observed=top1["observed"],
    )

    reps = pd.read_csv(cfg["paths"]["data"] / "dark_proteome" / "dark_B2_representatives.tsv", sep="\t", dtype=str, keep_default_na=False)
    pattern = re.compile(cfg["named_product_regex"], re.IGNORECASE)
    reps["named"] = reps["product"].map(lambda value: common.is_named_product(value, pattern))
    named = reps.loc[reps["named"]].copy()
    log.info("named B2 representatives=%d of %d (empty products are not named)", len(named), len(reps))
    pred_by_id = preds.drop_duplicates("protein_id").set_index("protein_id")
    named_rows = []
    for record in named.itertuples(index=False):
        protein_id = record.protein_id
        if protein_id not in pred_by_id.index:
            log.warning("named representative missing prediction: %s", protein_id)
            continue
        pred = pred_by_id.loc[protein_id]
        go_top = _parse_top(pred["go_top5"])[:3]
        pfam_top = _parse_top(pred["pfam_top5"])[:3]
        named_rows.append(
            {
                "hog": record.hog,
                "species": record.species,
                "protein_id": protein_id,
                "product": record.product,
                "top3_go": ";".join(f"{term}|{prob:.4f}" for term, prob in go_top),
                "top3_pfam": ";".join(f"{term}|{pfam_names.get(term, '')}|{prob:.4f}" for term, prob in pfam_top),
                "passed_threshold": bool(pred["called_mlp"]),
            }
        )
    pd.DataFrame(named_rows).to_csv(results / "named119_comparison.tsv", sep="\t", index=False)
    log.info("named comparison rows=%d; no automatic true/false score is assigned", len(named_rows))

    scope_excl = merged["species"] != "spotted_gar"
    none_set = merged["set"] == "none"
    tool_hit = merged["n_tools"] > 0
    coverage_path = results / "coverage_table.tsv"
    existing = pd.read_csv(coverage_path, sep="\t")
    existing = existing.loc[~existing["row_id"].isin(["mlp_p80", "mlp_fmax", "knn_p80", "union_tools_mlp", "rescued_none"])]
    extra = pd.DataFrame(
        [
            _coverage_row("mlp_p80", "ESM-2 + MLP (P>=0.80)", merged["called_mlp"].astype(bool), scope_excl),
            _coverage_row("mlp_fmax", "ESM-2 + MLP (Fmax threshold)", merged["called_mlp_fmax"].astype(bool), scope_excl),
            _coverage_row("knn_p80", "ESM-2 k-NN (P>=0.80)", merged["called_knn"].astype(bool), scope_excl),
            _coverage_row("union_tools_mlp", "three tools union ESM-2+MLP (P>=0.80)", tool_hit | merged["called_mlp"].astype(bool), scope_excl),
            _coverage_row("rescued_none", "none-set rescued by MLP (P>=0.80)", none_set & merged["called_mlp"].astype(bool), scope_excl & none_set),
        ]
    )
    # rescued denominator must be the none-set, not every protein. _coverage_row uses `scope` as the denominator mask
    # and a second column over all rows. Override the incl/excl denominators explicitly.
    none_excl = none_set & scope_excl
    none_incl = none_set
    rescued = none_set & merged["called_mlp"].astype(bool)
    extra.loc[extra["row_id"] == "rescued_none", "n_pos_excl_gar"] = int((rescued & scope_excl).sum())
    extra.loc[extra["row_id"] == "rescued_none", "n_den_excl_gar"] = int(none_excl.sum())
    extra.loc[extra["row_id"] == "rescued_none", "frac_excl_gar"] = (
        float((rescued & scope_excl).sum()) / int(none_excl.sum()) if int(none_excl.sum()) else float("nan")
    )
    extra.loc[extra["row_id"] == "rescued_none", "n_pos_incl_gar"] = int(rescued.sum())
    extra.loc[extra["row_id"] == "rescued_none", "n_den_incl_gar"] = int(none_incl.sum())
    extra.loc[extra["row_id"] == "rescued_none", "frac_incl_gar"] = (
        float(rescued.sum()) / int(none_incl.sum()) if int(none_incl.sum()) else float("nan")
    )
    coverage = pd.concat([existing, extra], ignore_index=True)
    coverage.to_csv(coverage_path, sep="\t", index=False)
    log.info("coverage table:\n%s", coverage.to_string(index=False))

    mlp_test = pd.DataFrame(metric_rows)
    mlp_only = mlp_test.loc[mlp_test["model"] == "mlp"]
    prior_only = mlp_test.loc[mlp_test["model"] == "prior"]
    for head in ("go", "pfam"):
        mlp_value = float(mlp_only.loc[mlp_only["head"] == head, "micro_auprc"].iloc[0])
        prior_value = float(prior_only.loc[prior_only["head"] == head, "micro_auprc"].iloc[0])
        if not np.isfinite(mlp_value) or mlp_value <= prior_value + 0.02:
            log.warning(
                "MLP %s test micro-AUPRC %.4f is not clearly above the prior %.4f. This is reported, not hidden.",
                head,
                mlp_value,
                prior_value,
            )
    summary = {
        "versions": common.package_versions(),
        "seed": int(cfg["seed"]),
        "n_go_terms": len(go_terms),
        "n_pfam_terms": len(pfam_terms),
        "named_representatives": len(named_rows),
        "dark_jaccard_thresholded": {key: value for key, value in thresholded.items() if key != "null_values"},
        "dark_jaccard_top1": {key: value for key, value in top1.items() if key != "null_values"},
        "test_metrics": metric_rows,
        "coverage": coverage.to_dict(orient="records"),
        "steps": common.read_json(results / "step_records.json") if (results / "step_records.json").exists() else {},
        "assumptions": [
            "Test Fmax maximises F on the reported split and is not used to call proteins.",
            "Coverage calls use validation thresholds only.",
            "Empty products are not counted as named.",
            "Jaccard of two empty sets is 1.",
            "Partial proteins that share a HOG with train are kept and counted in the log.",
        ],
    }
    common.write_json(results / "results_summary.json", summary)
    common.record_step(cfg, "09_evaluate", {"named": len(named_rows), "test_proteins": len(test_ids), "partial_proteins": len(partial_ids)})
    log.info("evaluation complete")


if __name__ == "__main__":
    main()
