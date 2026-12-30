"""Step 19. Retrospective test metrics. Thresholds and checkpoints stay locked."""

from __future__ import annotations

import argparse
import json
import time
from collections import defaultdict

import numpy as np
import pandas as pd
import torch

import common
import dataio
from metrics import apply_term_thresholds, curve_table, fmax_grid, macro_auprc, micro_auprc, per_term_threshold, protein_fmax, protein_operating_point
from model import Phase1MLP


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--seeds-only", action="store_true")
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    log = common.get_logger("19_evaluate", cfg["paths"]["logs"] / "19_evaluate.log")
    log.info("This test comparison is retrospective. Phase 1 test labels were already inspected before Phase 2.")
    proteins = dataio.load_proteins(cfg)
    y_go, label_ids, mask_go = dataio.load_labels(cfg)
    if not np.array_equal(label_ids, proteins["protein_id"].astype(str).to_numpy()):
        raise SystemExit("label order drifted")
    split = dataio.load_split(cfg)
    terms = dataio.load_terms(cfg)
    text = pd.read_csv(cfg["paths"]["work"] / "text" / "go_text.tsv", sep="\t")
    namespace = dict(zip(text["go_id"], text["namespace"]))
    row_of = {protein_id: index for index, protein_id in enumerate(proteins["protein_id"].astype(str))}
    species_of = dict(zip(proteins["protein_id"].astype(str), proteins["species"].astype(str)))
    lock = json.loads((cfg["paths"]["work"] / "models" / "locked_selection.json").read_text())
    lam = float(lock["lambda"])
    models = [("P1_MLP", None), ("P2_semantic_CL", lam), ("P2_semantic_BCE", 0.0), ("P2_random_CL", lam), ("P2_shuffled_CL", lam)]
    if args.seeds_only:
        rows: list[dict] = []
        _seed_sensitivity(
            cfg, proteins, y_go, mask_go, split, terms, species_of, row_of, lam,
            int(cfg["macro_min_positives"]), fmax_grid(float(cfg["fmax_grid_step"])), rows, log,
        )
        log.info("seed-only update wrote %d rows", len(rows))
        return
    _rescore_phase1(cfg, proteins, log)
    test_ids = split.loc[split["split"].eq("test"), "protein_id"].astype(str).tolist()
    train_ids = set(split.loc[split["split"].eq("train"), "protein_id"].astype(str))
    train_hogs = set(split.loc[split["split"].eq("train"), "hog"].astype(str))
    train_hash = set(proteins.loc[proteins["protein_id"].astype(str).isin(train_ids), "seq_hash"].astype(str))
    grid = fmax_grid(float(cfg["fmax_grid_step"]))
    min_pos = int(cfg["macro_min_positives"])
    metric_rows = []
    term_rows = []
    ns_rows = []
    partial_rows = []
    score_bank = {}
    call_bank = {}
    y_test, m_test = _take(y_go, mask_go, test_ids, row_of)
    for model_name, model_lam in models:
        scores = _scores(cfg, model_name, test_ids, species_of, terms)
        score_bank[model_name] = scores
        if model_name == "P1_MLP":
            thresholds = json.loads((dataio.phase1(cfg) / "work" / "models" / "thresholds.json").read_text())["terms"]
        else:
            run = dataio.run_dir(cfg, model_name, 42, float(model_lam))
            thresholds = json.loads((run / "thresholds.json").read_text())["terms"]
        calls = apply_term_thresholds(scores, terms, thresholds)
        call_bank[model_name] = calls
        keep = m_test
        micro = micro_auprc(y_test, scores, keep)
        macro, n_terms, per = macro_auprc(y_test, scores, keep, min_pos)
        fmax = protein_fmax(y_test[keep], scores[keep], grid)
        operating = protein_operating_point(y_test[keep], calls[keep])
        metric_rows.append(_metric(model_name, "all_test", micro, macro, n_terms, fmax, operating, int(keep.sum())))
        log.info("%s test micro=%.5f macro=%.5f P=%.5f R=%.5f cov=%.5f", model_name, micro, macro, operating["precision"], operating["recall"], operating["coverage"])
        for col, term in enumerate(terms):
            term_rows.append(
                {
                    "model": model_name,
                    "go_id": term,
                    "namespace": namespace.get(term, ""),
                    "ap": per[col] if col < len(per) else float("nan"),
                    "support": int(y_test[keep, col].sum()) if keep.any() else 0,
                }
            )
        for space in ("molecular_function", "biological_process", "cellular_component"):
            cols = [index for index, term in enumerate(terms) if namespace.get(term) == space]
            if not cols:
                continue
            sub_y = y_test[:, cols]
            sub_s = scores[:, cols]
            sub_c = calls[:, cols]
            ns_rows.append(
                {
                    "model": model_name,
                    "namespace": space,
                    "micro_auprc": micro_auprc(sub_y, sub_s, keep),
                    **{f"op_{key}": value for key, value in protein_operating_point(sub_y[keep], sub_c[keep]).items()},
                }
            )
        leaked = proteins.set_index("protein_id").loc[test_ids, "seq_hash"].astype(str).isin(train_hash).to_numpy()
        if (~leaked & keep).any():
            micro_s = micro_auprc(y_test, scores, keep & ~leaked)
            macro_s, n_s, _ = macro_auprc(y_test, scores, keep & ~leaked, min_pos)
            op_s = protein_operating_point(y_test[keep & ~leaked], calls[keep & ~leaked])
            row = _metric(model_name, "test_seq_hash_not_in_train", micro_s, macro_s, n_s, {"threshold": None, "fmax": float("nan"), "precision": float("nan"), "recall": float("nan")}, op_s, int((keep & ~leaked).sum()))
            row["n_removed_seq_hash"] = int((keep & leaked).sum())
            metric_rows.append(row)
    partial = proteins["set"].eq("partial").to_numpy()
    partial_ids = proteins.loc[partial, "protein_id"].astype(str).tolist()
    y_p, m_p = _take(y_go, mask_go, partial_ids, row_of)
    seen = proteins.loc[partial, "hog"].astype(str).isin(train_hogs).to_numpy()
    combos = _combos(proteins.loc[partial])
    for model_name, _lam in models:
        scores = _scores(cfg, model_name, partial_ids, species_of, terms)
        if model_name == "P1_MLP":
            thresholds = json.loads((dataio.phase1(cfg) / "work" / "models" / "thresholds.json").read_text())["terms"]
        else:
            thresholds = json.loads((dataio.run_dir(cfg, model_name, 42, 0.0 if model_name == "P2_semantic_BCE" else lam) / "thresholds.json").read_text())["terms"]
        calls = apply_term_thresholds(scores, terms, thresholds)
        for label, sel in (("all_partial", np.ones(len(partial_ids), dtype=bool)), ("train_hog_seen", seen), ("train_hog_unseen", ~seen)):
            use = sel & m_p
            if int(use.sum()) == 0:
                continue
            partial_rows.append(_metric(model_name, label, micro_auprc(y_p, scores, use), macro_auprc(y_p, scores, use, min_pos)[0], macro_auprc(y_p, scores, use, min_pos)[1], protein_fmax(y_p[use], scores[use], grid), protein_operating_point(y_p[use], calls[use]), int(use.sum())))
        for combo in sorted(set(combos)):
            sel = np.array([item == combo for item in combos]) & m_p
            if int(sel.sum()) < 20:
                partial_rows.append({"model": model_name, "subset": combo, "n_masked": int(sel.sum()), "note": "small_n"})
                continue
            partial_rows.append(_metric(model_name, combo, micro_auprc(y_p, scores, sel), macro_auprc(y_p, scores, sel, min_pos)[0], macro_auprc(y_p, scores, sel, min_pos)[1], {"threshold": None, "fmax": float("nan"), "precision": float("nan"), "recall": float("nan")}, protein_operating_point(y_p[sel], calls[sel]), int(sel.sum())))
    curve_rows = []
    for model_name, scores in score_bank.items():
        for item in curve_table(y_test[m_test], scores[m_test], grid):
            item["model"] = model_name
            item["split"] = "test"
            curve_rows.append(item)
    curve_path = cfg["paths"]["results"] / "precision_coverage_curve.tsv"
    existing = pd.read_csv(curve_path, sep="\t") if curve_path.is_file() else pd.DataFrame()
    if len(existing) and "split" in existing.columns:
        existing = existing.loc[existing["split"].ne("test")]
    common.atomic_write_text(curve_path, pd.concat([existing, pd.DataFrame(curve_rows)], ignore_index=True).to_csv(sep="\t", index=False))
    boot_rows = _bootstrap(cfg, y_test, m_test, score_bank, call_bank, split.loc[split["split"].eq("test"), "hog"].astype(str).to_numpy(), log)
    _seed_sensitivity(cfg, proteins, y_go, mask_go, split, terms, species_of, row_of, lam, min_pos, grid, metric_rows, log)
    results = cfg["paths"]["results"]
    common.atomic_write_text(results / "metrics_test.tsv", pd.DataFrame(metric_rows).to_csv(sep="\t", index=False))
    common.atomic_write_text(results / "metrics_test_per_term.tsv", pd.DataFrame(term_rows).to_csv(sep="\t", index=False))
    common.atomic_write_text(results / "metrics_test_namespace.tsv", pd.DataFrame(ns_rows).to_csv(sep="\t", index=False))
    common.atomic_write_text(results / "metrics_partial.tsv", pd.DataFrame(partial_rows).to_csv(sep="\t", index=False))
    common.atomic_write_text(results / "metrics_bootstrap.tsv", pd.DataFrame(boot_rows).to_csv(sep="\t", index=False))
    published = pd.read_csv(dataio.phase1(cfg) / "results" / "metrics_test.tsv", sep="\t")
    log.info("phase1 published test table rows=%d", len(published))
    log.info("evaluation tables written")


def _metric(model, subset, micro, macro, n_terms, fmax, operating, n_masked) -> dict:
    return {
        "model": model,
        "subset": subset,
        "micro_auprc": micro,
        "macro_auprc": macro,
        "n_terms_macro": n_terms,
        "fmax": fmax.get("fmax"),
        "fmax_threshold_on_this_split": fmax.get("threshold"),
        "precision": operating["precision"],
        "recall": operating["recall"],
        "coverage": operating["coverage"],
        "mean_terms_called": operating["mean_terms_called"],
        "n_masked": n_masked,
        "n_called": operating["n_called"],
    }


def _take(y, mask, ids, row_of):
    rows = [row_of[protein_id] for protein_id in ids]
    return y[rows], mask[rows]


def _combos(frame: pd.DataFrame) -> list[str]:
    out = []
    for eggnog, diamond, interpro in zip(frame["has_eggnog"], frame["has_diamond"], frame["has_interpro"]):
        parts = [name for name, flag in (("eggnog", eggnog), ("diamond", diamond), ("interpro", interpro)) if bool(flag)]
        out.append("+".join(parts) if parts else "none")
    return out


def _scores(cfg, model_name: str, protein_ids: list[str], species_of: dict, terms: list[str]) -> np.ndarray:
    grouped = defaultdict(list)
    for index, protein_id in enumerate(protein_ids):
        grouped[species_of[protein_id]].append((index, protein_id))
    out = np.empty((len(protein_ids), len(terms)), dtype=np.float32)
    root = cfg["paths"]["work"] / "scores" / model_name
    for species, pairs in grouped.items():
        ids = (root / f"{species}.ids.txt").read_text().splitlines()
        pos = {protein_id: index for index, protein_id in enumerate(ids)}
        matrix = np.load(root / f"{species}.npy", mmap_mode="r")
        dest = np.array([index for index, _ in pairs])
        src = np.array([pos[protein_id] for _, protein_id in pairs])
        out[dest] = np.asarray(matrix[src], dtype=np.float32)
    return out


def _rescore_phase1(cfg, proteins: pd.DataFrame, log) -> None:
    root = cfg["paths"]["work"] / "scores" / "P1_MLP"
    if (root / "COMPLETE").is_file():
        log.info("P1 rescore cache exists")
        return
    root.mkdir(parents=True, exist_ok=True)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    payload = torch.load(dataio.phase1(cfg) / "work" / "models" / "mlp.pt", map_location=device, weights_only=False)
    net = Phase1MLP(payload["in_dim"], payload["n_go"], payload["n_pfam"], payload["dropout"]).to(device)
    net.load_state_dict(payload["state_dict"])
    net.eval()
    mean, std = dataio.load_scaler(cfg)
    store = dataio.EmbeddingStore(cfg)
    for species, frame in proteins.groupby("species", sort=True):
        ids = frame["protein_id"].astype(str).tolist()
        features = dataio.apply_scaler(store.rows(ids), mean, std)
        probs = []
        with torch.no_grad():
            for start in range(0, len(features), 4096):
                xb = torch.tensor(features[start : start + 4096], dtype=torch.float32, device=device)
                logits = net(xb)
                probs.append(torch.sigmoid(logits.float()).cpu().numpy())
        np.save(root / f"{species}.npy", np.concatenate(probs).astype(np.float32))
        (root / f"{species}.ids.txt").write_text("".join(f"{protein_id}\n" for protein_id in ids))
        log.info("rescored P1 %s", species)
    common.atomic_write_text(root / "COMPLETE", "ok\n")


def _bootstrap(cfg, y, mask, scores, calls, hogs, log) -> list[dict]:
    keep_idx = np.flatnonzero(mask)
    yk = y[keep_idx]
    hog = hogs[keep_idx]
    groups = defaultdict(list)
    for index, group in enumerate(hog):
        groups[group].append(index)
    keys = list(groups)
    blocks = [np.array(groups[key], dtype=np.int64) for key in keys]
    rng = np.random.default_rng(int(cfg["seed"]))
    names = [name for name in scores if name != "P1_MLP"]
    base_s = {name: scores[name][keep_idx] for name in scores}
    base_c = {name: calls[name][keep_idx] for name in calls}
    n_req = int(cfg["bootstrap_n"])
    t0 = time.perf_counter()
    first = _one_bootstrap(blocks, yk, base_s, base_c, rng, names, int(cfg["macro_min_positives"]))
    elapsed = time.perf_counter() - t0
    n_use = n_req
    budget = 1200.0
    if elapsed * n_req > budget:
        n_use = max(100, int(budget / max(elapsed, 1e-3)))
        log.warning("bootstrap reduced from %d to %d because one replicate took %.2f s", n_req, n_use, elapsed)
    rows = []
    deltas = {name: {"micro": [], "macro": [], "precision": [], "recall": [], "coverage": []} for name in names}
    point = _point(yk, base_s, base_c, int(cfg["macro_min_positives"]))

    def _store(sample) -> None:
        for name in names:
            for key in deltas[name]:
                deltas[name][key].append(sample[name][key] - sample["P1_MLP"][key])

    _store(first)
    for _ in range(n_use - 1):
        _store(_one_bootstrap(blocks, yk, base_s, base_c, rng, names, int(cfg["macro_min_positives"])))
    for name in names:
        for key, values in deltas[name].items():
            arr = np.array(values, dtype=np.float64)
            rows.append(
                {
                    "model": name,
                    "baseline": "P1_MLP",
                    "metric": key,
                    "point_delta": point[name][key] - point["P1_MLP"][key],
                    "ci_low": float(np.percentile(arr, 2.5)) if len(arr) else float("nan"),
                    "ci_high": float(np.percentile(arr, 97.5)) if len(arr) else float("nan"),
                    "n_bootstrap": int(len(arr)),
                    "n_requested": n_req,
                }
            )
    return rows


def _point(y, scores, calls, min_pos) -> dict:
    mask = np.ones(len(y), dtype=bool)
    out = {}
    for name in scores:
        micro = micro_auprc(y, scores[name], mask)
        macro = macro_auprc(y, scores[name], mask, min_pos)[0]
        op = protein_operating_point(y, calls[name])
        out[name] = {"micro": micro, "macro": macro, "precision": op["precision"], "recall": op["recall"], "coverage": op["coverage"]}
    return out


def _one_bootstrap(blocks, y, scores, calls, rng, names, min_pos) -> dict:
    chosen = rng.integers(0, len(blocks), size=len(blocks))
    idx = np.concatenate([blocks[int(item)] for item in chosen])
    return _point(y[idx], {name: value[idx] for name, value in scores.items()}, {name: value[idx] for name, value in calls.items()}, min_pos)


def _seed_sensitivity(cfg, proteins, y_go, mask_go, split, terms, species_of, row_of, lam, min_pos, grid, rows, log) -> None:
    test_ids = split.loc[split["split"].eq("test"), "protein_id"].astype(str).tolist()
    val_ids = split.loc[split["split"].eq("val"), "protein_id"].astype(str).tolist()
    y_test, m_test = _take(y_go, mask_go, test_ids, row_of)
    y_val, m_val = _take(y_go, mask_go, val_ids, row_of)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    import infer

    mean, std = dataio.load_scaler(cfg)
    store = dataio.EmbeddingStore(cfg)
    for seed in cfg["sensitivity_seeds"]:
        for model_name, model_lam in (("P2_semantic_CL", lam), ("P2_semantic_BCE", 0.0), ("P2_random_CL", lam)):
            checkpoint = dataio.run_dir(cfg, model_name, int(seed), float(model_lam)) / "best.pt"
            if not checkpoint.is_file():
                log.info("seed sensitivity missing %s seed %s", model_name, seed)
                rows.append({"model": model_name, "subset": f"seed_{seed}", "note": "missing_checkpoint"})
                continue
            net, _state, text = infer.load_checkpoint(checkpoint, device)
            val_x = dataio.apply_scaler(store.rows(val_ids), mean, std)
            val_scores = infer.probabilities(net, text, val_x, device)
            info = {}
            for col, term in enumerate(terms):
                info[term] = per_term_threshold(val_scores[m_val, col], y_val[m_val, col], float(cfg["target_val_precision"]), int(cfg["min_val_true_positives"]))
            test_x = dataio.apply_scaler(store.rows(test_ids), mean, std)
            scores = infer.probabilities(net, text, test_x, device)
            calls = apply_term_thresholds(scores, terms, info)
            micro = micro_auprc(y_test, scores, m_test)
            macro, n_terms, _per = macro_auprc(y_test, scores, m_test, min_pos)
            op = protein_operating_point(y_test[m_test], calls[m_test])
            fmax = protein_fmax(y_test[m_test], scores[m_test], grid)
            row = _metric(model_name, f"seed_{seed}", micro, macro, n_terms, fmax, op, int(m_test.sum()))
            rows.append(row)
            log.info("seed %s %s micro=%.5f", seed, model_name, micro)
    present = [row for row in rows if str(row.get("subset", "")).startswith("seed_")]
    common.atomic_write_text(cfg["paths"]["results"] / "metrics_seed_sensitivity.tsv", pd.DataFrame(present).to_csv(sep="\t", index=False))


if __name__ == "__main__":
    main()
