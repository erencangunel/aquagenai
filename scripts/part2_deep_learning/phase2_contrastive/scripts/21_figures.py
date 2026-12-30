"""Step 21. Figures from the result tables. 300 dpi PNG and PDF."""

from __future__ import annotations

import argparse
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import common

COLORS = {
    "P1_MLP": "#4C78A8",
    "P2_semantic_BCE": "#F58518",
    "P2_semantic_CL": "#E45756",
    "P2_random_CL": "#54A24B",
    "P2_shuffled_CL": "#B279A2",
}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    for path in cfg.get("extra_pythonpath") or []:
        if path not in sys.path:
            sys.path.append(path)
    log = common.get_logger("21_figures", cfg["paths"]["logs"] / "21_figures.log")
    results = cfg["paths"]["results"]
    fig_dir = results / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    test = pd.read_csv(results / "metrics_test.tsv", sep="\t")
    test = test.loc[test["subset"].eq("all_test")]
    _bars(test, fig_dir / "01_test_model_comparison")
    _precision(results, fig_dir / "02_precision_coverage")
    _transitions(results, fig_dir / "03_dark_rescue_upset")
    _tiers(results, fig_dir / "04_dark_tier_coverage")
    _specificity(results, fig_dir / "05_go_specificity")
    _families(results, fig_dir / "06_dark_family_consistency")
    _embedding(cfg, fig_dir / "07_semantic_embedding_space", log)
    _curves(cfg, fig_dir / "08_training_curves")
    _delta(results, fig_dir / "09_per_term_delta_ap")
    _partial(results, fig_dir / "10_partial_hog_generalization")
    log.info("figures written")


def _save(fig, path) -> None:
    fig.savefig(path.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def _bars(test, path) -> None:
    order = [name for name in COLORS if name in set(test["model"])]
    frame = test.set_index("model").loc[order]
    fig, ax = plt.subplots(figsize=(8, 4.5))
    x = np.arange(len(order))
    ax.bar(x - 0.15, frame["micro_auprc"], width=0.3, label="micro-AUPRC", color="#4C78A8")
    ax.bar(x + 0.15, frame["macro_auprc"], width=0.3, label="macro-AUPRC", color="#E45756")
    ax.set_xticks(x, order, rotation=20, ha="right")
    ax.set_ylim(0, 1)
    ax.legend()
    ax.set_title(f"Unseen-HOG test, n_masked={int(frame['n_masked'].iloc[0])}")
    _save(fig, path)


def _precision(results, path) -> None:
    curve = pd.read_csv(results / "precision_coverage_curve.tsv", sep="\t")
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    for (model, split), part in curve.groupby(["model", "split"]):
        ax.plot(
            part["coverage"],
            part["precision"],
            label=f"{model} {split}",
            color=COLORS.get(model, "#333333"),
            ls="-" if split == "val" else "--",
        )
    ax.axhline(0.80, color="black", lw=0.8, ls=":")
    ax.set_xlabel("Coverage")
    ax.set_ylabel("Precision")
    ax.set_title("Precision-coverage; solid val, dashed test")
    ax.legend(fontsize=7)
    _save(fig, path)


def _transitions(results, path) -> None:
    frame = pd.read_csv(results / "dark_transition_counts.tsv", sep="\t")
    frame = frame.loc[frame["category"].isin(["both_called", "p1_only", "p2_only", "neither"])]
    fig, axes = plt.subplots(1, 2, figsize=(8, 4))
    for ax, scope in zip(axes, ["strict_dark", "none"]):
        part = frame.loc[frame["scope"].eq(scope)]
        ax.bar(part["category"], part["n"], color="#4C78A8")
        ax.set_title(f"{scope} n={int(part['n_scope'].iloc[0]) if len(part) else 0}")
        ax.tick_params(axis="x", rotation=20)
    _save(fig, path)


def _tiers(results, path) -> None:
    frame = pd.read_csv(results / "dark_transition_counts.tsv", sep="\t")
    part = frame.loc[frame["category"].eq("tier") & frame["scope"].eq("strict_dark")]
    fig, ax = plt.subplots(figsize=(7, 4))
    if len(part):
        x = np.arange(len(part))
        ax.bar(x - 0.15, part["p1"] / part["n"], width=0.3, label="P1 any")
        ax.bar(x + 0.15, part["p2"] / part["n"], width=0.3, label="P2 any")
        ax.set_xticks(x, [f"{tier}\nn={n}" for tier, n in zip(part["tier"], part["n"])], fontsize=8)
    ax.set_ylim(0, 1)
    ax.legend()
    ax.set_title("Strict dark coverage by tier")
    _save(fig, path)


def _specificity(results, path) -> None:
    frame = pd.read_csv(results / "dark_specificity.tsv", sep="\t")
    part = frame.loc[frame["record"].eq("summary") & frame["subset"].eq("intersection_both_go")]
    fig, ax = plt.subplots(figsize=(6, 4))
    if len(part):
        ax.bar(part["source"], part["broad_call_fraction"], color="#E45756")
    ax.set_ylabel("Fraction of calls that are GO:0003824 or GO:0060089")
    ax.set_title("Broad-term share on proteins both models call")
    _save(fig, path)


def _families(results, path) -> None:
    frame = pd.read_csv(results / "dark_family_consistency.tsv", sep="\t")
    summary = frame.loc[frame["record"].eq("summary")].iloc[0]
    families = frame.loc[frame["record"].eq("family"), "mean_jaccard"].dropna()
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.hist(families, bins=20, color="#4C78A8")
    ax.axvline(summary["observed"], color="#E45756", label=f"observed {summary['observed']:.3f}")
    ax.axvline(summary["null_mean"], color="#54A24B", label=f"null {summary['null_mean']:.3f}")
    ax.legend()
    ax.set_title(f"B2 families n={int(summary['n_families'])}")
    _save(fig, path)


def _embedding(cfg, path, log) -> None:
    try:
        import umap
    except Exception as exc:
        log.warning("UMAP figure skipped: %s", exc)
        return
    import torch

    import dataio
    import infer

    lock = __import__("json").loads((cfg["paths"]["work"] / "models" / "locked_selection.json").read_text())
    run = dataio.run_dir(cfg, "P2_semantic_CL", 42, float(lock["lambda"]))
    device = torch.device("cpu")
    net, _state, text = infer.load_checkpoint(run / "best.pt", device)
    rng = np.random.default_rng(int(cfg["seed"]))
    train_ids = (cfg["paths"]["work"] / "cache" / "train_ids.txt").read_text().splitlines()
    split = dataio.load_split(cfg)
    test_ids = split.loc[split["split"].eq("test"), "protein_id"].astype(str).tolist()
    train_pick = rng.choice(train_ids, size=min(5000, len(train_ids)), replace=False).tolist()
    test_pick = rng.choice(test_ids, size=min(2000, len(test_ids)), replace=False).tolist()
    store = dataio.EmbeddingStore(cfg)
    mean, std = dataio.load_scaler(cfg)
    features = dataio.apply_scaler(store.rows(train_pick + test_pick), mean, std)
    with torch.no_grad():
        z_protein = net.project_protein(torch.tensor(features)).numpy()
        z_text = net.project_text(torch.tensor(text, dtype=torch.float32)).numpy()
    points = np.vstack([z_protein, z_text])
    layout = umap.UMAP(random_state=int(cfg["seed"])).fit_transform(points)
    fig, ax = plt.subplots(figsize=(6, 5))
    n_train = len(train_pick)
    ax.scatter(layout[:n_train, 0], layout[:n_train, 1], s=2, c="#4C78A8", label=f"train n={n_train}", alpha=0.5)
    ax.scatter(layout[n_train:-len(text), 0], layout[n_train:-len(text), 1], s=2, c="#F58518", label=f"test n={len(test_pick)}", alpha=0.5)
    ax.scatter(layout[-len(text):, 0], layout[-len(text):, 1], s=12, c="#E45756", label=f"GO n={len(text)}")
    ax.legend(markerscale=3, fontsize=8)
    ax.set_title("Projection space, visual only")
    _save(fig, path)


def _curves(cfg, path) -> None:
    import json

    lock = json.loads((cfg["paths"]["work"] / "models" / "locked_selection.json").read_text())
    fig, ax = plt.subplots(figsize=(6, 4))
    for model, lam in (("P2_semantic_CL", float(lock["lambda"])), ("P2_semantic_BCE", 0.0)):
        history = pd.read_csv(dataio_history(cfg, model, lam), sep="\t")
        ax.plot(history["epoch"], history["val_micro"], label=f"{model} val micro", color=COLORS[model])
    ax.set_xlabel("Epoch")
    ax.set_ylabel("Validation micro-AUPRC")
    ax.legend(fontsize=8)
    _save(fig, path)


def dataio_history(cfg, model, lam):
    return cfg["paths"]["work"] / "models" / model / "seed_42" / f"lambda_{lam:g}" / "history.tsv"


def _delta(results, path) -> None:
    terms = pd.read_csv(results / "metrics_test_per_term.tsv", sep="\t")
    p1 = terms.loc[terms["model"].eq("P1_MLP"), ["go_id", "ap", "support", "namespace"]].rename(columns={"ap": "ap_p1"})
    p2 = terms.loc[terms["model"].eq("P2_semantic_CL"), ["go_id", "ap"]].rename(columns={"ap": "ap_p2"})
    merged = p1.merge(p2, on="go_id")
    merged["delta"] = merged["ap_p2"] - merged["ap_p1"]
    merged = merged.dropna().sort_values("delta")
    fig, ax = plt.subplots(figsize=(8, 4.5))
    colors = merged["namespace"].map({"molecular_function": "#4C78A8", "biological_process": "#F58518", "cellular_component": "#54A24B"}).fillna("#999999")
    ax.scatter(merged["support"], merged["delta"], c=colors, s=16)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xlabel("Test support")
    ax.set_ylabel("AP P2_semantic_CL - P1_MLP")
    ax.set_title("Per-term AP change")
    _save(fig, path)


def _partial(results, path) -> None:
    frame = pd.read_csv(results / "metrics_partial.tsv", sep="\t")
    part = frame.loc[frame["subset"].isin(["train_hog_seen", "train_hog_unseen"]) & frame["model"].isin(["P1_MLP", "P2_semantic_CL"])]
    fig, ax = plt.subplots(figsize=(6, 4))
    if len(part):
        labels = [f"{model}\n{subset}\nn={int(n)}" for model, subset, n in zip(part["model"], part["subset"], part["n_masked"])]
        ax.bar(labels, part["micro_auprc"], color="#4C78A8")
        ax.tick_params(axis="x", labelsize=7)
    ax.set_ylim(0, 1)
    ax.set_title("Partial proteins, train HOG seen vs unseen")
    _save(fig, path)


if __name__ == "__main__":
    main()
