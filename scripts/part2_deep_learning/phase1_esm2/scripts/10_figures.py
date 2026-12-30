#!/usr/bin/env python3
"""Step 10. Figures. Every number is read from the result tables."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import common
import data


def _save(fig, path: Path, dpi: int) -> None:
    fig.savefig(path, dpi=dpi)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default=None)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    common.ensure_dirs(cfg)
    common.set_seeds(int(cfg["seed"]))
    log = common.get_logger("10_figures", cfg["paths"]["logs"] / "10_figures.log")
    dpi = int(cfg["figures"]["dpi"])
    results = cfg["paths"]["results"]
    fig_dir = results / "figures"
    colors = common.COLORS

    coverage = pd.read_csv(results / "coverage_table.tsv", sep="\t")
    fig, ax = plt.subplots(figsize=(10, 6), constrained_layout=True)
    y = np.arange(len(coverage))
    ax.barh(y, coverage["frac_excl_gar"], color=[colors.get(row, colors["mlp"]) for row in coverage["row_id"]], label="excluding spotted gar")
    ax.set_yticks(y)
    ax.set_yticklabels(coverage["description"])
    ax.set_xlabel("Fraction of proteins in the denominator")
    ax.set_xlim(0, 1)
    ax.invert_yaxis()
    _save(fig, fig_dir / "coverage_bars.png", dpi)

    metrics = pd.read_csv(results / "metrics_test.tsv", sep="\t")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), constrained_layout=True)
    models = ["mlp", "knn", "prior", "composition"]
    present = [model for model in models if model in set(metrics["model"])]
    x = np.arange(len(present))
    width = 0.35
    for ax, column, title in (
        (axes[0], "micro_auprc", "Test micro-AUPRC"),
        (axes[1], "fmax", "Test protein-centric Fmax"),
    ):
        for offset, head, color in ((-width / 2, "go", colors["eggnog"]), (width / 2, "pfam", colors["diamond"])):
            values = []
            for model in present:
                part = metrics.loc[(metrics["model"] == model) & (metrics["head"] == head), column]
                values.append(float(part.iloc[0]) if len(part) else np.nan)
            ax.bar(x + offset, values, width=width, label=head, color=color)
        ax.set_xticks(x)
        ax.set_xticklabels(present)
        ax.set_ylim(0, 1)
        ax.set_ylabel(title)
        ax.set_xlabel("Model")
        ax.legend()
    _save(fig, fig_dir / "test_metrics.png", dpi)

    per_term = pd.read_csv(results / "metrics_test_per_term.tsv", sep="\t")
    go = per_term.loc[(per_term["head"] == "go") & (per_term["model"] == "mlp")].dropna(subset=["auprc"]).sort_values("auprc")
    fig, ax = plt.subplots(figsize=(8, max(4, 0.28 * len(go))), constrained_layout=True)
    ax.barh(np.arange(len(go)), go["auprc"], color=colors["mlp"])
    ax.set_yticks(np.arange(len(go)))
    ax.set_yticklabels([f"{term} (n={int(n)})" for term, n in zip(go["term"], go["n_positives"])], fontsize=8)
    ax.set_xlabel("Test AUPRC")
    ax.set_xlim(0, 1)
    _save(fig, fig_dir / "per_term_auprc.png", dpi)

    curve = pd.read_csv(results / "precision_coverage_curve.tsv", sep="\t")
    fig, ax = plt.subplots(figsize=(6.5, 5), constrained_layout=True)
    for split_name, color in (("val_go", colors["eggnog"]), ("test_go", colors["mlp"]), ("val_pfam", colors["diamond"]), ("test_pfam", colors["knn"])):
        part = curve.loc[curve["split"] == split_name].sort_values("coverage")
        if part.empty:
            continue
        ax.plot(part["coverage"], part["precision"], label=split_name, color=color)
        above = part.loc[part["precision"] >= 0.80]
        if not above.empty:
            # Most permissive point that still has precision >= 0.80: largest coverage.
            mark = above.sort_values("coverage").iloc[-1]
            ax.scatter([mark["coverage"]], [mark["precision"]], color=color, zorder=3)
    ax.axhline(0.80, color="0.4", linestyle="--", linewidth=1, label="P=0.80")
    ax.set_xlabel("Coverage (fraction of proteins with a prediction)")
    ax.set_ylabel("Protein-centric precision")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.legend(fontsize=8)
    _save(fig, fig_dir / "precision_coverage_curve.png", dpi)

    partial = pd.read_csv(results / "metrics_partial.tsv", sep="\t")
    part = partial.loc[(partial["model"] == "mlp") & (partial["tool_combo"] != "all_partial")]
    fig, ax = plt.subplots(figsize=(9, 4.5), constrained_layout=True)
    combos = sorted(part["tool_combo"].unique())
    x = np.arange(len(combos))
    width = 0.35
    for offset, head, color in ((-width / 2, "go", colors["eggnog"]), (width / 2, "pfam", colors["diamond"])):
        values = []
        for combo in combos:
            values.append(float(part.loc[(part["tool_combo"] == combo) & (part["head"] == head), "recall_at_val_threshold"].iloc[0]))
        ax.bar(x + offset, values, width=width, label=head, color=color)
    ax.set_xticks(x)
    ax.set_xticklabels(combos, rotation=20, ha="right")
    ax.set_ylabel("Recall at the validation threshold")
    ax.set_xlabel("Tools with a hit")
    ax.set_ylim(0, 1)
    ax.legend()
    _save(fig, fig_dir / "partial_set.png", dpi)

    dark = pd.read_csv(results / "metrics_dark.tsv", sep="\t")
    tiers = dark.loc[(dark["record_type"] == "coverage") & (dark["scope"] == "tier")]
    fig, ax = plt.subplots(figsize=(7, 4), constrained_layout=True)
    ax.bar(tiers["tier"], tiers["coverage_either"], color=[colors.get(tier, colors["dark"]) for tier in tiers["tier"]])
    ax.set_ylabel("Fraction called at P>=0.80")
    ax.set_xlabel("Dark-protein tier")
    ax.set_ylim(0, 1)
    ax.tick_params(axis="x", rotation=15)
    _save(fig, fig_dir / "dark_coverage_by_tier.png", dpi)

    null = np.load(results / "dark_family_null.npz")
    fig, ax = plt.subplots(figsize=(6.5, 4.5), constrained_layout=True)
    if len(null["thresholded"]):
        ax.hist(null["thresholded"], bins=30, color=colors["knn"], label="permutation null")
    ax.axvline(float(null["thresholded_observed"]), color=colors["mlp"], linewidth=2, label="observed mean Jaccard")
    ax.set_xlabel("Mean within-family Jaccard of called GO-slim sets")
    ax.set_ylabel("Permutations")
    ax.legend()
    _save(fig, fig_dir / "dark_family_consistency.png", dpi)

    log_path = results / "training_log.tsv"
    if log_path.exists():
        frame = pd.read_csv(log_path, sep="\t")
        fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
        axes[0].plot(frame["epoch"], frame["train_loss"], label="train loss", color=colors["mlp"])
        axes[0].plot(frame["epoch"], frame["val_loss"], label="val loss", color=colors["knn"])
        axes[0].set_xlabel("Epoch")
        axes[0].set_ylabel("Masked BCE loss")
        axes[0].legend()
        axes[1].plot(frame["epoch"], frame["val_auprc_go"], label="val GO micro-AUPRC", color=colors["eggnog"])
        axes[1].plot(frame["epoch"], frame["val_auprc_pfam"], label="val Pfam micro-AUPRC", color=colors["diamond"])
        axes[1].plot(frame["epoch"], frame["val_auprc_mean"], label="mean", color=colors["mlp"])
        axes[1].set_xlabel("Epoch")
        axes[1].set_ylabel("Micro-AUPRC")
        axes[1].set_ylim(0, 1)
        axes[1].legend()
        _save(fig, fig_dir / "training_curves.png", dpi)

    proteins = data.load_index(cfg)
    rng = np.random.default_rng(int(cfg["seed"]))
    consensus = proteins.loc[proteins["set"] == "consensus", "protein_id"].to_numpy()
    n_sample = min(int(cfg["evaluate"]["umap_consensus_n"]), len(consensus))
    chosen = rng.choice(consensus, size=n_sample, replace=False)
    dark_ids = proteins.loc[proteins["in_dark7852"], ["protein_id", "dark_tier"]]
    plot = pd.DataFrame({"protein_id": chosen, "kind": "consensus", "dark_tier": ""})
    dark_plot = dark_ids.rename(columns={}).assign(kind="dark")
    plot = pd.concat([plot, dark_plot[["protein_id", "kind", "dark_tier"]]], ignore_index=True)
    plot = plot.drop_duplicates("protein_id", keep="last")
    log.info("UMAP points consensus_sample=%d dark=%d unique=%d", n_sample, len(dark_ids), len(plot))
    import umap

    matrix = data.load_embeddings(cfg, plot["protein_id"].tolist())
    embedding = umap.UMAP(n_components=2, metric="cosine", random_state=int(cfg["seed"]), low_memory=True)
    xy = embedding.fit_transform(matrix)
    fig, ax = plt.subplots(figsize=(7.5, 6.5), constrained_layout=True)
    consensus_mask = plot["kind"].to_numpy() == "consensus"
    ax.scatter(xy[consensus_mask, 0], xy[consensus_mask, 1], s=2, c=colors["consensus"], alpha=0.25, label="consensus sample", linewidths=0)
    for tier, color in (
        ("A_rescuable", colors["A_rescuable"]),
        ("B2_dark_clade", colors["B2_dark_clade"]),
        ("B_lineage_restricted", colors["B_lineage_restricted"]),
        ("C_unassigned", colors["C_unassigned"]),
    ):
        mask = plot["dark_tier"].to_numpy() == tier
        if mask.any():
            ax.scatter(xy[mask, 0], xy[mask, 1], s=6, c=color, label=tier, linewidths=0)
    ax.set_xlabel("UMAP 1 (cosine, arbitrary units)")
    ax.set_ylabel("UMAP 2 (cosine, arbitrary units)")
    ax.legend(markerscale=3, fontsize=8)
    _save(fig, fig_dir / "umap_embeddings.png", dpi)
    written = sorted(path.name for path in fig_dir.glob("*.png"))
    log.info("figures: %s", written)
    summary_path = results / "results_summary.json"
    if summary_path.exists():
        summary = common.read_json(summary_path)
        summary["figures"] = written
        common.write_json(summary_path, summary)


if __name__ == "__main__":
    main()
