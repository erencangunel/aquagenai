"""Step 22. Write the Phase 2 report from output files only."""

from __future__ import annotations

import argparse
import json
import platform

import pandas as pd

import common


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    results = cfg["paths"]["results"]
    test = pd.read_csv(results / "metrics_test.tsv", sep="\t")
    primary = test.loc[test["subset"].eq("all_test")].set_index("model")
    boot = pd.read_csv(results / "metrics_bootstrap.tsv", sep="\t")
    trans = pd.read_csv(results / "dark_transition_counts.tsv", sep="\t")
    lock = json.loads((cfg["paths"]["work"] / "models" / "locked_selection.json").read_text())
    qc = pd.read_csv(results / "phase1_qc.tsv", sep="\t")
    encoder = json.loads((cfg["paths"]["work"] / "text" / "text_encoder_manifest.json").read_text())
    external = json.loads((results / "external_evidence_manifest.json").read_text())

    def metric(model: str, column: str) -> float:
        return float(primary.loc[model, column])

    def ci(model: str, name: str) -> str:
        row = boot.loc[(boot["model"] == model) & (boot["metric"] == name)]
        if row.empty:
            return "not available"
        item = row.iloc[0]
        return f"{item['point_delta']:.4f} (95% CI {item['ci_low']:.4f}, {item['ci_high']:.4f}, n={int(item['n_bootstrap'])})"

    def transition(scope: str, category: str) -> int:
        part = trans.loc[(trans["scope"] == scope) & (trans["category"] == category), "n"]
        return int(part.iloc[0]) if len(part) else -1

    p1_micro = metric("P1_MLP", "micro_auprc")
    cl_micro = metric("P2_semantic_CL", "micro_auprc")
    bce_micro = metric("P2_semantic_BCE", "micro_auprc")
    rnd_micro = metric("P2_random_CL", "micro_auprc")
    shuf_micro = metric("P2_shuffled_CL", "micro_auprc")
    cl_beats_p1 = cl_micro > p1_micro
    cl_beats_bce = cl_micro > bce_micro
    text_beats_controls = cl_micro > rnd_micro and cl_micro > shuf_micro
    if cl_beats_p1 and cl_beats_bce and text_beats_controls:
        verdict = "P2_semantic_CL is higher than P1_MLP, the BCE ablation, and both text controls on test micro-AUPRC. Read the bootstrap intervals before treating the gain as stable. Coverage and precision still have to be read together."
    elif not cl_beats_p1:
        verdict = "On this shared retrospective test, P1_MLP remains the stronger GO annotator. Phase 2 does not replace it."
    else:
        verdict = "P2_semantic_CL is not supported as a semantic-alignment gain: it does not clear both the BCE ablation and the random/shuffled controls."
    dark_net = transition("strict_dark", "p2_only") - transition("strict_dark", "p1_only")
    lines = [
        "# Phase 2 sonuçları",
        "",
        "Bu karşılaştırma retrospective bir shared benchmark'tır. Phase 1 test etiketleri Phase 2 başlamadan görülmüştü. Test, eşik veya lambda seçiminde kullanılmadı.",
        "",
        "## Karar",
        "",
        verdict,
        "",
        f"Seçilen model P2_semantic_CL, seed 42, lambda {lock['lambda']}. Seçim metriği validation GO micro-AUPRC, yakın eşitlikte macro-AUPRC. Validation micro {lock['val_micro']:.6f}, macro {lock['val_macro']:.6f}.",
        "",
        "## Test",
        "",
        f"P1_MLP micro {p1_micro:.6f}, macro {metric('P1_MLP', 'macro_auprc'):.6f}, precision {metric('P1_MLP', 'precision'):.6f}, recall {metric('P1_MLP', 'recall'):.6f}, coverage {metric('P1_MLP', 'coverage'):.6f}.",
        f"P2_semantic_BCE micro {bce_micro:.6f}, macro {metric('P2_semantic_BCE', 'macro_auprc'):.6f}, precision {metric('P2_semantic_BCE', 'precision'):.6f}, recall {metric('P2_semantic_BCE', 'recall'):.6f}, coverage {metric('P2_semantic_BCE', 'coverage'):.6f}.",
        f"P2_semantic_CL micro {cl_micro:.6f}, macro {metric('P2_semantic_CL', 'macro_auprc'):.6f}, precision {metric('P2_semantic_CL', 'precision'):.6f}, recall {metric('P2_semantic_CL', 'recall'):.6f}, coverage {metric('P2_semantic_CL', 'coverage'):.6f}.",
        f"P2_random_CL micro {rnd_micro:.6f}. P2_shuffled_CL micro {shuf_micro:.6f}.",
        "",
        f"CL - P1 micro delta {ci('P2_semantic_CL', 'micro')}.",
        f"CL - P1 macro delta {ci('P2_semantic_CL', 'macro')}.",
        f"CL - P1 precision delta {ci('P2_semantic_CL', 'precision')}.",
        f"CL - P1 recall delta {ci('P2_semantic_CL', 'recall')}.",
        f"CL - P1 coverage delta {ci('P2_semantic_CL', 'coverage')}.",
        "",
        "Fmax eşiği yalnız o splitin eğrisinden hesaplanan betimsel bir sayıdır. Çağrılar validation eşiğini kullanır. Val hedefi P>=0.80 testte garanti değildir.",
        "",
        "## Dark proteome",
        "",
        f"Strict dark: both {transition('strict_dark', 'both_called')}, P1-only {transition('strict_dark', 'p1_only')}, P2-only {transition('strict_dark', 'p2_only')}, neither {transition('strict_dark', 'neither')}. Net P2-only eksi P1-only = {dark_net}.",
        f"None: both {transition('none', 'both_called')}, P1-only {transition('none', 'p1_only')}, P2-only {transition('none', 'p2_only')}, neither {transition('none', 'neither')}.",
        "",
        "Yeni bir GO çağrısı doğrulanmış kurtarma değildir. Dosyalardaki adayların validation_status alanı unverified_prediction.",
        "",
        external["reason"],
        "",
        "## Metin encoder",
        "",
        f"{encoder['model']} revision {encoder['revision']}, license {encoder['license']}, output dim {encoder['output_dim']}, weights sha256 {encoder['weights_sha256']}.",
        "",
        "## Phase 1 QC",
        "",
        f"QC satırı {len(qc)}. Mismatch sayısı {int((qc['status'] == 'mismatch').sum())}.",
        "",
        "Phase 1 Pfam çağrıları değişmeden taşındı. Phase 2 bir Pfam iyileştirmesi iddia etmez.",
        "",
        "## Seed duyarlılığı",
        "",
    ]
    seed_path = results / "metrics_seed_sensitivity.tsv"
    if seed_path.is_file():
        seeds = pd.read_csv(seed_path, sep="\t")
        if "micro_auprc" in seeds.columns and seeds["micro_auprc"].notna().any():
            for record in seeds.itertuples(index=False):
                lines.append(
                    f"{record.model} {record.subset}: micro {float(record.micro_auprc):.6f}, macro {float(record.macro_auprc):.6f}, precision {float(record.precision):.6f}, recall {float(record.recall):.6f}, coverage {float(record.coverage):.6f}."
                )
        else:
            lines.append("Seed 43 ve 44 checkpoint'leri bu rapor yazılırken yoktu.")
    else:
        lines.append("Seed tablosu yok.")
    lines.append("")
    common.atomic_write_text(results / "SONUC_PHASE2.md", "\n".join(lines))
    summary = {
        "verdict": verdict,
        "lock": lock,
        "test": primary.reset_index().to_dict(orient="records"),
        "bootstrap": boot.to_dict(orient="records"),
        "text_encoder": encoder,
        "external_evidence": external,
        "python": platform.python_version(),
        "seed": cfg["seed"],
    }
    common.write_json(results / "results_summary_phase2.json", summary)


if __name__ == "__main__":
    main()
