"""Step 11. Read-only QC of the finished Phase 1 tree.

Every count is measured from files. Reference targets live in config and are
checks, not substitutes for the measurement. A mismatch exits non-zero after
the QC table and manifest are written.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import common

REQUIRED_RELATIVE = [
    "work/index/proteins.parquet",
    "work/split/split.parquet",
    "work/labels/go_slim_terms.txt",
    "work/labels/pfam_terms.txt",
    "work/labels/Y_go.npz",
    "work/labels/Y_pfam.npz",
    "work/labels/mask.parquet",
    "work/models/mlp.pt",
    "work/models/scaler.npz",
    "work/models/thresholds.json",
    "results/results_summary.json",
    "results/metrics_test.tsv",
    "results/metrics_dark.tsv",
    "results/coverage_table.tsv",
    "data/go/go-basic.obo",
    "data/go/goslim_generic.obo",
    "data/dark_proteome/dark_proteins.tsv.gz",
    "data/dark_proteome/dark_families_B2.tsv",
    "data/dark_proteome/dark_B2_representatives.tsv",
    "config.yaml",
    "scripts/01_build_index.py",
    "scripts/04_make_labels.py",
    "scripts/08_predict_all.py",
    "scripts/09_evaluate.py",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Phase 1 input QC for Phase 2")
    parser.add_argument("--config", required=True)
    return parser.parse_args()


def read_terms(path: Path) -> list[str]:
    return [line.strip() for line in path.read_text().splitlines() if line.strip()]


def check_equal(rows: list[dict], name: str, measured, reference) -> None:
    status = "ok" if measured == reference else "mismatch"
    rows.append({"metric": name, "measured": measured, "reference": reference, "status": status})


def info(rows: list[dict], name: str, measured) -> None:
    rows.append({"metric": name, "measured": measured, "reference": "", "status": "info"})


def embedding_ok(path: Path, n_ids: int, dim: int) -> tuple[bool, str]:
    array = np.load(path, mmap_mode="r")
    if array.ndim != 2 or array.shape != (n_ids, dim):
        return False, f"shape {getattr(array, 'shape', None)} dtype {array.dtype}"
    if array.dtype != np.float16:
        return False, f"dtype {array.dtype}"
    bad = 0
    for start in range(0, array.shape[0], 8192):
        block = np.asarray(array[start : start + 8192])
        bad += int(np.size(block) - np.isfinite(block).sum())
    if bad:
        return False, f"nonfinite={bad}"
    return True, "float16 finite"


def main() -> None:
    args = parse_args()
    cfg = common.load_config(args.config)
    phase1 = Path(cfg["phase1_root"])
    log = common.get_logger("11_inspect_phase1", cfg["paths"]["logs"] / "11_inspect_phase1.log")
    log.info("phase1_root=%s phase2_root=%s", phase1, cfg["phase2_root"])
    if not phase1.is_dir():
        log.error("phase1_root is not a directory")
        sys.exit(1)

    rows: list[dict] = []
    missing = [rel for rel in REQUIRED_RELATIVE if not (phase1 / rel).is_file()]
    fasta_dir = phase1 / "data" / "proteins_canonical"
    fasta = sorted(fasta_dir.glob("*.fa")) if fasta_dir.is_dir() else []
    info(rows, "n_fasta", len(fasta))
    if len(fasta) != 25:
        rows.append({"metric": "n_fasta_expected", "measured": len(fasta), "reference": 25, "status": "mismatch"})
    else:
        check_equal(rows, "n_fasta_expected", 25, 25)
    if missing:
        log.error("missing %d phase1 files: %s", len(missing), ", ".join(missing))
        rows.append({"metric": "missing_files", "measured": len(missing), "reference": 0, "status": "mismatch"})
        _finish(cfg, rows, {}, log, failed=True)
        return
    check_equal(rows, "missing_files", 0, 0)

    proteins = pd.read_parquet(phase1 / "work" / "index" / "proteins.parquet")
    log.info("proteins columns=%s", ",".join(proteins.columns))
    n = len(proteins)
    ref = cfg["reference_counts"]
    check_equal(rows, "n_proteins", n, int(ref["n_proteins"]))
    duplicate_ids = int(proteins["protein_id"].duplicated().sum())
    check_equal(rows, "duplicate_protein_id", duplicate_ids, 0)
    species = sorted(proteins["species"].unique())
    info(rows, "n_species", len(species))
    check_equal(rows, "n_species_expected", len(species), 25)
    fasta_names = [path.stem for path in fasta]
    check_equal(rows, "species_match_fasta", int(species == fasta_names), 1)
    gar = proteins["species"].eq("spotted_gar")
    check_equal(rows, "n_excl_gar", int((~gar).sum()), int(ref["n_excl_gar"]))
    check_equal(rows, "n_spotted_gar", int(gar.sum()), n - int(ref["n_excl_gar"]))

    set_counts = proteins["set"].value_counts().to_dict()
    for name in ("consensus", "partial", "none", "unannotated"):
        info(rows, f"set_{name}", int(set_counts.get(name, 0)))
    # Phase 1 coverage all_three 603313 uses the excl-gar denominator.
    consensus = proteins["set"].eq("consensus")
    info(rows, "n_consensus_incl_gar", int(consensus.sum()))
    check_equal(rows, "n_consensus_excl_gar", int((consensus & ~gar).sum()), int(ref["n_consensus"]))
    check_equal(rows, "n_none", int(proteins["set"].eq("none").sum()), int(ref["n_none"]))
    check_equal(rows, "n_in_dark7852", int(proteins["in_dark7852"].sum()), int(ref["n_strict_dark_file"]))
    if "dark_strict" in proteins.columns:
        both = int((proteins["dark_strict"] & proteins["in_dark7852"]).sum())
        info(rows, "n_dark_strict_column", int(proteins["dark_strict"].sum()))
        info(rows, "dark_strict_and_file", both)
        none_and_dark = int((proteins["set"].eq("none") & proteins["in_dark7852"]).sum())
        info(rows, "none_and_strict_dark_overlap", none_and_dark)

    split = pd.read_parquet(phase1 / "work" / "split" / "split.parquet")
    info(rows, "split_columns", ",".join(split.columns))
    check_equal(rows, "split_duplicate_protein_id", int(split["protein_id"].duplicated().sum()), 0)
    split_counts = split["split"].value_counts().to_dict()
    for part in ("train", "val", "test"):
        check_equal(rows, f"n_{part}", int(split_counts.get(part, 0)), int(ref[f"n_{part}"]))
        hogs = set(split.loc[split["split"] == part, "hog"])
        check_equal(rows, f"n_{part}_hogs", len(hogs), int(ref[f"n_{part}_hogs"]))
    hog_sets = {part: set(split.loc[split["split"] == part, "hog"]) for part in ("train", "val", "test")}
    overlap = len(hog_sets["train"] & hog_sets["val"]) + len(hog_sets["train"] & hog_sets["test"]) + len(hog_sets["val"] & hog_sets["test"])
    check_equal(rows, "hog_split_overlap_pairs", overlap, 0)
    gar_in_split = int(split["species"].eq("spotted_gar").sum()) if "species" in split.columns else -1
    check_equal(rows, "spotted_gar_in_split", gar_in_split, 0)
    consensus_ids = set(proteins.loc[consensus, "protein_id"])
    split_outside = int((~split["protein_id"].isin(consensus_ids)).sum())
    check_equal(rows, "split_outside_consensus", split_outside, 0)

    merged_split = proteins.merge(split[["protein_id", "split", "hog"]], on="protein_id", how="left", suffixes=("", "_split"))
    hog_mismatch = int((merged_split["hog_split"].notna() & merged_split["hog"].ne(merged_split["hog_split"])).sum())
    check_equal(rows, "split_hog_disagrees_with_index", hog_mismatch, 0)
    train_hogs = hog_sets["train"]
    partial = proteins["set"].eq("partial")
    partial_share = int(proteins.loc[partial, "hog"].isin(train_hogs).sum())
    check_equal(rows, "partial_sharing_train_hog", partial_share, int(ref["partial_sharing_train_hog"]))
    info(rows, "n_partial", int(partial.sum()))
    info(rows, "partial_unseen_train_hog", int(partial.sum()) - partial_share)

    train_hash = set(merged_split.loc[merged_split["split"].eq("train"), "seq_hash"])
    test_rows = merged_split.loc[merged_split["split"].eq("test")]
    leaked = test_rows["seq_hash"].isin(train_hash)
    info(rows, "n_test_seq_hash_also_in_train", int(leaked.sum()))
    info(rows, "n_test_leaked_hashes", int(test_rows.loc[leaked, "seq_hash"].nunique()))
    info(rows, "n_test_leaked_hogs", int(test_rows.loc[leaked, "hog"].nunique()))

    go_terms = read_terms(phase1 / "work" / "labels" / "go_slim_terms.txt")
    pfam_terms = read_terms(phase1 / "work" / "labels" / "pfam_terms.txt")
    check_equal(rows, "n_go", len(go_terms), int(ref["n_go"]))
    check_equal(rows, "n_pfam", len(pfam_terms), int(ref["n_pfam"]))
    check_equal(rows, "go_terms_unique", len(set(go_terms)), len(go_terms))
    check_equal(rows, "pfam_terms_unique", len(set(pfam_terms)), len(pfam_terms))

    with np.load(phase1 / "work" / "labels" / "Y_go.npz", allow_pickle=True) as store:
        y_go_ids = store["protein_id"].astype(str)
        y_go_terms = [str(term) for term in store["terms"].tolist()]
        y_go_shape = tuple(int(v) for v in store["Y"].shape)
        y_go_dtype = str(store["Y"].dtype)
    with np.load(phase1 / "work" / "labels" / "Y_pfam.npz", allow_pickle=True) as store:
        y_pfam_ids = store["protein_id"].astype(str)
        y_pfam_terms = [str(term) for term in store["terms"].tolist()]
        y_pfam_shape = tuple(int(v) for v in store["Y"].shape)
    check_equal(rows, "Y_go_shape", str(y_go_shape), str((n, len(go_terms))))
    check_equal(rows, "Y_pfam_shape", str(y_pfam_shape), str((n, len(pfam_terms))))
    info(rows, "Y_go_dtype", y_go_dtype)
    ids_equal = bool(np.array_equal(y_go_ids, proteins["protein_id"].astype(str).to_numpy()) and np.array_equal(y_pfam_ids, y_go_ids))
    check_equal(rows, "label_protein_id_order_matches_index", int(ids_equal), 1)
    check_equal(rows, "Y_go_terms_match_txt", int(y_go_terms == go_terms), 1)
    check_equal(rows, "Y_pfam_terms_match_txt", int(y_pfam_terms == pfam_terms), 1)

    mask = pd.read_parquet(phase1 / "work" / "labels" / "mask.parquet")
    mask_order = bool(np.array_equal(mask["protein_id"].astype(str).to_numpy(), proteins["protein_id"].astype(str).to_numpy()))
    check_equal(rows, "mask_protein_id_order_matches_index", int(mask_order), 1)
    check_equal(rows, "mask_go", int(mask["mask_go"].sum()), int(ref["mask_go"]))
    check_equal(rows, "mask_pfam", int(mask["mask_pfam"].sum()), int(ref["mask_pfam"]))

    dim = int(cfg["protein_dim"])
    emb_missing = 0
    emb_bad = 0
    order_same = 0
    pred_missing = 0
    for name in species:
        ids_path = phase1 / "work" / "emb" / f"{name}.ids.txt"
        npy_path = phase1 / "work" / "emb" / f"{name}.npy"
        pred_path = phase1 / "work" / "preds" / f"{name}.parquet"
        if not ids_path.is_file() or not npy_path.is_file():
            emb_missing += 1
            log.error("missing embedding for %s", name)
            continue
        ids = [line.strip() for line in ids_path.read_text().splitlines() if line.strip()]
        index_ids = proteins.loc[proteins["species"].eq(name), "protein_id"].astype(str).tolist()
        if ids == index_ids:
            order_same += 1
        if set(ids) != set(index_ids) or len(ids) != len(index_ids) or len(ids) != len(set(ids)):
            emb_bad += 1
            log.error("embedding ids disagree with index for %s npy_ids=%d index=%d", name, len(ids), len(index_ids))
            continue
        ok, detail = embedding_ok(npy_path, len(ids), dim)
        if not ok:
            emb_bad += 1
            log.error("embedding %s failed: %s", name, detail)
        if not pred_path.is_file():
            pred_missing += 1
    check_equal(rows, "embedding_files_missing", emb_missing, 0)
    check_equal(rows, "embedding_id_or_array_failures", emb_bad, 0)
    info(rows, "species_whose_ids_txt_order_equals_index", order_same)
    check_equal(rows, "prediction_files_missing", pred_missing, 0)

    pred_frames = [pd.read_parquet(phase1 / "work" / "preds" / f"{name}.parquet") for name in species]
    preds = pd.concat(pred_frames, ignore_index=True)
    info(rows, "prediction_columns", ",".join(preds.columns))
    info(rows, "n_prediction_rows", len(preds))
    joined = proteins.merge(preds, on=["protein_id", "species"], how="left", validate="one_to_one", indicator=True)
    check_equal(rows, "proteins_missing_prediction", int((joined["_merge"] != "both").sum()), 0)
    go_called = joined["go_terms_called"].map(lambda value: len(common.term_list(value)) > 0)
    pfam_called = joined["pfam_terms_called"].map(lambda value: len(common.term_list(value)) > 0)
    any_from_lists = go_called | pfam_called
    if "called_mlp" in joined.columns:
        disagree = int((joined["called_mlp"].astype(bool) != any_from_lists).sum())
        check_equal(rows, "called_mlp_disagrees_with_term_lists", disagree, 0)
        any_called = joined["called_mlp"].astype(bool)
    else:
        any_called = any_from_lists
        rows.append({"metric": "called_mlp_column", "measured": "absent", "reference": "present", "status": "mismatch"})

    none = joined["set"].eq("none")
    dark = joined["in_dark7852"].astype(bool)
    none_called = int((none & any_called).sum())
    none_uncalled = int((none & ~any_called).sum())
    dark_called = int((dark & any_called).sum())
    dark_uncalled = int((dark & ~any_called).sum())
    check_equal(rows, "none_called_any", none_called, int(ref["none_called_any"]))
    check_equal(rows, "none_uncalled", none_uncalled, int(ref["none_uncalled"]))
    check_equal(rows, "strict_dark_called_any", dark_called, int(ref["strict_dark_called_any"]))
    check_equal(rows, "strict_dark_uncalled", dark_uncalled, int(ref["strict_dark_uncalled"]))
    info(rows, "none_called_go", int((none & go_called).sum()))
    info(rows, "none_called_pfam", int((none & pfam_called).sum()))
    info(rows, "strict_dark_called_go", int((dark & go_called).sum()))
    info(rows, "strict_dark_called_pfam", int((dark & pfam_called).sum()))

    scaler = np.load(phase1 / "work" / "models" / "scaler.npz")
    info(rows, "scaler_keys", ",".join(scaler.files))
    mean = scaler["mean"]
    std = scaler["std"]
    info(rows, "scaler_mean_shape", str(tuple(int(v) for v in mean.shape)))
    info(rows, "scaler_std_min", float(np.min(std)))
    check_equal(rows, "scaler_dim", int(mean.shape[-1]), dim)

    import json

    thresholds = json.loads((phase1 / "work" / "models" / "thresholds.json").read_text())
    terms = thresholds.get("terms", {})
    info(rows, "mlp_threshold_terms", len(terms))
    enabled = sum(1 for item in terms.values() if isinstance(item, dict) and item.get("enabled"))
    info(rows, "mlp_threshold_enabled", enabled)

    try:
        import torch

        payload = torch.load(phase1 / "work" / "models" / "mlp.pt", map_location="cpu", weights_only=False)
        extra = sorted(key for key in payload if key != "state_dict")
        info(rows, "mlp_extra_keys", ",".join(extra))
        state = payload["state_dict"]
        info(rows, "mlp_state_tensors", len(state))
        info(rows, "mlp_state_key_sample", ",".join(list(state)[:8]))
    except Exception as exc:
        log.exception("mlp.pt could not be read")
        rows.append({"metric": "mlp_pt_readable", "measured": type(exc).__name__, "reference": "ok", "status": "mismatch"})
    else:
        check_equal(rows, "mlp_pt_readable", "ok", "ok")

    manifest_files = [phase1 / rel for rel in REQUIRED_RELATIVE]
    manifest_files.extend(phase1 / "work" / "emb" / f"{name}.npy" for name in species)
    manifest_files.extend(phase1 / "work" / "emb" / f"{name}.ids.txt" for name in species)
    manifest_files.extend(phase1 / "work" / "preds" / f"{name}.parquet" for name in species)
    fingerprints = []
    for path in manifest_files:
        log.info("fingerprint %s", path.name)
        fingerprints.append(common.file_fingerprint(path))
    manifest = {
        "phase1_root": str(phase1),
        "n_files": len(fingerprints),
        "files": fingerprints,
        "notes": [
            "Phase 1 tree was opened read-only.",
            "Y_go.npz and Y_pfam.npz store protein_id as object arrays; np.load needs allow_pickle=True.",
            "Prediction list columns reload as ndarrays.",
            "called_mlp is GO-term list nonempty OR Pfam-term list nonempty at the Phase 1 val thresholds.",
            "603313 is the excl-gar consensus count. The incl-gar consensus count is reported separately.",
            "Sequence-hash overlap between train and test is reported and is not treated as a Phase 1 failure.",
        ],
    }
    failed = any(row["status"] == "mismatch" for row in rows)
    _finish(cfg, rows, manifest, log, failed)


def _finish(cfg: dict, rows: list[dict], manifest: dict, log, failed: bool) -> None:
    frame = pd.DataFrame(rows, columns=["metric", "measured", "reference", "status"])
    text = frame.to_csv(sep="\t", index=False)
    manifest_dir = cfg["paths"]["work"] / "manifests"
    common.atomic_write_text(manifest_dir / "phase1_qc.tsv", text)
    common.atomic_write_text(cfg["paths"]["results"] / "phase1_qc.tsv", text)
    if manifest:
        common.write_json(manifest_dir / "input_manifest.json", manifest)
    marker = manifest_dir / "11_inspect_phase1.done"
    if failed:
        if marker.exists():
            marker.unlink()
        n_bad = int((frame["status"] == "mismatch").sum())
        log.error("QC failed with %d mismatches", n_bad)
        sys.exit(1)
    common.atomic_write_text(marker, "ok\n")
    log.info("QC passed metrics=%d", len(frame))


if __name__ == "__main__":
    main()
