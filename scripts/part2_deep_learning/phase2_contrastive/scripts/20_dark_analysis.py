"""Step 20. Dark-proteome candidates, specificity, and family consistency.

A new call is an unverified prediction. It is not a confirmed rescue.
"""

from __future__ import annotations

import argparse
import json
import re
from collections import defaultdict

import numpy as np
import pandas as pd

import common
import dataio


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    parser.add_argument("--model", default="P2_semantic_CL")
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    log = common.get_logger("20_dark", cfg["paths"]["logs"] / "20_dark_analysis.log")
    proteins = dataio.load_proteins(cfg)
    preds = _predictions(cfg, args.model)
    merged = proteins.merge(preds, on=["protein_id", "species"], how="left", validate="one_to_one", suffixes=("", "_pred"))
    if merged["phase2_any_called"].isna().any():
        raise SystemExit("missing phase2 prediction")
    none = merged["set"].eq("none")
    dark = merged["in_dark7852"].astype(bool)
    log.info("none=%d strict_dark=%d overlap=%d", int(none.sum()), int(dark.sum()), int((none & dark).sum()))
    text = pd.read_csv(cfg["paths"]["work"] / "text" / "go_text.tsv", sep="\t")
    info = text.set_index("go_id")
    parents, depth = _ontology(cfg)
    ic = _information_content(cfg, parents, log)
    results = cfg["paths"]["results"]
    _coverage(cfg, merged, args.model, results, log)
    _transitions(merged, none, dark, args.model, results, log)
    _specificity(merged, info, depth, ic, args.model, results, log)
    _families(cfg, merged, info, args.model, results, log)
    _candidates(merged, dark, info, depth, ic, args.model, results)
    _manual(cfg, merged, dark, info, args.model, results, log)
    _external(cfg, results, log)
    log.info("dark analysis written")


def _predictions(cfg, model: str) -> pd.DataFrame:
    frames = [pd.read_parquet(path) for path in sorted((cfg["paths"]["work"] / "predictions" / model).glob("*.parquet"))]
    if len(frames) != 25:
        raise SystemExit(f"{model} has {len(frames)} prediction files")
    return pd.concat(frames, ignore_index=True)


def _coverage(cfg, merged, model, results, log) -> None:
    gar = merged["species"].eq("spotted_gar")
    scopes = {
        "excl_gar": ~gar,
        "incl_gar": pd.Series(True, index=merged.index),
        "none": merged["set"].eq("none"),
        "strict_dark": merged["in_dark7852"].astype(bool),
    }
    phase1 = dataio.phase1(cfg)
    base = pd.read_csv(phase1 / "results" / "coverage_table.tsv", sep="\t")
    rows = []
    for _, record in base.iterrows():
        rows.append({"row_id": record["row_id"], "description": record["description"], "model": "phase1_table", "n_pos_excl_gar": record["n_pos_excl_gar"], "n_den_excl_gar": record["n_den_excl_gar"], "frac_excl_gar": record["frac_excl_gar"], "n_pos_incl_gar": record["n_pos_incl_gar"], "n_den_incl_gar": record["n_den_incl_gar"], "frac_incl_gar": record["frac_incl_gar"]})
    p1_go = merged["phase1_go_terms_called"].map(lambda value: len(common.term_list(value)) > 0)
    p1_pfam = merged["phase1_pfam_terms_called"].map(lambda value: len(common.term_list(value)) > 0)
    p1_any = merged["phase1_any_called"].astype(bool)
    p2_go = merged["phase2_go_called"].astype(bool)
    p2_any = merged["phase2_any_called"].astype(bool)
    hybrid = p1_go | p2_go | p1_pfam
    classic = merged["set"].isin(["consensus", "partial"])
    definitions = {
        "p1_go": p1_go,
        "p1_pfam": p1_pfam,
        "p1_any": p1_any,
        f"{model}_go": p2_go,
        f"{model}_any": p2_any,
        "classic_union_p1": classic | p1_any,
        "classic_union_p2": classic | p2_any,
        "hybrid_exploratory": hybrid,
    }
    for name, called in definitions.items():
        row = {"row_id": name, "description": name, "model": model}
        for scope, mask in scopes.items():
            den = int(mask.sum())
            pos = int((called & mask).sum())
            row[f"n_pos_{scope}"] = pos
            row[f"n_den_{scope}"] = den
            row[f"frac_{scope}"] = pos / den if den else float("nan")
        rows.append(row)
    common.atomic_write_text(results / "coverage_table.tsv", pd.DataFrame(rows).to_csv(sep="\t", index=False))
    log.info("coverage rows=%d", len(rows))


def _transitions(merged, none, dark, model, results, log) -> None:
    rows = []
    for scope, mask in (("none", none), ("strict_dark", dark)):
        p1 = merged.loc[mask, "phase1_any_called"].astype(bool)
        p2 = merged.loc[mask, "phase2_any_called"].astype(bool)
        both = int((p1 & p2).sum())
        p1_only = int((p1 & ~p2).sum())
        p2_only = int((~p1 & p2).sum())
        neither = int((~p1 & ~p2).sum())
        log.info("%s both=%d p1_only=%d p2_only=%d neither=%d net=%d", scope, both, p1_only, p2_only, neither, p2_only - p1_only)
        for name, count in (("both_called", both), ("p1_only", p1_only), ("p2_only", p2_only), ("neither", neither)):
            rows.append({"model": model, "scope": scope, "category": name, "n": count, "n_scope": int(mask.sum()), "net_p2_minus_p1": p2_only - p1_only})
        for species, frame in merged.loc[mask].groupby("species"):
            a = frame["phase1_any_called"].astype(bool)
            b = frame["phase2_any_called"].astype(bool)
            rows.append({"model": model, "scope": scope, "category": "species", "species": species, "n": len(frame), "p1": int(a.sum()), "p2": int(b.sum())})
        if "dark_tier" in merged.columns:
            for tier, frame in merged.loc[mask].groupby("dark_tier"):
                a = frame["phase1_any_called"].astype(bool)
                b = frame["phase2_any_called"].astype(bool)
                rows.append({"model": model, "scope": scope, "category": "tier", "tier": tier, "n": len(frame), "p1": int(a.sum()), "p2": int(b.sum())})
    common.atomic_write_text(results / "dark_transition_counts.tsv", pd.DataFrame(rows).to_csv(sep="\t", index=False))


def _specificity(merged, info, depth, ic, model, results, log) -> None:
    rows = []
    called = merged["phase2_go_called"].astype(bool) | merged["phase1_go_terms_called"].map(lambda value: len(common.term_list(value)) > 0)
    both = merged["phase2_go_called"].astype(bool) & merged["phase1_go_terms_called"].map(lambda value: len(common.term_list(value)) > 0)
    for label, mask in (("all_go_called", called), ("intersection_both_go", both)):
        for source, column in (("P1", "phase1_go_terms_called"), ("P2", "go_terms_called")):
            counts = defaultdict(int)
            n_prot = 0
            for terms in merged.loc[mask, column]:
                items = common.term_list(terms)
                if not items:
                    continue
                n_prot += 1
                for term in items:
                    counts[term] += 1
            total_calls = sum(counts.values())
            broad = counts.get("GO:0003824", 0) + counts.get("GO:0060089", 0)
            rows.append({"model": model, "subset": label, "source": source, "record": "summary", "n_proteins": n_prot, "n_calls": total_calls, "broad_call_fraction": broad / total_calls if total_calls else float("nan")})
            for rank, (term, count) in enumerate(sorted(counts.items(), key=lambda item: (-item[1], item[0]))[:15], start=1):
                rows.append(
                    {
                        "model": model,
                        "subset": label,
                        "source": source,
                        "record": "top",
                        "rank": rank,
                        "go_id": term,
                        "name": info.loc[term, "name"] if term in info.index else "",
                        "namespace": info.loc[term, "namespace"] if term in info.index else "",
                        "n": count,
                        "depth": depth.get(term),
                        "ic": ic.get(term),
                    }
                )
    common.atomic_write_text(results / "dark_specificity.tsv", pd.DataFrame(rows).to_csv(sep="\t", index=False))
    log.info("specificity rows=%d", len(rows))


def _information_content(cfg, parents, log) -> dict[str, float]:
    y_go, ids, mask = dataio.load_labels(cfg)
    proteins = dataio.load_proteins(cfg)
    split = dataio.load_split(cfg)
    train = set(split.loc[split["split"].eq("train"), "protein_id"].astype(str))
    terms = dataio.load_terms(cfg)
    index = {term: col for col, term in enumerate(terms)}
    keep = np.array([protein_id in train and flag for protein_id, flag in zip(ids, mask)])
    ancestor = {}

    def walk(term: str) -> set[str]:
        cached = ancestor.get(term)
        if cached is not None:
            return cached
        found = {term}
        for parent in parents.get(term, []):
            found |= walk(parent)
        ancestor[term] = found
        return found

    counts = defaultdict(int)
    n = int(keep.sum())
    for row in np.flatnonzero(keep):
        closed = set()
        for col in np.flatnonzero(y_go[row]):
            closed |= walk(terms[col])
        for term in closed:
            counts[term] += 1
    epsilon = float(cfg.get("ic_smoothing_epsilon", 0.0))
    log.info("IC denominator train mask_go=%d smoothing_epsilon=%s relation=%s", n, epsilon, cfg.get("depth_relation"))
    out = {}
    for term in set(terms) | set(counts):
        p = (counts[term] + epsilon) / n if n else float("nan")
        out[term] = float(-np.log(p)) if p and p > 0 else float("nan")
    common.write_json(cfg["paths"]["work"] / "text" / "go_ic.json", {"n_train_mask_go": n, "epsilon": epsilon, "ic": out})
    return out


def _ontology(cfg) -> tuple[dict[str, list[str]], dict[str, int]]:
    edges = pd.read_csv(cfg["paths"]["work"] / "text" / "is_a.tsv", sep="\t")
    parents = defaultdict(list)
    for child, parent in zip(edges["child"], edges["parent"]):
        parents[child].append(parent)
    depth = {root: 0 for root in cfg["go_roots"]}
    changed = True
    while changed:
        changed = False
        for child, plist in parents.items():
            known = [depth[parent] for parent in plist if parent in depth]
            if not known:
                continue
            value = 1 + min(known)
            if child not in depth or value < depth[child]:
                depth[child] = value
                changed = True
    return parents, depth


def _families(cfg, merged, info, model, results, log) -> None:
    b2_path = dataio.phase1(cfg) / "data" / "dark_proteome" / "dark_families_B2.tsv"
    b2 = set(pd.read_csv(b2_path, sep="\t", dtype=str)["hog"])
    dark = merged.loc[merged["in_dark7852"].astype(bool) & merged["hog"].isin(b2)]
    families = []
    nonempty_stats = []
    family_rows = []
    for hog, frame in dark.groupby("hog"):
        sets = [set(common.term_list(terms)) for terms in frame["go_terms_called"]]
        if len(sets) < 2:
            continue
        families.append(sets)
        total, pairs, nonempty_pairs, covered = 0.0, 0, 0, 0
        for i in range(len(sets)):
            covered += int(bool(sets[i]))
            for j in range(i + 1, len(sets)):
                pairs += 1
                total += common.jaccard(sets[i], sets[j])
                if sets[i] or sets[j]:
                    nonempty_pairs += 1
        family_rows.append({"hog": hog, "n_prot": len(sets), "mean_jaccard": total / pairs, "nonempty_pairs": nonempty_pairs, "pairs": pairs, "called_fraction": covered / len(sets)})
        if nonempty_pairs:
            nonempty_stats.append(total / pairs)
    rng = np.random.default_rng(int(cfg["seed"]))
    summary = _null(families, rng, int(cfg["family_null_n"]))
    log.info("family jaccard observed=%.4f null=%.4f p=%.4g n=%d", summary["observed"], summary["null_mean"], summary["pvalue"], summary["n_families"])
    summary["nonempty_mean_jaccard"] = float(np.mean(nonempty_stats)) if nonempty_stats else float("nan")
    summary["mean_called_fraction"] = float(np.mean([row["called_fraction"] for row in family_rows])) if family_rows else float("nan")
    frame = pd.DataFrame([{"record": "summary", **summary}] + [{"record": "family", **row} for row in family_rows])
    common.atomic_write_text(results / "dark_family_consistency.tsv", frame.to_csv(sep="\t", index=False))
    reps = pd.read_csv(dataio.phase1(cfg) / "data" / "dark_proteome" / "dark_B2_representatives.tsv", sep="\t", dtype=str, keep_default_na=False)
    pattern = re.compile(cfg["named_product_regex"], re.IGNORECASE)
    reps["named"] = reps["product"].map(lambda value: _named(value, pattern))
    named = reps.loc[reps["named"]]
    pred = merged.drop_duplicates("protein_id").set_index("protein_id")
    rows = []
    for record in named.itertuples(index=False):
        if record.protein_id not in pred.index:
            continue
        row = pred.loc[record.protein_id]
        rows.append(
            {
                "protein_id": record.protein_id,
                "hog": getattr(record, "hog", row["hog"]),
                "product": record.product,
                "p1_top3": _top3(common.term_list(row["phase1_go_terms_called"]), info),
                "p2_top3": _top3(common.term_list(row["go_terms_called"]), info),
                "p2_scores": _score_text(row),
                "validation_status": "unverified_prediction",
            }
        )
    common.atomic_write_text(results / "named119_comparison.tsv", pd.DataFrame(rows).to_csv(sep="\t", index=False))
    log.info("named representatives written=%d", len(rows))


def _null(families, rng, n_perm: int) -> dict:
    def mean_pairwise(sets):
        total, pairs = 0.0, 0
        for i in range(len(sets)):
            for j in range(i + 1, len(sets)):
                total += common.jaccard(sets[i], sets[j])
                pairs += 1
        return total / pairs if pairs else float("nan")

    per = [mean_pairwise(sets) for sets in families if len(sets) >= 2]
    observed = float(np.mean(per)) if per else float("nan")
    pool = [(index, term_set) for index, sets in enumerate(families) for term_set in sets]
    by_family = defaultdict(list)
    for index, term_set in pool:
        by_family[index].append(term_set)
    family_ids = list(by_family)
    nulls = []
    for _ in range(n_perm):
        stats = []
        for family_index, sets in enumerate(families):
            n = len(sets)
            if n < 2:
                continue
            others = [item for item in family_ids if item != family_index]
            if len(others) < n:
                continue
            picked = rng.choice(others, size=n, replace=False)
            drawn = [by_family[int(item)][int(rng.integers(0, len(by_family[int(item)])))] for item in picked]
            stats.append(mean_pairwise(drawn))
        if stats:
            nulls.append(float(np.mean(stats)))
    arr = np.array(nulls, dtype=np.float64)
    pvalue = (1 + int(np.sum(arr >= observed))) / (len(arr) + 1) if len(arr) else float("nan")
    return {"observed": observed, "null_mean": float(arr.mean()) if len(arr) else float("nan"), "null_std": float(arr.std()) if len(arr) else float("nan"), "pvalue": float(pvalue), "n_families": len(per), "n_perm": int(len(arr))}


def _candidates(merged, dark, info, depth, ic, model, results) -> None:
    p1 = merged["phase1_any_called"].astype(bool)
    p2 = merged["phase2_go_called"].astype(bool)
    frame = merged.loc[dark & ~p1 & p2]
    rows = []
    for record in frame.itertuples(index=False):
        terms = common.term_list(record.go_terms_called)
        scores = record.go_scores_called
        if hasattr(scores, "tolist"):
            scores = scores.tolist()
        rows.append(
            {
                "protein_id": record.protein_id,
                "species": record.species,
                "hog": record.hog,
                "tier": record.dark_tier,
                "length": record.length,
                "phase1_set": record.set,
                "phase1_max_go": record.max_go_prob if hasattr(record, "max_go_prob") else "",
                "model": model,
                "p2_go_ids": ";".join(terms),
                "p2_go_names": ";".join(str(info.loc[term, "name"]) if term in info.index else "" for term in terms),
                "p2_namespaces": ";".join(str(info.loc[term, "namespace"]) if term in info.index else "" for term in terms),
                "p2_scores": ";".join(f"{float(value):.6f}" for value in scores),
                "depth": ";".join(str(depth.get(term, "")) for term in terms),
                "ic": ";".join(f"{ic.get(term, float('nan')):.4f}" if term in ic else "" for term in terms),
                "product": record.product,
                "validation_status": "unverified_prediction",
            }
        )
    common.atomic_write_text(results / "dark_new_candidates.tsv", pd.DataFrame(rows).to_csv(sep="\t", index=False))


def _manual(cfg, merged, dark, info, model, results, log) -> None:
    rng = np.random.default_rng(int(cfg["seed"]))
    frame = merged.loc[dark].copy()
    frame["category"] = np.where(frame["phase1_any_called"] & frame["phase2_any_called"], "both_called", np.where(frame["phase1_any_called"], "p1_only", np.where(frame["phase2_any_called"], "p2_only", "neither")))
    chosen = []
    for category, part in frame.groupby("category"):
        take = min(5, len(part))
        if take == 0:
            continue
        pick = rng.choice(part.index.to_numpy(), size=take, replace=False)
        chosen.extend(pick.tolist())
    chosen = chosen[:20]
    rows = []
    for index in chosen:
        record = merged.loc[index]
        rows.append(
            {
                "protein_id": record["protein_id"],
                "species": record["species"],
                "tier": record["dark_tier"],
                "category": record["category"] if "category" in record else "",
                "product": record["product"],
                "p2_terms": ";".join(common.term_list(record["go_terms_called"])),
                "validation_status": "unverified_prediction",
            }
        )
    # groupby category column was added on a copy. Recompute category for selected rows from merged.
    out = []
    for index in chosen:
        record = frame.loc[index]
        out.append({"protein_id": record["protein_id"], "species": record["species"], "tier": record["dark_tier"], "category": record["category"], "product": record["product"], "p2_terms": ";".join(common.term_list(record["go_terms_called"])), "p1_terms": ";".join(common.term_list(record["phase1_go_terms_called"])), "validation_status": "unverified_prediction", "model": model})
    common.atomic_write_text(results / "manual_review_candidates.tsv", pd.DataFrame(out).to_csv(sep="\t", index=False))
    log.info("manual review rows=%d categories=%s", len(out), frame["category"].value_counts().to_dict())


def _external(cfg, results, log) -> None:
    root = dataio.phase1(cfg) / "data"
    hits = [str(path.relative_to(root)) for path in root.rglob("*") if path.is_file() and any(token in path.name.lower() for token in ("goa", "swissprot", "evidence", "uniprot"))]
    payload = {
        "offline_files": hits,
        "used_as_independent_evidence": False,
        "reason": "No frozen experimental GOA evidence table with EXP/IDA/IPI/IMP/IGI/IEP codes was found under Phase 1 data. DIAMOND/SwissProt hits that trained the teacher labels are not independent evidence. Dark calls stay unverified_prediction.",
    }
    common.write_json(results / "external_evidence_manifest.json", payload)
    log.info("external evidence files=%d", len(hits))


def _named(product: str, pattern: re.Pattern[str]) -> bool:
    text = "" if product is None else str(product).strip()
    if text == "" or text == "-" or text.lower() == "nan":
        return False
    return pattern.search(text) is None


def _top3(terms: list[str], info: pd.DataFrame) -> str:
    names = []
    for term in terms[:3]:
        name = info.loc[term, "name"] if term in info.index else term
        names.append(f"{term}|{name}")
    return ";".join(names)


def _score_text(row) -> str:
    scores = row["go_scores_called"]
    if hasattr(scores, "tolist"):
        scores = scores.tolist()
    return ";".join(f"{float(value):.6f}" for value in list(scores)[:3])


if __name__ == "__main__":
    main()
