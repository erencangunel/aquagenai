"""Step 12. Build frozen GO text for the fixed 117-term vocabulary."""

from __future__ import annotations

import argparse
import sys

import pandas as pd

import common
import dataio
import obo


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    cfg = common.load_config(args.config)
    log = common.get_logger("12_build_go_text", cfg["paths"]["logs"] / "12_build_go_text.log")
    terms = dataio.load_terms(cfg)
    obo_path = dataio.phase1(cfg) / "data" / "go" / "go-basic.obo"
    graph = obo.parse_obo(obo_path)
    alt_to_primary: dict[str, str] = {}
    for term_id, record in graph.items():
        for alt in record["alt_id"]:
            alt_to_primary.setdefault(alt, term_id)
    rows = []
    parents = []
    for index, term_id in enumerate(terms):
        if term_id in alt_to_primary:
            log.error("%s is an alt_id of %s; refusing to rewrite the fixed vocabulary", term_id, alt_to_primary[term_id])
            sys.exit(1)
        record = graph.get(term_id)
        if record is None:
            log.error("GO term missing from go-basic.obo: %s", term_id)
            sys.exit(1)
        if record["obsolete"]:
            log.error("GO term is obsolete: %s replaced_by=%s", term_id, ",".join(record["replaced_by"]))
            sys.exit(1)
        if record["namespace"] not in {"molecular_function", "biological_process", "cellular_component"}:
            log.error("unexpected namespace %s for %s", record["namespace"], term_id)
            sys.exit(1)
        text, missing = obo.function_text(record["namespace"], record["name"], record["def"])
        if "GO:" in text:
            log.error("GO id leaked into text for %s", term_id)
            sys.exit(1)
        rows.append(
            {
                "term_idx": index,
                "go_id": term_id,
                "name": record["name"],
                "namespace": record["namespace"],
                "definition": record["def"],
                "definition_missing": missing,
                "final_text": text,
            }
        )
        for parent in record["is_a"]:
            parents.append({"child": term_id, "parent": parent, "relation": "is_a"})
    frame = pd.DataFrame(rows)
    text_dir = cfg["paths"]["work"] / "text"
    text_dir.mkdir(parents=True, exist_ok=True)
    common.atomic_write_text(text_dir / "go_text.tsv", frame.to_csv(sep="\t", index=False))
    # Full is_a edges, including terms outside the 117, for depth and IC only.
    all_edges = []
    for term_id, record in graph.items():
        if record["obsolete"]:
            continue
        for parent in record["is_a"]:
            all_edges.append({"child": term_id, "parent": parent, "relation": "is_a"})
    common.atomic_write_text(text_dir / "is_a.tsv", pd.DataFrame(all_edges).to_csv(sep="\t", index=False))
    counts = frame["namespace"].value_counts().to_dict()
    log.info("terms=%d missing_definition=%d namespaces=%s", len(frame), int(frame["definition_missing"].sum()), counts)
    log.info("obo_sha256=%s", common.sha256_file(obo_path))
    log.info("relation used later for depth=%s", cfg.get("depth_relation", "is_a"))
    common.atomic_write_text(text_dir / "12_build_go_text.done", "ok\n")


if __name__ == "__main__":
    main()
