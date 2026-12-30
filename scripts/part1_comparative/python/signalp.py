#!/usr/bin/env python3
"""
SignalP 6.0 sonuclarini mevcut protein_meta_table.tsv.gz'e ekler.

Kullanim:
    python add_signalp_to_meta.py \
        --meta   $RESULTS/tables/protein_meta/protein_meta_table.tsv.gz \
        --signalp-dir $RESULTS/annotations/signalp \
        --out    $RESULTS/tables/protein_meta/protein_meta_table_v2.tsv.gz
"""

from __future__ import annotations

import argparse
import os
import re
from pathlib import Path

import pandas as pd


def parse_signalp_dir(signalp_dir: Path) -> pd.DataFrame:
    """Her species altindaki prediction_results.txt dosyalarini okur."""
    rows = []
    for species_dir in sorted(signalp_dir.iterdir()):
        if not species_dir.is_dir():
            continue
        pred_file = species_dir / "prediction_results.txt"
        if not pred_file.exists():
            continue
        species = species_dir.name
        for line in pred_file.read_text().splitlines():
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 4:
                continue
            full_id = parts[0]
            protein_id = full_id.split()[0]
            prediction = parts[1].strip()
            other_prob = _float(parts[2])
            sp_prob = _float(parts[3])
            cs_raw = parts[4].strip() if len(parts) > 4 else ""
            cs_pos, cs_prob = _parse_cs(cs_raw)
            rows.append({
                "species": species,
                "protein_id": protein_id,
                "signalp_prediction": prediction,
                "signalp_sp_prob": sp_prob,
                "signalp_other_prob": other_prob,
                "signalp_cs_pos": cs_pos,
                "signalp_cs_prob": cs_prob,
                "has_signal_peptide": prediction == "SP",
            })
    df = pd.DataFrame(rows)
    print(f"[signalp] {len(df)} protein, {df['species'].nunique()} species", flush=True)
    return df


def _float(s: str) -> float:
    try:
        return float(s.strip())
    except (ValueError, AttributeError):
        return float("nan")


def _parse_cs(s: str):
    """'CS pos: 20-21. Pr: 0.9704' -> ('20-21', 0.9704)"""
    if not s:
        return ("", float("nan"))
    pos_match = re.search(r"CS pos:\s*([\d\-]+)", s)
    pr_match = re.search(r"Pr:\s*([\d\.]+)", s)
    pos = pos_match.group(1) if pos_match else ""
    prob = float(pr_match.group(1)) if pr_match else float("nan")
    return (pos, prob)


def main() -> None:
    parser = argparse.ArgumentParser()
    results_default = Path(os.environ.get("RESULTS", "results"))
    parser.add_argument("--meta", type=Path,
                        default=results_default / "tables/protein_meta/protein_meta_table.tsv.gz")
    parser.add_argument("--signalp-dir", type=Path,
                        default=results_default / "annotations/signalp")
    parser.add_argument("--out", type=Path,
                        default=results_default / "tables/protein_meta/protein_meta_table_v2.tsv.gz")
    args = parser.parse_args()

    print(f"[meta] okuyorum: {args.meta}", flush=True)
    meta = pd.read_csv(args.meta, sep="\t", low_memory=False)
    print(f"[meta] {len(meta)} satir, {meta['species'].nunique()} species", flush=True)

    signalp = parse_signalp_dir(args.signalp_dir)

    merged = meta.merge(signalp, on=["species", "protein_id"], how="left")
    merged["has_signal_peptide"] = merged["has_signal_peptide"].fillna(False)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    merged.to_csv(args.out, sep="\t", index=False, compression="gzip")
    print(f"[meta] yazildi: {args.out}", flush=True)
    print(f"[meta] SP pozitif: {merged['has_signal_peptide'].sum()}", flush=True)


if __name__ == "__main__":
    main()

