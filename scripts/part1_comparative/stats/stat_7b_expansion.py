#!/usr/bin/env python3
"""FAZ 7.2 — H1 expansion siniflandirmasi ve gozlenen convergence istatistikleri.

Input:  results/aggregation_tables/4c_pfam_level.tsv
Output: results/faz7/expansion_summary.tsv   (esik x gozlenen istatistik)
        results/faz7/pfam_expansion.tsv      (per-Pfam skor + 2x expanded bayraklar)

H1: iki bagimsiz WGD'de (RT, CS) paralel Pfam retention. Bu script yalnizca
GOZLENEN sayilari uretir; bunlarin sansliligini permutation testi (7.4) olcer.
Esik duyarliligi: 1.5x / 2x (birincil) / 3x.

Test edilen mantik faz7_h1'de, testleri tests/test_faz7_h1.py'de.
Bu script I/O sarmalayicisi.
"""
from __future__ import annotations

import pandas as pd

from faz7_common import WORK_ROOT
from faz7_h1 import (
    EXPANSION_SCORE_CS,
    EXPANSION_SCORE_RT,
    classify_expansion,
    observed_convergence,
)

PFAM_TABLE = WORK_ROOT / "results" / "aggregation_tables" / "4c_pfam_level.tsv"
OUTDIR = WORK_ROOT / "results" / "faz7"

THRESHOLDS = (1.5, 2.0, 3.0)
PRIMARY_THRESHOLD = 2.0


def main() -> None:
    pfam = pd.read_csv(PFAM_TABLE, sep="\t")
    print(f"[7.2] 4c yuklendi: {len(pfam)} Pfam")

    # esik duyarlilik ozeti
    summary = pd.DataFrame(
        [vars(observed_convergence(pfam, thr)) for thr in THRESHOLDS]
    )
    summary["score_correlation"] = summary["score_correlation"].round(4)

    # birincil esikte per-Pfam tablo
    calls = classify_expansion(pfam, PRIMARY_THRESHOLD)
    per_pfam = pfam[["pfam_id", EXPANSION_SCORE_RT, EXPANSION_SCORE_CS]].copy()
    per_pfam["expanded_rt"] = per_pfam["pfam_id"].isin(calls.expanded_rt)
    per_pfam["expanded_cs"] = per_pfam["pfam_id"].isin(calls.expanded_cs)
    per_pfam["convergent"] = per_pfam["pfam_id"].isin(calls.convergent)

    OUTDIR.mkdir(parents=True, exist_ok=True)
    summary.to_csv(OUTDIR / "expansion_summary.tsv", sep="\t", index=False)
    per_pfam.to_csv(OUTDIR / "pfam_expansion.tsv", sep="\t", index=False)

    print(f"[7.2] ozet -> {OUTDIR / 'expansion_summary.tsv'}")
    print(summary.to_string(index=False))
    n_conv_2x = int(summary.loc[summary["threshold"] == PRIMARY_THRESHOLD,
                                "n_convergent"].iloc[0])
    print(f"[7.2] per-Pfam tablo -> {OUTDIR / 'pfam_expansion.tsv'}")
    print(f"[7.2] capraz kontrol: 2x convergent = {n_conv_2x}  "
          f"(5c-04 figuru 'n=596' diyordu)")


if __name__ == "__main__":
    main()
