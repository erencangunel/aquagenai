#!/usr/bin/env python3
"""FAZ 7.3 — Ohnolog/paralog korreksiyonu.

Input:  results/aggregation_tables/4c_pfam_level.tsv
        results/aggregation_tables/4a_species_level.tsv
        species_metadata.tsv
Output: results/faz7/correction_summary.tsv    (asama x esik convergence)
        results/faz7/expansion_corrected.tsv    (inflation-duzeltilmis per-Pfam)

Iki asama:
  1. Kapsam filtresi (reliable_pfams): n_species_present>=10 & non-WGD'de
     >=3 tur. 5c figurleriyle tutarlilik: filtreli 2x convergent ~596 olmali.
  2. WGD inflation normalizasyonu: expansion skoru genom inflation faktorune
     bolunur -> "genomun genelinden FAZLA buyumus mu" testi.

Test edilen mantik faz7_h1'de (tests/test_faz7_h1.py). Bu script I/O.
"""
from __future__ import annotations

import pandas as pd

from faz7_common import WORK_ROOT, define_groups, load_species_metadata
from faz7_h1 import (
    EXPANSION_SCORE_CS,
    EXPANSION_SCORE_RT,
    apply_inflation_correction,
    classify_expansion,
    genome_inflation_factors,
    observed_convergence,
    reliable_pfams,
)

AGG = WORK_ROOT / "results" / "aggregation_tables"
OUTDIR = WORK_ROOT / "results" / "faz7"

# 4c'nin _rt / _cs expansion skoru kolonlarinin karsiligi olan turler
RT_SPECIES = "rainbow_trout"
CS_SPECIES = "chinese_sucker"
THRESHOLDS = (1.5, 2.0, 3.0)
PRIMARY_THRESHOLD = 2.0


def main() -> None:
    pfam = pd.read_csv(AGG / "4c_pfam_level.tsv", sep="\t")
    species = pd.read_csv(AGG / "4a_species_level.tsv", sep="\t")
    groups = define_groups(load_species_metadata())
    print(f"[7.3] 4c: {len(pfam)} Pfam | non-WGD: {len(groups.non_wgd)} tur")

    # --- Asama 1: kapsam filtresi ---
    filtered = reliable_pfams(pfam)
    print(f"[7.3] kapsam filtresi: {len(pfam)} -> {len(filtered)} Pfam")

    # --- Asama 2: genom inflation duzeltmesi ---
    factors = genome_inflation_factors(
        species, wgd_species=groups.wgd, non_wgd_species=groups.non_wgd
    )
    inflation_rt, inflation_cs = factors[RT_SPECIES], factors[CS_SPECIES]
    print(
        f"[7.3] inflation faktorleri: RT({RT_SPECIES})={inflation_rt:.3f}  "
        f"CS({CS_SPECIES})={inflation_cs:.3f}"
    )
    corrected = apply_inflation_correction(filtered, inflation_rt, inflation_cs)

    # --- ozet: her asama x esik ---
    rows = []
    for stage, table in (
        ("coverage_filtered", filtered),
        ("inflation_corrected", corrected),
    ):
        for thr in THRESHOLDS:
            rows.append({"stage": stage, **vars(observed_convergence(table, thr))})
    summary = pd.DataFrame(rows)
    summary["score_correlation"] = summary["score_correlation"].round(4)

    # --- per-Pfam artefakt: birincil esikte inflation-duzeltilmis ---
    calls = classify_expansion(corrected, PRIMARY_THRESHOLD)
    out = corrected[["pfam_id", EXPANSION_SCORE_RT, EXPANSION_SCORE_CS]].rename(
        columns={
            EXPANSION_SCORE_RT: "corrected_score_rt",
            EXPANSION_SCORE_CS: "corrected_score_cs",
        }
    )
    out["expanded_rt"] = out["pfam_id"].isin(calls.expanded_rt)
    out["expanded_cs"] = out["pfam_id"].isin(calls.expanded_cs)
    out["convergent"] = out["pfam_id"].isin(calls.convergent)

    OUTDIR.mkdir(parents=True, exist_ok=True)
    summary.to_csv(OUTDIR / "correction_summary.tsv", sep="\t", index=False)
    out.to_csv(OUTDIR / "expansion_corrected.tsv", sep="\t", index=False)

    print(f"[7.3] ozet -> {OUTDIR / 'correction_summary.tsv'}")
    print(summary.to_string(index=False))
    print(
        "[7.3] capraz kontrol: coverage_filtered @ 2.0x convergent'i "
        "5c-04 figurunun 'n=596'si ile karsilastir"
    )
    print(f"[7.3] per-Pfam -> {OUTDIR / 'expansion_corrected.tsv'}")


if __name__ == "__main__":
    main()
