#!/usr/bin/env python3
"""FAZ 7.4 — Convergence permutasyon testi (H1'in gercek istatistiksel testi).

Input:  results/aggregation_tables/4c_pfam_level.tsv
        results/aggregation_tables/4a_species_level.tsv
        species_metadata.tsv
Output: results/faz7/permutation_results.tsv

Soru: RT+CS'in paylastigi inflation-duzeltilmis convergent Pfam sayisi,
rastgele iki non-WGD turun paylasacagindan fazla mi?

Null: non-WGD turlerden rastgele 2 tur 'sahte WGD cifti' secilir, ayni
inflation-duzeltilmis pipeline uygulanir. 1.5x ve 2x esiklerinde 10.000
permutasyon. p = null'un gozlenen degere ulasma/asma orani.

Capraz kontrol: gozlenen deger 7.3'un inflation_corrected sayilariyla
ayni olmali (1.5x -> 132, 2.0x -> 16).

Test edilen mantik faz7_h1'de (tests/test_faz7_h1.py). Bu script I/O.
"""
from __future__ import annotations

import pandas as pd

from faz7_common import WORK_ROOT, define_groups, load_species_metadata
from faz7_h1 import convergence_permutation_test, reliable_pfams

AGG = WORK_ROOT / "results" / "aggregation_tables"
OUTDIR = WORK_ROOT / "results" / "faz7"

WGD_PAIR = ("rainbow_trout", "chinese_sucker")
THRESHOLDS = (1.5, 2.0)
N_PERMUTATIONS = 10_000


def main() -> None:
    pfam = pd.read_csv(AGG / "4c_pfam_level.tsv", sep="\t")
    species = pd.read_csv(AGG / "4a_species_level.tsv", sep="\t")
    groups = define_groups(load_species_metadata())

    filtered = reliable_pfams(pfam)
    gene_counts = species.set_index("species")["n_genes"]
    print(
        f"[7.4] filtreli Pfam: {len(filtered)} | "
        f"{N_PERMUTATIONS} permutasyon x {len(THRESHOLDS)} esik "
        f"(birkac dakika surebilir)"
    )

    rows = []
    for threshold in THRESHOLDS:
        result = convergence_permutation_test(
            filtered,
            gene_counts,
            wgd_pair=WGD_PAIR,
            non_wgd_species=groups.non_wgd,
            threshold=threshold,
            n_permutations=N_PERMUTATIONS,
        )
        rows.append(vars(result))
        print(
            f"[7.4] esik {threshold}x: gozlenen={result.observed}  "
            f"null_ort={result.null_mean:.2f}  p={result.p_value:.4f}"
        )

    summary = pd.DataFrame(rows)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    summary.to_csv(OUTDIR / "permutation_results.tsv", sep="\t", index=False)
    print(f"[7.4] sonuclar -> {OUTDIR / 'permutation_results.tsv'}")


if __name__ == "__main__":
    main()
