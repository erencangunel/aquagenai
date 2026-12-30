#!/usr/bin/env python3
"""FAZ 7.4b — Filogeni-eslesmeli convergence permutasyon testi.

7.4'un null'u filogenetik olarak yakin tur ciftlerini de iceriyordu
(akrabalik convergence'i sisirir, test muhafazakar olur). Bu script
null'u RT-CS kadar UZAK non-WGD ciftlerle sinirlar — daha adil bir test.

Input:  results/aggregation_tables/4c_pfam_level.tsv
        results/aggregation_tables/4a_species_level.tsv
        results/SpeciesTree_rooted.txt
        species_metadata.tsv
Output: results/faz7/permutation_phylo_matched.tsv

Test edilen mantik faz7_common + faz7_h1'de. Bu script I/O sarmalayicisi.
"""
from __future__ import annotations

from itertools import combinations

import pandas as pd

from faz7_common import (
    WORK_ROOT,
    define_groups,
    load_species_metadata,
    load_species_tree,
    patristic_distance,
)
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
    tree = load_species_tree()

    filtered = reliable_pfams(pfam)
    gene_counts = species.set_index("species")["n_genes"]

    # RT-CS patristik mesafesi -> bu kadar uzak non-WGD ciftleri null havuzu
    d_rtcs = patristic_distance(tree, WGD_PAIR[0], WGD_PAIR[1])
    all_pairs = list(combinations(groups.non_wgd, 2))
    candidate_pairs = [
        (a, b) for a, b in all_pairs
        if patristic_distance(tree, a, b) >= d_rtcs
    ]
    print(f"[7.4b] RT-CS patristik mesafe = {d_rtcs:.4f}")
    print(
        f"[7.4b] bu mesafeye >= olan non-WGD cift: "
        f"{len(candidate_pairs)} / {len(all_pairs)}"
    )
    if len(candidate_pairs) < 10:
        print("[7.4b] UYARI: cok az aday cift — esik gevsetilmeli, durduruluyor")
        return

    rows = []
    for threshold in THRESHOLDS:
        result = convergence_permutation_test(
            filtered,
            gene_counts,
            wgd_pair=WGD_PAIR,
            non_wgd_species=groups.non_wgd,
            threshold=threshold,
            n_permutations=N_PERMUTATIONS,
            candidate_pairs=candidate_pairs,
        )
        rows.append(vars(result))
        print(
            f"[7.4b] esik {threshold}x: gozlenen={result.observed}  "
            f"null_ort={result.null_mean:.2f}  p={result.p_value:.4f}"
        )

    summary = pd.DataFrame(rows)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    summary.to_csv(
        OUTDIR / "permutation_phylo_matched.tsv", sep="\t", index=False
    )
    print(f"[7.4b] sonuclar -> {OUTDIR / 'permutation_phylo_matched.tsv'}")


if __name__ == "__main__":
    main()
