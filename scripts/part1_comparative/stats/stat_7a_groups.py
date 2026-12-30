#!/usr/bin/env python3
"""FAZ 7.1 — Tur grup tanimi (WGD vs non-WGD vs outgroup).

Input:  species_metadata.tsv
Output: results/faz7/group_assignment.tsv

FAZ 6 karari: H1 (convergent WGD retention) + H2 (phylogenetic inertia).
WGD test grubu = rainbow_trout (Ss4R) + chinese_sucker (bagimsiz WGD).
Kontrol = 18 non-WGD teleost. spotted_gar outgroup ayri tutulur.

Grup mantigi faz7_common.group_assignment_table'da, testleri
tests/test_faz7_common.py'de. Bu script sadece I/O sarmalayicisi.
"""
from __future__ import annotations

from faz7_common import WORK_ROOT, group_assignment_table, load_species_metadata

OUTDIR = WORK_ROOT / "results" / "faz7"

# okunabilir referans icin grup tablosuna eklenecek metadata kolonlari
CONTEXT_COLS = ["lineage_clade", "habitat", "climate_zone", "trophic_guild"]


def main() -> None:
    meta = load_species_metadata()
    table = group_assignment_table(meta)
    enriched = table.merge(
        meta[["species", *CONTEXT_COLS]], on="species", how="left"
    )

    OUTDIR.mkdir(parents=True, exist_ok=True)
    out_path = OUTDIR / "group_assignment.tsv"
    enriched.to_csv(out_path, sep="\t", index=False)

    counts = table["group"].value_counts()
    print(f"[7.1] grup atamasi yazildi: {out_path}")
    print(
        f"[7.1] wgd={counts.get('wgd', 0)}  "
        f"non_wgd={counts.get('non_wgd', 0)}  "
        f"outgroup={counts.get('outgroup', 0)}  toplam={len(table)}"
    )


if __name__ == "__main__":
    main()
