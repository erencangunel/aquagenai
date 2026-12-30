#!/usr/bin/env python3
"""
WGD flag'lerini OrthoFinder Statistics_PerSpecies.tsv'den dogrula.

Mantik:
    WGD gecirmis tur OG'lerinin buyuk kismini 2-kopya halinde tutar.
    Normal teleost: '1 in OG = ~80%, '2 in OG = ~10%
    WGD tur:        '1 in OG = ~30-40%, '2 in OG = ~45-55%, '4 in OG yuksek

Cikti:
    Her tur icin per-OG copy count dagilimi (%) + WGD score.
    Score = (% 2-copy + 2 * % 4-copy) / % 1-copy
    Yuksek score → WGD imzasi guclu
"""

from __future__ import annotations
import os
from pathlib import Path
import pandas as pd


def main() -> None:
    results = Path(os.environ.get("RESULTS", "results"))

    # Statistics_PerSpecies.tsv'yi bul
    stats_glob = list(results.glob("orthofinder/run/output/Results_*/Comparative_Genomics_Statistics/Statistics_PerSpecies.tsv"))
    if not stats_glob:
        print("ERR: Statistics_PerSpecies.tsv bulunamadi")
        return
    stats_path = stats_glob[0]
    print(f"[wgd] yukleniyor: {stats_path}\n", flush=True)

    # OrthoFinder bu dosyada satirlari etiketler:
    #   '0, '1, '2, '3, ... → kac gen var her OG'de
    # NOT: ayni etiketler 4 farkli section'da tekrarliyor (count, pct, hist count, hist pct).
    # Sadece ilkini (count section) al.
    df = pd.read_csv(stats_path, sep="\t", index_col=0)
    df = df[~df.index.duplicated(keep="first")]
    species = df.columns.tolist()

    # Sadece copy-number distribution satirlarini al
    copy_rows = [r for r in df.index if r.startswith("'") and r[1:].isdigit()]

    distrib = df.loc[copy_rows].apply(pd.to_numeric, errors="coerce")
    distrib.index = [int(r[1:]) for r in copy_rows]
    distrib = distrib.sort_index()

    # Toplama nispetli yuzde (her sutunu ayri normalize et)
    pct = distrib.div(distrib.sum(axis=0), axis=1) * 100

    # WGD score: (%2 + 2*%4) / max(%1, 1)
    pct1 = pct.loc[1] if 1 in pct.index else pd.Series(0, index=pct.columns)
    pct2 = pct.loc[2] if 2 in pct.index else pd.Series(0, index=pct.columns)
    pct4 = pct.loc[4] if 4 in pct.index else pd.Series(0, index=pct.columns)
    wgd_score = (pct2 + 2 * pct4) / pct1.clip(lower=0.1)

    # Yazdirma
    print(f"{'species':32s}  {'%1cp':>6s}  {'%2cp':>6s}  {'%3cp':>6s}  {'%4cp':>6s}  {'WGD_score':>10s}  flag")
    print("-" * 92)

    rows_out = []
    for sp in sorted(species):
        p1 = pct1.get(sp, 0)
        p2 = pct2.get(sp, 0)
        p3 = pct.loc[3, sp] if 3 in pct.index else 0
        p4 = pct4.get(sp, 0)
        score = wgd_score.get(sp, 0)

        # Heuristic flag
        if score > 0.50:
            flag = "*** WGD IMZASI ***"
        elif score > 0.25:
            flag = "** süpheli **"
        else:
            flag = ""

        rows_out.append({
            "species": sp,
            "pct_1copy": round(p1, 1),
            "pct_2copy": round(p2, 1),
            "pct_3copy": round(p3, 1),
            "pct_4copy": round(p4, 1),
            "wgd_score": round(score, 3),
            "wgd_signal": flag,
        })
        print(f"{sp:32s}  {p1:6.1f}  {p2:6.1f}  {p3:6.1f}  {p4:6.1f}  "
              f"{score:>10.3f}  {flag}")

    print("\n--- INTERPRETATION ---")
    print("Normal teleost: %1 ~70-80, %2 ~10, score ~0.15-0.20")
    print("WGD turu:       %1 ~30-40, %2 ~45-55, %4 ~3-7, score >0.5")
    print("")
    print("Eger rainbow_trout ve chinese_sucker score'u >0.5 ise:")
    print("  → has_4R_WGD/has_independent_WGD flag'leri DOGRU")
    print("Eger baska tur de yuksek score gosteriyorsa:")
    print("  → o tur de WGD gecirmis olabilir, metadata yanlis")

    out_path = results / "qc/wgd_verification.tsv"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows_out).to_csv(out_path, sep="\t", index=False)
    print(f"\nyazildi: {out_path}")


if __name__ == "__main__":
    main()
