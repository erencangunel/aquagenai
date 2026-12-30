#!/usr/bin/env python3
"""
DIAMOND blastp vs SwissProt → best-hit GO transfer.

Strateji:
    1. Her protein icin BEST HIT (en yuksek bitscore) sec
    2. Quality filter: pident >= 30, bitscore >= 50, alignment len >= 50
    3. SwissProt accession (Q709C8 vs.) → idmapping_selected.tab.gz column 7'den GO
    4. v5 meta'ya 'go_diamond' kolonu ekle, yeni 'go_combined' = uc kaynagin union'i
    5. v6 olarak kaydet

Input:
    $RESULTS/annotations/diamond/{species}.swissprot.tsv
    $DATABASES/idmapping/idmapping_selected.tab.gz
    $RESULTS/tables/protein_meta/protein_meta_table_v5.tsv.gz

Output:
    $RESULTS/tables/protein_meta/protein_meta_table_v6.tsv.gz
"""

from __future__ import annotations
import os
import re
import gzip
from pathlib import Path
import pandas as pd


GO_RE = re.compile(r"GO:\d+")

# Quality filter eşikleri (GO transfer guvenligi icin)
MIN_PIDENT  = 30.0
MIN_BITSCR  = 50.0
MIN_ALNLEN  = 50


def parse_sseqid(s: str) -> str:
    """sp|Q709C8|VP13C_HUMAN → Q709C8"""
    parts = s.split("|")
    return parts[1] if len(parts) >= 2 else s


def best_hits_per_species(diamond_dir: Path) -> pd.DataFrame:
    """Her tur, her query icin best hit'i topla (quality-filtered)."""
    frames = []
    cols = ["qseqid","sseqid","pident","length","mismatch","gapopen",
            "qstart","qend","sstart","send","evalue","bitscore","stitle"]

    files = sorted(diamond_dir.glob("*.swissprot.tsv"))
    for f in files:
        sp = f.name.replace(".swissprot.tsv", "")
        df = pd.read_csv(f, sep="\t", names=cols, header=None,
                         dtype={"pident": float, "length": int,
                                "evalue": float, "bitscore": float},
                         low_memory=False)
        n_raw = len(df)

        # Quality filter
        df = df[(df["pident"]   >= MIN_PIDENT) &
                (df["bitscore"] >= MIN_BITSCR) &
                (df["length"]   >= MIN_ALNLEN)]
        n_qual = len(df)

        # Best hit (en yuksek bitscore) per query
        df = df.sort_values(["qseqid", "bitscore"], ascending=[True, False])
        df = df.drop_duplicates("qseqid", keep="first")

        df["species"]   = sp
        df["uniprot_ac"] = df["sseqid"].apply(parse_sseqid)
        df["_pid_strip"] = df["qseqid"].str.replace(r"\.\d+$", "", regex=True)

        n_best = len(df)
        print(f"[diamond] {sp:30s}  raw={n_raw:>7}  qual={n_qual:>7}  best={n_best:>7}",
              flush=True)

        frames.append(df[["species","_pid_strip","qseqid","uniprot_ac",
                          "pident","evalue","bitscore","stitle"]])

    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def build_uniprot_go_map(idmap_path: Path, needed_accs: set[str]) -> dict[str, set[str]]:
    """idmapping_selected.tab.gz'ı stream et, sadece ihtiyaç duyulan acc'lara GO topla.

    Format (tab-separated, no header):
      1: UniProtKB-AC
      7: GO  ('GO:0001234; GO:0005678' formatinda)
    """
    print(f"[diamond] idmapping streaming: {idmap_path}", flush=True)
    print(f"[diamond] aranan acc sayisi: {len(needed_accs):,}", flush=True)

    found: dict[str, set[str]] = {}
    n_lines = 0
    n_match = 0
    with gzip.open(idmap_path, "rt") as f:
        for line in f:
            n_lines += 1
            if n_lines % 10_000_000 == 0:
                print(f"[diamond]   {n_lines:>12,} satir tarandi, "
                      f"{n_match:,} match", flush=True)

            cols = line.split("\t", 7)  # 7 sutuna kadar acmak yeterli
            if len(cols) < 7:
                continue
            acc = cols[0]
            if acc not in needed_accs:
                continue
            gos = GO_RE.findall(cols[6])
            if gos:
                found[acc] = set(gos)
                n_match += 1

            # Erken cikis: hepsini bulduysak
            if n_match >= len(needed_accs):
                print(f"[diamond] tum acc'lar bulundu (line {n_lines:,})", flush=True)
                break

    print(f"[diamond] toplam {n_lines:,} satir tarandi", flush=True)
    print(f"[diamond] {len(found):,} / {len(needed_accs):,} acc icin GO bulundu",
          flush=True)
    return found


def main() -> None:
    results   = Path(os.environ.get("RESULTS", "results"))
    databases = Path(os.environ.get("DATABASES",
                     "${AQUAGENAI_DATA_ROOT}/databases"))

    diamond_dir = results / "annotations/diamond"
    idmap_path  = databases / "idmapping/idmapping_selected.tab.gz"
    meta_in     = results / "tables/protein_meta/protein_meta_table_v5.tsv.gz"
    out_path    = results / "tables/protein_meta/protein_meta_table_v6.tsv.gz"

    # 1) Best hits topla
    print("[diamond] === BEST HIT TOPLAMA ===", flush=True)
    bh = best_hits_per_species(diamond_dir)
    if bh.empty:
        print("[diamond] ERR: hic best hit yok.")
        return
    print(f"\n[diamond] toplam best hit: {len(bh):,}", flush=True)

    # 2) UniProt acc → GO mapping kur
    needed = set(bh["uniprot_ac"].dropna().unique())
    acc2go = build_uniprot_go_map(idmap_path, needed)

    # 3) Best hit'lere GO ekle
    bh["go_diamond"] = bh["uniprot_ac"].map(
        lambda a: "|".join(sorted(acc2go.get(a, []))) if acc2go.get(a) else None
    )

    # SwissProt protein adı (stitle'dan kısaltılmış)
    bh["diamond_desc"] = bh["stitle"].str.split("OS=").str[0].str.strip()
    bh = bh.rename(columns={
        "uniprot_ac":  "diamond_swissprot",
        "pident":      "diamond_pident",
        "evalue":      "diamond_evalue",
        "bitscore":    "diamond_bitscore",
    })
    bh = bh[["species","_pid_strip","diamond_swissprot",
             "diamond_pident","diamond_evalue","diamond_bitscore",
             "diamond_desc","go_diamond"]]
    bh = bh.drop_duplicates(["species","_pid_strip"])

    n_with_go = bh["go_diamond"].notna().sum()
    print(f"\n[diamond] best hit ile GO atanan protein: {n_with_go:,} / {len(bh):,}",
          flush=True)

    # 4) Meta'ya merge
    print(f"\n[diamond] meta yukleniyor: {meta_in}", flush=True)
    meta = pd.read_csv(meta_in, sep="\t", low_memory=False)
    meta["_pid_strip"] = meta["protein_id"].str.replace(r"\.\d+$", "", regex=True)

    merged = meta.merge(bh, on=["species","_pid_strip"], how="left")

    # 5) Yeni go_combined: eggnog ∪ interpro ∪ diamond
    def combine_three(row):
        out: set[str] = set()
        for col, sep in [("go_eggnog", ","),
                         ("go_interpro", "|"),
                         ("go_diamond", "|")]:
            v = row.get(col)
            if pd.notna(v) and v:
                out.update(GO_RE.findall(str(v)))
        return "|".join(sorted(out)) if out else None

    print("[diamond] go_combined yeniden hesaplaniyor (3 kaynak)...", flush=True)
    # eski go_combined kolonu varsa sil
    if "go_combined" in merged.columns:
        merged = merged.drop(columns=["go_combined"])
    merged["go_combined"] = merged.apply(combine_three, axis=1)
    merged = merged.drop(columns=["_pid_strip"])

    # 6) Coverage stats
    n_tot  = len(merged)
    n_egg  = merged["go_eggnog"].notna().sum()
    n_ipr  = merged["go_interpro"].notna().sum()
    n_dmd  = merged["go_diamond"].notna().sum()
    n_cmb  = merged["go_combined"].notna().sum()

    print("\n[diamond] === GLOBAL COVERAGE ===")
    print(f"  go_eggnog    : {n_egg:>8,} / {n_tot:,} = %{100*n_egg/n_tot:.1f}")
    print(f"  go_interpro  : {n_ipr:>8,} / {n_tot:,} = %{100*n_ipr/n_tot:.1f}")
    print(f"  go_diamond   : {n_dmd:>8,} / {n_tot:,} = %{100*n_dmd/n_tot:.1f}")
    print(f"  go_combined  : {n_cmb:>8,} / {n_tot:,} = %{100*n_cmb/n_tot:.1f}")

    merged.to_csv(out_path, sep="\t", index=False, compression="gzip")
    print(f"\n[diamond] yazildi: {out_path}", flush=True)

    print("\n[diamond] === PER-SPECIES (go_combined / go_diamond) ===")
    for sp, grp in merged.groupby("species"):
        n  = len(grp)
        nc = grp["go_combined"].notna().sum()
        nd = grp["go_diamond"].notna().sum()
        print(f"  {sp:30s}  combined=%{100*nc/n:5.1f}  diamond=%{100*nd/n:5.1f}")


if __name__ == "__main__":
    main()
