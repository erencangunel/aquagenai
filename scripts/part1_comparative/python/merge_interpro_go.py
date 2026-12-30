#!/usr/bin/env python3
"""
InterProScan TSV + interpro2go/pfam2go → GO term'leri protein_meta_table'a ekle.

InterProScan --goterms flag'i calismamis olsa bile bu script
interpro2go ve pfam2go mapping dosyalarindan GO terimi atar.

Input:
    $RESULTS/annotations/interpro/{species}/chunk_*.faa.tsv  (veya merged .tsv)
    $DATABASES/pfam2go/interpro2go
    $DATABASES/pfam2go/pfam2go
    $RESULTS/tables/protein_meta/protein_meta_table_v4.tsv.gz

Output:
    $RESULTS/tables/protein_meta/protein_meta_table_v5.tsv.gz
    Yeni kolonlar: go_interpro, go_combined (eggnog + interpro union)
"""

from __future__ import annotations
import os
import re
import glob
from pathlib import Path
from collections import defaultdict
import pandas as pd


GO_RE = re.compile(r"GO:\d+")


def load_mapping(path: Path) -> dict[str, set[str]]:
    """interpro2go veya pfam2go formatini oku: ACC -> {GO:xxxxxxx, ...}"""
    mapping: dict[str, set[str]] = defaultdict(set)
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("!"):
                continue
            gos = GO_RE.findall(line)
            if not gos:
                continue
            # "InterPro:IPR000001 ..." veya "Pfam:PF00001 ..."
            parts = line.split()
            if not parts:
                continue
            raw_acc = parts[0]          # InterPro:IPR000001 veya Pfam:PF00001
            acc = raw_acc.split(":")[-1]  # IPR000001 veya PF00001
            mapping[acc].update(gos)
    return dict(mapping)


def read_ipr_chunk(path: Path) -> pd.DataFrame:
    """InterProScan TSV chunk'ini oku, protein_id + IPR + Pfam accessions cikar."""
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 5:
                continue
            protein_id = cols[0]
            analysis   = cols[3]
            sig_acc    = cols[4]   # Pfam/SMART/... accession
            ipr_acc    = cols[11] if len(cols) > 11 else "-"
            rows.append((protein_id, analysis, sig_acc, ipr_acc))
    if not rows:
        return pd.DataFrame(columns=["protein_id", "analysis", "sig_acc", "ipr_acc"])
    return pd.DataFrame(rows, columns=["protein_id", "analysis", "sig_acc", "ipr_acc"])


def get_go_for_protein(df: pd.DataFrame,
                       ipr_map: dict[str, set[str]],
                       pfam_map: dict[str, set[str]]) -> dict[str, set[str]]:
    """Her protein icin GO term seti olustur."""
    result: dict[str, set[str]] = defaultdict(set)

    for _, row in df.iterrows():
        pid = row["protein_id"]
        # IPR accession → GO
        ipr = row["ipr_acc"]
        if ipr and ipr != "-":
            result[pid].update(ipr_map.get(ipr, set()))
        # Pfam/SMART/... sig_acc → GO
        sig = row["sig_acc"]
        if sig and sig != "-":
            result[pid].update(pfam_map.get(sig, set()))

    return dict(result)


def main() -> None:
    results  = Path(os.environ.get("RESULTS", "results"))
    databases = Path(os.environ.get("DATABASES", "${AQUAGENAI_DATA_ROOT}/databases"))

    meta_in  = results / "tables/protein_meta/protein_meta_table_v4.tsv.gz"
    ipr_dir  = results / "annotations/interpro"
    out_path = results / "tables/protein_meta/protein_meta_table_v5.tsv.gz"

    ipr2go_file  = databases / "pfam2go/interpro2go"
    pfam2go_file = databases / "pfam2go/pfam2go"

    # Mapping dosyalarini yukle
    print(f"[iprgo] interpro2go yukleniyor: {ipr2go_file}", flush=True)
    ipr_map = load_mapping(ipr2go_file)
    print(f"[iprgo] {len(ipr_map):,} IPR accession", flush=True)

    print(f"[iprgo] pfam2go yukleniyor: {pfam2go_file}", flush=True)
    pfam_map = load_mapping(pfam2go_file)
    print(f"[iprgo] {len(pfam_map):,} Pfam accession", flush=True)

    # Meta table
    print(f"[iprgo] meta yukleniyor: {meta_in}", flush=True)
    meta = pd.read_csv(meta_in, sep="\t", low_memory=False)
    print(f"[iprgo] {len(meta):,} protein, {meta['species'].nunique()} species", flush=True)

    meta["_pid_strip"] = meta["protein_id"].str.replace(r"\.\d+$", "", regex=True)

    all_rows = []
    for sp in sorted(meta["species"].unique()):
        # Once merged .tsv dene, yoksa chunk'lari birlestir
        merged_tsv = ipr_dir / f"{sp}.tsv"
        chunks = sorted(glob.glob(str(ipr_dir / sp / "chunk_*.faa.tsv")))

        if merged_tsv.exists():
            df = read_ipr_chunk(merged_tsv)
        elif chunks:
            dfs = [read_ipr_chunk(Path(c)) for c in chunks]
            df = pd.concat(dfs, ignore_index=True)
        else:
            print(f"[iprgo] {sp}: TSV bulunamadi, atlandi", flush=True)
            continue

        if df.empty:
            print(f"[iprgo] {sp}: bos, atlandi", flush=True)
            continue

        go_dict = get_go_for_protein(df, ipr_map, pfam_map)

        n_with_go = sum(1 for v in go_dict.values() if v)
        n_unique  = df["protein_id"].nunique()
        pct = 100 * n_with_go / n_unique if n_unique else 0
        print(f"[iprgo] {sp:30s}  {n_unique:>6} protein  GO={n_with_go:>6} (%{pct:.0f})", flush=True)

        for pid, gos in go_dict.items():
            pid_strip = pid.split(".")[0]
            all_rows.append({
                "species": sp,
                "_pid_strip": pid_strip,
                "go_interpro": "|".join(sorted(gos)) if gos else None,
            })

    if not all_rows:
        print("[iprgo] ERR: hic interpro GO yuklenemedi.")
        return

    go_df = pd.DataFrame(all_rows)
    go_df = go_df.drop_duplicates(["species", "_pid_strip"])
    print(f"\n[iprgo] toplam protein (interpro): {len(go_df):,}", flush=True)

    merged = meta.merge(go_df, on=["species", "_pid_strip"], how="left")

    # go_combined: eggnog + interpro union
    def combine_go(row):
        parts = []
        if pd.notna(row.get("go_eggnog")) and row["go_eggnog"]:
            parts.extend(str(row["go_eggnog"]).split(","))
        if pd.notna(row.get("go_interpro")) and row["go_interpro"]:
            parts.extend(str(row["go_interpro"]).split("|"))
        unique = sorted(set(p.strip() for p in parts if p.strip().startswith("GO:")))
        return "|".join(unique) if unique else None

    print("[iprgo] go_combined hesaplaniyor...", flush=True)
    merged["go_combined"] = merged.apply(combine_go, axis=1)
    merged = merged.drop(columns=["_pid_strip"])

    n_ipr  = merged["go_interpro"].notna().sum()
    n_comb = merged["go_combined"].notna().sum()
    n_tot  = len(merged)
    print(f"[iprgo] go_interpro coverage : {n_ipr:,}/{n_tot:,} = %{100*n_ipr/n_tot:.1f}", flush=True)
    print(f"[iprgo] go_combined coverage : {n_comb:,}/{n_tot:,} = %{100*n_comb/n_tot:.1f}", flush=True)

    merged.to_csv(out_path, sep="\t", index=False, compression="gzip")
    print(f"[iprgo] yazildi: {out_path}", flush=True)

    print("\n[iprgo] === PER-SPECIES OZET (go_combined) ===")
    for sp, grp in merged.groupby("species"):
        n  = len(grp)
        ng = grp["go_combined"].notna().sum()
        print(f"  {sp:30s}  %{100*ng/n:5.1f}  ({ng:>6}/{n})")


if __name__ == "__main__":
    main()
