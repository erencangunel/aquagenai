"""Per-tur: tum tool ciktilari -> tek parquet (protein x tool-field).

Cikis kolonlari:
  protein_id, species,
  hmmer_pfam_ids, hmmer_pfam_scores,
  ips_go_ids, ips_sig_ids,
  diamond_best_hit, diamond_bitscore, diamond_pident,
  eggnog_go_ids, eggnog_og_ids, eggnog_pfam_ids, eggnog_cogcat,
  pfam_go_transferred     (Pfam2GO mapping ile)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from collections import defaultdict

import pandas as pd


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--species",  required=True)
    p.add_argument("--hmmer",    required=True, type=Path)
    p.add_argument("--diamond",  required=True, type=Path)
    p.add_argument("--interpro", required=True, type=Path)
    p.add_argument("--eggnog",   required=True, type=Path)
    p.add_argument("--pfam2go",  required=True, type=Path)
    p.add_argument("--go-obo",   required=True, type=Path)
    p.add_argument("--output",   required=True, type=Path)
    return p.parse_args()


def parse_pfam2go(path: Path) -> dict[str, list[str]]:
    """Pfam2GO: 'Pfam:PF00001 7tm_1 > GO:... ; GO:0004930' formati."""
    mapping: dict[str, list[str]] = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("!"):
                continue
            if " > " not in line or "GO:" not in line:
                continue
            left, right = line.split(" > ", 1)
            pfam_id = left.split()[0].replace("Pfam:", "")
            gos = [t.strip() for t in right.split(";") if t.strip().startswith("GO:")]
            mapping[pfam_id].extend(g.split()[0] for g in gos)
    return {k: sorted(set(v)) for k, v in mapping.items()}


def load_hmmer(path: Path) -> pd.DataFrame:
    # HMMER --domtblout: whitespace-separated, 22+ kolon
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.split()
            # target_name  tlen  query_name  qlen  e-value  score ...
            rows.append({
                "pfam_name":  cols[0],
                "pfam_acc":   cols[1],
                "protein_id": cols[3],
                "evalue":     float(cols[6]),
                "score":      float(cols[7]),
            })
    return pd.DataFrame(rows)


def load_diamond(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", header=None,
                     names=["protein_id", "sseqid", "pident", "length", "mm", "gap",
                            "qstart", "qend", "sstart", "send", "evalue", "bitscore", "stitle"])
    df = df.sort_values("bitscore", ascending=False).drop_duplicates("protein_id")
    return df[["protein_id", "sseqid", "pident", "bitscore", "evalue"]]


def load_interpro(path: Path) -> pd.DataFrame:
    # IPS TSV: protein_id md5 len analysis signature_acc signature_desc
    #         start stop score status date ipr_acc ipr_desc [go]
    names = ["protein_id", "md5", "len", "analysis", "sig_acc", "sig_desc",
             "start", "stop", "score", "status", "date", "ipr_acc", "ipr_desc", "go"]
    df = pd.read_csv(path, sep="\t", header=None, names=names,
                     dtype=str, low_memory=False, on_bad_lines="skip")
    return df


def load_eggnog(path: Path) -> pd.DataFrame:
    # header line baslangici '#query' ile
    with open(path) as fh:
        header_line = None
        for line in fh:
            if line.startswith("#query"):
                header_line = line.lstrip("#").strip().split("\t")
                break
    if header_line is None:
        return pd.DataFrame()
    df = pd.read_csv(path, sep="\t", comment="#", names=header_line,
                     dtype=str, low_memory=False)
    df = df.rename(columns={"query": "protein_id"})
    return df


def main() -> int:
    args = parse_args()

    print("[agg] Pfam2GO yukleniyor...")
    pfam2go = parse_pfam2go(args.pfam2go)

    print("[agg] HMMER...")
    hmmer = load_hmmer(args.hmmer)
    if not hmmer.empty:
        hmmer["pfam_short"] = hmmer["pfam_acc"].str.split(".").str[0]
        hmmer_ag = hmmer.groupby("protein_id").agg(
            hmmer_pfam_ids    = ("pfam_short", lambda s: sorted(set(s))),
            hmmer_pfam_scores = ("score",      list),
            hmmer_pfam_evals  = ("evalue",     list),
        ).reset_index()
        # Pfam2GO aktarimi
        hmmer_ag["pfam_go_transferred"] = hmmer_ag["hmmer_pfam_ids"].apply(
            lambda ids: sorted({g for pid in ids for g in pfam2go.get(pid, [])})
        )
    else:
        hmmer_ag = pd.DataFrame(columns=["protein_id"])

    print("[agg] DIAMOND...")
    diamond = load_diamond(args.diamond).rename(columns={
        "sseqid":   "diamond_best_hit",
        "pident":   "diamond_pident",
        "bitscore": "diamond_bitscore",
        "evalue":   "diamond_evalue",
    })

    print("[agg] InterProScan...")
    ips = load_interpro(args.interpro)
    if not ips.empty:
        ips["go_list"] = ips["go"].fillna("").apply(
            lambda s: [t for t in s.split("|") if t.startswith("GO:")]
        )
        ips_ag = ips.groupby("protein_id").agg(
            ips_sig_ids = ("sig_acc",  lambda s: sorted(set(s.dropna()))),
            ips_ipr_ids = ("ipr_acc",  lambda s: sorted({x for x in s.dropna() if x and x != "-"})),
            ips_go_ids  = ("go_list",  lambda s: sorted({g for row in s for g in row})),
        ).reset_index()
    else:
        ips_ag = pd.DataFrame(columns=["protein_id"])

    print("[agg] eggNOG...")
    eg = load_eggnog(args.eggnog)
    if not eg.empty:
        def _split(col):
            return eg[col].fillna("").apply(
                lambda s: sorted([x for x in s.split(",") if x and x != "-"])
            ) if col in eg.columns else pd.Series([[]] * len(eg))
        eggnog_ag = pd.DataFrame({
            "protein_id":     eg["protein_id"],
            "eggnog_go_ids":  _split("GOs"),
            "eggnog_og_ids":  _split("eggNOG_OGs"),
            "eggnog_pfam":    _split("PFAMs"),
            "eggnog_cogcat":  eg.get("COG_category", pd.Series([""] * len(eg))),
        })
    else:
        eggnog_ag = pd.DataFrame(columns=["protein_id"])

    print("[agg] join...")
    out = diamond.merge(hmmer_ag, on="protein_id", how="outer") \
                 .merge(ips_ag,   on="protein_id", how="outer") \
                 .merge(eggnog_ag,on="protein_id", how="outer")
    out.insert(0, "species", args.species)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(args.output, index=False)
    print(f"[agg] wrote {args.output} ({len(out)} proteins)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
