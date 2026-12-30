"""Gold-standard label tablosu: her protein -> {GO_ID set}.

Mantik:
  1. GFF'den protein_id -> GeneID haritasi (NCBI RefSeq gene field'i).
     -> gene2go'dan dogrudan etiket al.
  2. GeneID yoksa: DIAMOND swissprot best-hit'in UniProt accession'i ile
     GOA tablosundan etiket al.
  3. GO terimi kac proteine atanmis? min-per-term esigini geçmeyen
     terimleri at.
  4. Opsiyonel: go-obo ile ancestor propagation (true-path rule).
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path
from collections import defaultdict

import pandas as pd


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser()
    p.add_argument("--gene2go",      required=True, type=Path)
    p.add_argument("--goa",          required=True, type=Path)
    p.add_argument("--diamond-dir",  required=True, type=Path)
    p.add_argument("--genomes-dir",  required=True, type=Path)
    p.add_argument("--species",      required=True)
    p.add_argument("--go-obo",       required=True, type=Path)
    p.add_argument("--min-per-term", type=int, default=30)
    p.add_argument("--output",       required=True, type=Path)
    return p.parse_args()


def parse_gff_protein_to_gene(gff_gz: Path) -> dict[str, int]:
    """Extract protein_id -> GeneID from NCBI RefSeq GFF CDS lines.

    NCBI GFF 'CDS' satirlarinda attribute kismi:
      Dbxref=GeneID:123456,Genbank:XP_...; protein_id=XP_...
    """
    p2g: dict[str, int] = {}
    opener = gzip.open if str(gff_gz).endswith(".gz") else open
    with opener(gff_gz, "rt") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "CDS":
                continue
            attrs = {}
            for kv in cols[8].split(";"):
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    attrs[k] = v
            pid = attrs.get("protein_id")
            dbx = attrs.get("Dbxref", "")
            gene_id = None
            for ref in dbx.split(","):
                if ref.startswith("GeneID:"):
                    gene_id = int(ref.split(":", 1)[1])
                    break
            if pid and gene_id is not None:
                p2g[pid] = gene_id
    return p2g


def best_hit_uniprot(diamond_tsv: Path) -> dict[str, str]:
    """Diamond outfmt 6: qseqid  sseqid  ... — sseqid = sp|UNIPROT|NAME"""
    best: dict[str, str] = {}
    df = pd.read_csv(diamond_tsv, sep="\t", header=None,
                     names=["qseqid", "sseqid", "pident", "length", "mm", "gap",
                            "qstart", "qend", "sstart", "send", "evalue", "bitscore", "stitle"])
    df = df.sort_values("bitscore", ascending=False).drop_duplicates("qseqid")
    for q, s in zip(df["qseqid"], df["sseqid"]):
        parts = str(s).split("|")
        if len(parts) >= 2 and parts[0] in ("sp", "tr"):
            best[q] = parts[1]
    return best


def main() -> int:
    args = parse_args()
    species_list = json.loads(args.species.replace("'", '"'))

    print("[labels] parquet'leri okuyorum...")
    gene2go = pd.read_parquet(args.gene2go)[["tax_id", "GeneID", "GO_ID", "Evidence"]]
    goa     = pd.read_parquet(args.goa)[["DB_Object_ID", "GO_ID", "Evidence"]]
    goa     = goa.rename(columns={"DB_Object_ID": "uniprot_id"})

    # hizli lookup icin dict
    g2g_by_gene = gene2go.groupby("GeneID")["GO_ID"].apply(set).to_dict()
    goa_by_up   = goa.groupby("uniprot_id")["GO_ID"].apply(set).to_dict()

    records = []
    for sp in species_list:
        gff_hits = sorted(Path(args.genomes_dir / sp).glob("*_genomic.gff.gz"))
        if not gff_hits:
            print(f"[labels] {sp}: GFF yok, atlandi", file=sys.stderr)
            continue
        p2g = parse_gff_protein_to_gene(gff_hits[0])
        dmnd = args.diamond_dir / f"{sp}.swissprot.tsv"
        p2up = best_hit_uniprot(dmnd) if dmnd.exists() else {}

        # protein_id -> GO set
        for pid in set(list(p2g.keys()) + list(p2up.keys())):
            gos = set()
            gid = p2g.get(pid)
            if gid is not None:
                gos |= g2g_by_gene.get(gid, set())
            up = p2up.get(pid)
            if up is not None:
                gos |= goa_by_up.get(up, set())
            if gos:
                records.append({
                    "species":    sp,
                    "protein_id": pid,
                    "gene_id":    gid,
                    "uniprot":    up,
                    "go_terms":   sorted(gos),
                    "n_terms":    len(gos),
                })
        print(f"[labels] {sp}: {sum(1 for r in records if r['species']==sp)} proteine etiket")

    df = pd.DataFrame(records)

    # terim frekansi esigi
    all_terms = [t for row in df["go_terms"] for t in row]
    freq = pd.Series(all_terms).value_counts()
    keep_terms = set(freq[freq >= args.min_per_term].index)
    print(f"[labels] min_per_term={args.min_per_term} -> {len(keep_terms)} terim tutuldu")
    df["go_terms"] = df["go_terms"].apply(lambda ts: sorted(set(ts) & keep_terms))
    df["n_terms"]  = df["go_terms"].apply(len)
    df = df[df["n_terms"] > 0].reset_index(drop=True)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(args.output, index=False)
    print(f"[labels] wrote {args.output} ({len(df)} proteins)")
    # TODO: go-obo ile ancestor propagation (true-path rule) — ilerideki adim
    return 0


if __name__ == "__main__":
    sys.exit(main())
