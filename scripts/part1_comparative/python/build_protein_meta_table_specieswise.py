#!/usr/bin/env python3
"""
Low-memory protein meta-table builder.

Processes one species at a time, writes append-only TSV.GZ outputs, and avoids
holding all eggNOG/DIAMOND/InterProScan annotations in memory at once.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import os
import re
import shutil
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import pandas as pd


DIAMOND_COLUMNS = [
    "protein_id",
    "diamond_hit",
    "diamond_pident",
    "diamond_align_len",
    "diamond_mismatch",
    "diamond_gapopen",
    "diamond_qstart",
    "diamond_qend",
    "diamond_sstart",
    "diamond_send",
    "diamond_evalue",
    "diamond_bitscore",
    "diamond_stitle",
]

INTERPRO_COLUMNS = [
    "protein_id",
    "md5",
    "length",
    "analysis",
    "signature_accession",
    "signature_description",
    "start",
    "end",
    "score",
    "status",
    "date",
    "interpro_accession",
    "interpro_description",
    "go_terms",
    "pathways",
]

EGGNOG_MAP = {
    "query": "protein_id",
    "seed_ortholog": "eggnog_seed_ortholog",
    "evalue": "eggnog_evalue",
    "score": "eggnog_score",
    "eggNOG_OGs": "eggnog_ogs",
    "max_annot_lvl": "eggnog_max_annot_lvl",
    "COG_category": "eggnog_cog_category",
    "Description": "eggnog_description",
    "Preferred_name": "eggnog_preferred_name",
    "GOs": "eggnog_go",
    "EC": "eggnog_ec",
    "KEGG_ko": "eggnog_kegg_ko",
    "KEGG_Pathway": "eggnog_kegg_pathway",
    "KEGG_Module": "eggnog_kegg_module",
    "KEGG_Reaction": "eggnog_kegg_reaction",
    "BRITE": "eggnog_brite",
    "KEGG_TC": "eggnog_kegg_tc",
    "CAZy": "eggnog_cazy",
    "BiGG_Reaction": "eggnog_bigg_reaction",
    "PFAMs": "eggnog_pfam",
}

FINAL_COLUMNS = [
    "species",
    "protein_id",
    "length_fasta",
    "length_interpro",
    *[v for v in EGGNOG_MAP.values() if v != "protein_id"],
    *DIAMOND_COLUMNS[1:],
    "diamond_uniprot_acc",
    "diamond_uniprot_name",
    "diamond_description",
    "diamond_hit_species",
    "diamond_hit_gene",
    "interpro_ids",
    "interpro_descriptions",
    "interpro_signature_ids",
    "interpro_member_databases",
    "pfam_ids",
    "panther_ids",
    "smart_ids",
    "superfamily_ids",
    "prosite_ids",
    "gene3d_ids",
    "cdd_ids",
    "interpro_go",
    "interpro_pathways",
    "mobidb_region_count",
    "coils_region_count",
    "interpro_row_count",
    "domain_count",
    "unique_interpro_count",
    "unique_pfam_count",
    "domain_architecture",
    "has_eggnog",
    "has_diamond",
    "has_interpro",
    "annotation_source_count",
    "go_union",
    "kegg_union",
    "has_any_go",
    "has_any_kegg",
    "pfam_overlap_eggnog_interpro",
    "is_hypothetical_or_uncharacterized",
    "confidence_tier",
]


def clean(value: object) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    if text in {"", "-", "--", "nan", "None"}:
        return ""
    return text


def split_multi(value: object) -> List[str]:
    text = clean(value)
    if not text:
        return []
    return [p.strip() for p in re.split(r"[,;|]", text) if clean(p)]


def join_sorted(values: Iterable[str]) -> str:
    return ";".join(sorted({v for v in values if clean(v)}))


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", newline="")
    return path.open("r", newline="")


def species_from_name(path: Path, suffixes: Sequence[str]) -> str:
    name = path.name
    for suffix in suffixes:
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return path.stem


def map_files(directory: Path, suffixes: Sequence[str]) -> Dict[str, Path]:
    found: Dict[str, Path] = {}
    for suffix in suffixes:
        for path in directory.glob(f"*{suffix}"):
            if path.is_file() and path.stat().st_size > 0:
                found[species_from_name(path, suffixes)] = path
    return found


def fasta_lengths(proteins_dir: Path, species: str) -> pd.DataFrame:
    candidates = [
        proteins_dir / species / "protein.faa",
        proteins_dir / species / "protein.faa.gz",
        proteins_dir / f"{species}.faa",
        proteins_dir / f"{species}.faa.gz",
    ]
    fasta = next((p for p in candidates if p.exists()), None)
    if fasta is None:
        return pd.DataFrame(columns=["species", "protein_id", "length_fasta"])

    rows: List[Dict[str, object]] = []
    current: Optional[str] = None
    length = 0
    with open_text(fasta) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if current:
                    rows.append({"species": species, "protein_id": current, "length_fasta": length})
                current = line[1:].split()[0]
                length = 0
            else:
                length += len(line.strip())
        if current:
            rows.append({"species": species, "protein_id": current, "length_fasta": length})
    return pd.DataFrame(rows)


def parse_eggnog_file(path: Optional[Path], species: str) -> pd.DataFrame:
    if path is None:
        return pd.DataFrame(columns=["species", "protein_id"])
    rows: List[Dict[str, object]] = []
    with open_text(path) as handle:
        header = None
        for raw in handle:
            line = raw.rstrip("\n")
            if line.startswith("#query"):
                header = line.lstrip("#").split("\t")
                break
        if header is None:
            return pd.DataFrame(columns=["species", "protein_id"])
        reader = csv.DictReader(handle, fieldnames=header, delimiter="\t")
        for rec in reader:
            if not rec or not clean(rec.get("query")):
                continue
            row = {"species": species}
            for src, dst in EGGNOG_MAP.items():
                row[dst] = clean(rec.get(src))
            rows.append(row)
    df = pd.DataFrame(rows).drop_duplicates(["species", "protein_id"], keep="first")
    for col in ["eggnog_evalue", "eggnog_score"]:
        if col in df:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def parse_swissprot_title(hit: str, stitle: str) -> Dict[str, str]:
    out = {
        "diamond_uniprot_acc": "",
        "diamond_uniprot_name": "",
        "diamond_description": "",
        "diamond_hit_species": "",
        "diamond_hit_gene": "",
    }
    parts = clean(hit).split("|")
    if len(parts) >= 3:
        out["diamond_uniprot_acc"] = parts[1]
        out["diamond_uniprot_name"] = parts[2]
    title = re.sub(r"^sp\|[^|]+\|[^\s]+\s+", "", clean(stitle))
    out["diamond_description"] = re.split(r"\sOS=", title, maxsplit=1)[0].strip()
    os_match = re.search(r"\bOS=(.*?)(?:\sOX=|\sGN=|\sPE=|\sSV=|$)", title)
    if os_match:
        out["diamond_hit_species"] = os_match.group(1).strip()
    gn_match = re.search(r"\bGN=([^\s]+)", title)
    if gn_match:
        out["diamond_hit_gene"] = gn_match.group(1).strip()
    return out


def parse_diamond_file(
    path: Optional[Path], species: str, all_writer: csv.DictWriter
) -> pd.DataFrame:
    if path is None:
        return pd.DataFrame(columns=["species", "protein_id"])
    best: Dict[str, Dict[str, object]] = {}
    with open_text(path) as handle:
        reader = csv.reader(handle, delimiter="\t")
        for fields in reader:
            if not fields or len(fields) < 12:
                continue
            if len(fields) < 13:
                fields = [*fields[:12], ""]
            elif len(fields) > 13:
                fields = [*fields[:12], " ".join(fields[12:])]
            rec = {"species": species}
            rec.update(dict(zip(DIAMOND_COLUMNS, fields)))
            all_writer.writerow(rec)

            protein_id = rec["protein_id"]
            bitscore = float(rec["diamond_bitscore"]) if clean(rec["diamond_bitscore"]) else float("-inf")
            evalue = float(rec["diamond_evalue"]) if clean(rec["diamond_evalue"]) else float("inf")
            old = best.get(protein_id)
            if old is None or bitscore > old["_bitscore"] or (
                bitscore == old["_bitscore"] and evalue < old["_evalue"]
            ):
                best[protein_id] = {**rec, "_bitscore": bitscore, "_evalue": evalue}

    rows = []
    for rec in best.values():
        rec = dict(rec)
        rec.pop("_bitscore", None)
        rec.pop("_evalue", None)
        rec.update(parse_swissprot_title(str(rec["diamond_hit"]), str(rec.get("diamond_stitle", ""))))
        rows.append(rec)
    df = pd.DataFrame(rows)
    for col in DIAMOND_COLUMNS[2:12]:
        if col in df:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


_GO_EVIDENCE_RE = re.compile(r"\(.*?\)")


def clean_go_term(term: str) -> str:
    """IPS GO terimlerinden (IEA), (TAS) gibi evidence code'lari sil."""
    return _GO_EVIDENCE_RE.sub("", term).strip()


def load_pfam_id_to_name(path: Optional[Path]) -> Dict[str, str]:
    """pfam_id2name.tsv'den PF#### -> isim haritasini yukle."""
    if path is None or not path.exists():
        return {}
    mapping: Dict[str, str] = {}
    with path.open() as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                mapping[parts[0].strip()] = parts[1].strip()
    return mapping


def parse_interpro_file(path: Optional[Path], species: str, raw_writer: csv.DictWriter) -> pd.DataFrame:
    if path is None:
        return pd.DataFrame(columns=["species", "protein_id"])

    agg: Dict[str, Dict[str, object]] = {}

    def init(protein_id: str) -> Dict[str, object]:
        return {
            "species": species,
            "protein_id": protein_id,
            "length_interpro": None,
            "interpro_ids": set(),
            "interpro_descriptions": set(),
            "interpro_signature_ids": set(),
            "interpro_member_databases": set(),
            "pfam_ids": set(),
            "panther_ids": set(),
            "smart_ids": set(),
            "superfamily_ids": set(),
            "prosite_ids": set(),
            "gene3d_ids": set(),
            "cdd_ids": set(),
            "interpro_go": set(),
            "interpro_pathways": set(),
            "domain_regions": [],
            "mobidb_region_count": 0,
            "coils_region_count": 0,
            "interpro_row_count": 0,
        }

    with open_text(path) as handle:
        reader = csv.reader(handle, delimiter="\t")
        for fields in reader:
            if not fields or len(fields) < 11:
                continue
            fields = [*fields, *[""] * (15 - len(fields))]
            rec = dict(zip(INTERPRO_COLUMNS, fields[:15]))
            rec["species"] = species
            raw_writer.writerow(rec)

            protein_id = clean(rec["protein_id"])
            if not protein_id:
                continue
            item = agg.setdefault(protein_id, init(protein_id))
            item["interpro_row_count"] += 1
            item["length_interpro"] = pd.to_numeric(rec.get("length"), errors="coerce")

            analysis = clean(rec.get("analysis"))
            sig = clean(rec.get("signature_accession"))
            ipr = clean(rec.get("interpro_accession"))
            ipr_desc = clean(rec.get("interpro_description"))
            sig_desc = clean(rec.get("signature_description"))
            start = clean(rec.get("start"))
            end = clean(rec.get("end"))

            item["interpro_member_databases"].add(analysis)
            item["interpro_signature_ids"].add(sig)
            item["interpro_ids"].add(ipr)
            item["interpro_descriptions"].add(ipr_desc)
            for go in split_multi(rec.get("go_terms")):
                go_clean = clean_go_term(go)
                if go_clean:
                    item["interpro_go"].add(go_clean)
            for pathway in split_multi(rec.get("pathways")):
                item["interpro_pathways"].add(pathway)

            if analysis == "Pfam":
                item["pfam_ids"].add(sig)
            elif analysis == "PANTHER":
                item["panther_ids"].add(sig)
            elif analysis == "SMART":
                item["smart_ids"].add(sig)
            elif analysis == "SUPERFAMILY":
                item["superfamily_ids"].add(sig)
            elif analysis.startswith("ProSite"):
                item["prosite_ids"].add(sig)
            elif analysis == "Gene3D":
                item["gene3d_ids"].add(sig)
            elif analysis == "CDD":
                item["cdd_ids"].add(sig)
            elif analysis == "MobiDBLite":
                item["mobidb_region_count"] += 1
            elif analysis == "Coils":
                item["coils_region_count"] += 1

            if analysis not in {"MobiDBLite", "Coils"} and (ipr or sig):
                item["domain_regions"].append((int(start or 0), int(end or 0), ipr or sig))

    rows = []
    for item in agg.values():
        regions = sorted(item.pop("domain_regions"), key=lambda x: (x[0], x[1], x[2]))
        row = dict(item)
        for key, value in list(row.items()):
            if isinstance(value, set):
                row[key] = join_sorted(value)
        row["domain_count"] = len(regions)
        row["unique_interpro_count"] = len(split_multi(row.get("interpro_ids")))
        row["unique_pfam_count"] = len(split_multi(row.get("pfam_ids")))
        row["domain_architecture"] = "|".join(
            f"{label}:{start}-{end}" for start, end, label in regions if label
        )
        rows.append(row)
    return pd.DataFrame(rows)


_HYP_RE = re.compile(
    r"\b(hypothetical protein|uncharacteri[sz]ed protein|"
    r"predicted protein|unknown function protein)\b",
    re.I,
)


def add_features(df: pd.DataFrame, pfam_id_to_name: Optional[Dict[str, str]] = None) -> pd.DataFrame:
    df = df.copy()
    for col in ["eggnog_seed_ortholog", "diamond_hit", "interpro_ids"]:
        if col not in df:
            df[col] = ""
    df["has_eggnog"] = df["eggnog_seed_ortholog"].fillna("").astype(str).ne("")
    df["has_diamond"] = df["diamond_hit"].fillna("").astype(str).ne("")
    df["has_interpro"] = df["interpro_ids"].fillna("").astype(str).ne("")
    df["annotation_source_count"] = df[["has_eggnog", "has_diamond", "has_interpro"]].astype(int).sum(axis=1)

    def union(row: pd.Series, cols: Sequence[str]) -> str:
        values: List[str] = []
        for col in cols:
            if col in row:
                values.extend(split_multi(row[col]))
        return join_sorted(values)

    df["go_union"] = df.apply(lambda r: union(r, ["eggnog_go", "interpro_go"]), axis=1)
    df["kegg_union"] = df.apply(
        lambda r: union(r, ["eggnog_kegg_ko", "eggnog_kegg_pathway", "interpro_pathways"]),
        axis=1,
    )
    df["has_any_go"] = df["go_union"].ne("")
    df["has_any_kegg"] = df["kegg_union"].ne("")

    pfam_map = pfam_id_to_name or {}

    def pfam_overlap(row: pd.Series) -> bool:
        egg_names = {p.strip() for p in split_multi(row.get("eggnog_pfam", ""))}
        ipr_ids = split_multi(row.get("pfam_ids", ""))
        if not egg_names or not ipr_ids:
            return False
        ipr_names = {pfam_map.get(pid.strip(), pid.strip()) for pid in ipr_ids}
        return bool(egg_names & ipr_names)

    df["pfam_overlap_eggnog_interpro"] = df.apply(pfam_overlap, axis=1)

    df["is_hypothetical_or_uncharacterized"] = df.apply(
        lambda r: bool(
            _HYP_RE.search(
                " ".join(
                    str(r.get(col, ""))
                    for col in ["eggnog_description", "diamond_description", "interpro_descriptions"]
                )
            )
        )
        or r["annotation_source_count"] == 0,
        axis=1,
    )
    df["confidence_tier"] = df["annotation_source_count"].map({0: "none", 1: "medium", 2: "high", 3: "high"})
    return df


def append_df(df: pd.DataFrame, path: Path, header: bool, columns: Optional[List[str]] = None) -> None:
    if columns is not None:
        for col in columns:
            if col not in df:
                df[col] = ""
        df = df[columns]
    df.to_csv(path, sep="\t", index=False, mode="at", compression="gzip", header=header)


def main() -> int:
    parser = argparse.ArgumentParser()
    results_default = Path(os.environ.get("RESULTS", "results"))
    parser.add_argument("--results", type=Path, default=results_default)
    parser.add_argument("--proteins-dir", type=Path)
    parser.add_argument("--eggnog-dir", type=Path)
    parser.add_argument("--diamond-dir", type=Path)
    parser.add_argument("--interpro-dir", type=Path)
    parser.add_argument("--out-dir", type=Path)
    parser.add_argument(
        "--pfam-map",
        type=Path,
        help="pfam_id2name.tsv (PF##### <TAB> Name). pfam_overlap duzeltmesi icin.",
    )
    args = parser.parse_args()

    results = args.results
    proteins_dir = args.proteins_dir or results / "proteins"
    eggnog_dir = args.eggnog_dir or results / "annotations" / "eggnog"
    diamond_dir = args.diamond_dir or results / "annotations" / "diamond"
    interpro_dir = args.interpro_dir or results / "annotations" / "interpro"
    out_dir = args.out_dir or results / "tables" / "protein_meta"
    report_dir = results / "reports"

    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "species_tables").mkdir(parents=True, exist_ok=True)
    report_dir.mkdir(parents=True, exist_ok=True)

    pfam_id_to_name = load_pfam_id_to_name(args.pfam_map)
    if pfam_id_to_name:
        print(f"[meta] Pfam mapping yuklendi: {len(pfam_id_to_name)} kayit", flush=True)
    else:
        print("[meta] UYARI: --pfam-map verilmedi, pfam_overlap dogru hesaplanmayacak", flush=True)

    eggnog_files = map_files(eggnog_dir, [".emapper.annotations"])
    diamond_files = map_files(diamond_dir, [".swissprot.tsv"])
    interpro_files = map_files(interpro_dir, [".tsv"])
    species_list = sorted(set(eggnog_files) | set(diamond_files) | set(interpro_files))

    if not species_list:
        raise SystemExit("ERR: hic species-level annotation dosyasi bulunamadi")

    meta_path = out_dir / "protein_meta_table.tsv.gz"
    eggnog_path = out_dir / "eggnog_annotations.tsv.gz"
    diamond_best_path = out_dir / "diamond_best_hits.tsv.gz"
    diamond_all_path = out_dir / "diamond_all_hits.tsv.gz"
    interpro_agg_path = out_dir / "interpro_aggregated.tsv.gz"
    interpro_raw_path = out_dir / "interpro_raw.tsv.gz"

    summaries: List[Dict[str, object]] = []
    first_meta = first_eggnog = first_best = first_ipr_agg = True

    with gzip.open(diamond_all_path, "wt", newline="") as diamond_all_handle, gzip.open(
        interpro_raw_path, "wt", newline=""
    ) as interpro_raw_handle:
        diamond_all_writer = csv.DictWriter(
            diamond_all_handle, fieldnames=["species", *DIAMOND_COLUMNS], delimiter="\t"
        )
        diamond_all_writer.writeheader()
        interpro_raw_writer = csv.DictWriter(
            interpro_raw_handle, fieldnames=["species", *INTERPRO_COLUMNS], delimiter="\t"
        )
        interpro_raw_writer.writeheader()

        for i, species in enumerate(species_list, start=1):
            print(f"[meta] {i}/{len(species_list)} species={species}", flush=True)
            base = fasta_lengths(proteins_dir, species)
            eggnog = parse_eggnog_file(eggnog_files.get(species), species)
            diamond_best = parse_diamond_file(diamond_files.get(species), species, diamond_all_writer)
            interpro = parse_interpro_file(interpro_files.get(species), species, interpro_raw_writer)

            append_df(eggnog, eggnog_path, first_eggnog)
            first_eggnog = False
            append_df(diamond_best, diamond_best_path, first_best)
            first_best = False
            append_df(interpro, interpro_agg_path, first_ipr_agg)
            first_ipr_agg = False

            if base.empty:
                meta = eggnog.merge(diamond_best, how="outer", on=["species", "protein_id"])
            else:
                meta = base.merge(eggnog, how="left", on=["species", "protein_id"]).merge(
                    diamond_best, how="left", on=["species", "protein_id"]
                )
            meta = meta.merge(interpro, how="left", on=["species", "protein_id"])
            meta = add_features(meta, pfam_id_to_name=pfam_id_to_name)

            append_df(meta, out_dir / "species_tables" / f"{species}.protein_meta.tsv.gz", True, FINAL_COLUMNS)
            append_df(meta, meta_path, first_meta, FINAL_COLUMNS)
            first_meta = False

            summaries.append(
                {
                    "species": species,
                    "proteins": len(meta),
                    "has_eggnog": int(meta["has_eggnog"].sum()),
                    "has_diamond": int(meta["has_diamond"].sum()),
                    "has_interpro": int(meta["has_interpro"].sum()),
                    "no_annotation": int((meta["annotation_source_count"] == 0).sum()),
                    "all_three_sources": int((meta["annotation_source_count"] == 3).sum()),
                    "with_go": int(meta["has_any_go"].sum()),
                    "with_kegg": int(meta["has_any_kegg"].sum()),
                    "hypothetical_or_uncharacterized": int(
                        meta["is_hypothetical_or_uncharacterized"].sum()
                    ),
                }
            )

    pd.DataFrame(summaries).to_csv(report_dir / "annotation_summary_by_species.tsv", sep="\t", index=False)
    print(f"[meta] done: {meta_path}", flush=True)
    print(f"[meta] summary: {report_dir / 'annotation_summary_by_species.tsv'}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
