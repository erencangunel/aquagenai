
import pandas as pd, numpy as np, json, os

R = "${AQUAGENAI_WORK_ROOT}/results"
META = f"{R}/tables/protein_meta/protein_meta_table_v6.tsv.gz"
N0   = f"{R}/orthofinder/run/output/Results_teleost25/Phylogenetic_Hierarchical_Orthogroups/N0.tsv"
CAN  = f"{R}/tables/canonical_isoforms.tsv"
OUT  = f"{R}/dark_proteome"
os.makedirs(OUT, exist_ok=True)

SIG = ["pfam_ids","panther_ids","smart_ids","superfamily_ids","prosite_ids","gene3d_ids","cdd_ids"]
COLS = (["species","protein_id","gene_id","length_fasta","has_eggnog","has_diamond","has_interpro",
         "annotation_source_count","mobidb_region_count","coils_region_count",
         "is_hypothetical_or_uncharacterized"] + SIG)

def truthy(s): return s.astype(str).str.strip().str.lower().isin(["true","1","yes","t"])
def nonempty(s):
    v = s.astype(str).str.strip().str.lower()
    return ~v.isin(["","-","nan","none","na"])

canon = None
if os.path.exists(CAN):
    cdf = pd.read_csv(CAN, sep="\t", dtype=str)
    print("[canon] cols:", list(cdf.columns)[:8], "rows:", len(cdf), flush=True)
    pc = [c for c in cdf.columns if "protein" in c.lower()]
    if pc:
        canon = set(cdf[pc[0]].dropna()); print("[canon] n:", len(canon), flush=True)

keep, nrow = [], 0
for ch in pd.read_csv(META, sep="\t", usecols=COLS, dtype=str, chunksize=200_000,
                      low_memory=False, na_filter=False):
    nrow += len(ch)
    he, hd, hi = truthy(ch.has_eggnog), truthy(ch.has_diamond), truthy(ch.has_interpro)
    real = np.zeros(len(ch), dtype=bool)
    for c in SIG: real |= nonempty(ch[c]).values
    mob = pd.to_numeric(ch.mobidb_region_count, errors="coerce").fillna(0).values
    coi = pd.to_numeric(ch.coils_region_count, errors="coerce").fillna(0).values
    d = pd.DataFrame({"species":ch.species.values,"protein_id":ch.protein_id.values,
        "gene_id":ch.gene_id.values,
        "length":pd.to_numeric(ch.length_fasta,errors="coerce").values,
        "has_eggnog":he.values,"has_diamond":hd.values,"has_interpro":hi.values,
        "has_real_interpro":real,
        "only_lowinfo_ip":hi.values & ~real & ((mob>0)|(coi>0)),
        "hypo":truthy(ch.is_hypothetical_or_uncharacterized).values})
    d["dark_naive"]  = ~d.has_eggnog & ~d.has_diamond & ~d.has_interpro
    d["dark_strict"] = ~d.has_eggnog & ~d.has_diamond & ~d.has_real_interpro
    keep.append(d)
    if nrow % 1000000 == 0: print("[stream]", nrow, flush=True)

M = pd.concat(keep, ignore_index=True); del keep
print("[meta] rows:", len(M), "species:", M.species.nunique(), flush=True)
M["is_canonical"] = M.protein_id.isin(canon) if canon else True
C = M[M.is_canonical].copy()
print("[canon subset]", len(C), C.species.nunique(), flush=True)

g = C.groupby("species")
summ = pd.DataFrame({"n_canonical":g.size(),
    "pct_eggnog":100*g.has_eggnog.mean(),"pct_diamond":100*g.has_diamond.mean(),
    "pct_interpro":100*g.has_interpro.mean(),"pct_real_interpro":100*g.has_real_interpro.mean(),
    "n_dark_naive":g.dark_naive.sum(),"pct_dark_naive":100*g.dark_naive.mean(),
    "n_dark_strict":g.dark_strict.sum(),"pct_dark_strict":100*g.dark_strict.mean(),
    "n_only_lowinfo_ip":g.only_lowinfo_ip.sum()}).reset_index()
summ.to_csv(f"{OUT}/dark_by_species.tsv", sep="\t", index=False)
print(summ.to_string(index=False), flush=True)

def lstat(sub, name):
    L = sub.length.dropna()
    return dict(set=name, n=int(len(L)),
        median=float(L.median()) if len(L) else None,
        q25=float(L.quantile(.25)) if len(L) else None,
        q75=float(L.quantile(.75)) if len(L) else None,
        pct_under_100=float((L<100).mean()*100) if len(L) else None,
        pct_under_50=float((L<50).mean()*100) if len(L) else None)
lens = [lstat(C,"all_canonical"), lstat(C[C.dark_naive],"dark_naive"),
        lstat(C[C.dark_strict],"dark_strict"), lstat(C[~C.dark_strict],"annotated")]
print(json.dumps(lens, indent=1), flush=True)

n0 = pd.read_csv(N0, sep="\t", dtype=str, na_filter=False)
spcols = [c for c in n0.columns if c not in ("HOG","OG","Gene Tree Parent Clade")]
print("[N0]", len(n0), len(spcols), flush=True)
p2hog, hog_members = {}, {}
for hog, row in zip(n0["HOG"], n0[spcols].itertuples(index=False)):
    ids = []
    for cell in row:
        if cell: ids.extend([x.strip() for x in cell.split(",") if x.strip()])
    hog_members[hog] = ids
    for i in ids: p2hog[i] = hog
print("[N0] mapped:", len(p2hog), flush=True)

dark_flag = dict(zip(C.protein_id, C.dark_strict))
sp_of     = dict(zip(C.protein_id, C.species))
hog_stats = {}
for hog, ids in hog_members.items():
    present = {sp_of[i] for i in ids if i in sp_of}
    n_ann   = sum(1 for i in ids if i in dark_flag and not dark_flag[i])
    hog_stats[hog] = (len(present), n_ann, len(ids))

C["hog"] = C.protein_id.map(p2hog)
D = C[C.dark_strict].copy()
D["hog_nsp"]  = D.hog.map(lambda h: hog_stats.get(h,(0,0,0))[0])
D["hog_nann"] = D.hog.map(lambda h: hog_stats.get(h,(0,0,0))[1])
def tier(r):
    if pd.isna(r.hog):  return "C_unassigned"
    if r.hog_nann > 0:  return "A_rescuable"
    if r.hog_nsp <= 1:  return "B_lineage_restricted"
    return "B2_dark_clade"
D["tier"] = D.apply(tier, axis=1)
tc = D.tier.value_counts().to_dict()
print("[tiers]", json.dumps(tc, indent=1), flush=True)
ts = D.groupby(["species","tier"]).size().unstack(fill_value=0).reset_index()
ts.to_csv(f"{OUT}/dark_tiers_by_species.tsv", sep="\t", index=False)
print(ts.to_string(index=False), flush=True)
tl = [lstat(D[D.tier==t], t) for t in sorted(D.tier.unique())]
print(json.dumps(tl, indent=1), flush=True)

D[["species","protein_id","gene_id","length","hog","hog_nsp","hog_nann","tier"]] \
 .to_csv(f"{OUT}/dark_proteins.tsv.gz", sep="\t", index=False, compression="gzip")
json.dump({"n_meta_rows":int(len(M)),"n_canonical":int(len(C)),
    "n_species":int(C.species.nunique()),
    "dark_naive_total":int(C.dark_naive.sum()),"dark_strict_total":int(C.dark_strict.sum()),
    "pct_dark_naive":float(100*C.dark_naive.mean()),
    "pct_dark_strict":float(100*C.dark_strict.mean()),
    "only_lowinfo_ip_total":int(C.only_lowinfo_ip.sum()),
    "tiers":{k:int(v) for k,v in tc.items()},"lengths":lens,"tier_lengths":tl,
    "n0_rows":int(len(n0)),"n0_mapped":int(len(p2hog))},
    open(f"{OUT}/dark_summary.json","w"), indent=1)
print("DONE", flush=True)
