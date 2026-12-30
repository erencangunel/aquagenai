#!/usr/bin/env python
import pandas as pd, numpy as np, json, sys

META="${AQUAGENAI_WORK_ROOT}/results/tables/protein_meta/protein_meta_table_v6.tsv.gz"
OUT="${AQUAGENAI_WORK_ROOT}/results/"

print("[1] loading meta (species, gene_id, pfam_ids)", flush=True)
df = pd.read_csv(META, sep="\t", usecols=["species","gene_id","pfam_ids"], dtype=str)
print("   rows:", len(df), flush=True)
df = df[df["pfam_ids"].notna() & (df["pfam_ids"]!="") & (df["pfam_ids"]!="nan")]
print("   rows with pfam:", len(df), flush=True)

print("[2] exploding pfam_ids", flush=True)
df["pfam"] = df["pfam_ids"].str.split(";")
ex = df[["species","gene_id","pfam"]].explode("pfam")
ex["pfam"] = ex["pfam"].str.strip().str.split(".").str[0]
ex = ex[ex["pfam"].str.startswith("PF", na=False)]
print("   (species,protein-row,pfam) records:", len(ex), flush=True)

# ---- PROTEIN-level (isoform) counts: one per protein row occurrence, dedup within protein row ----
# note: original pipeline counted PROTEINS carrying the domain (occurrences collapsed per protein)
prot = ex.reset_index().drop_duplicates(subset=["index","pfam"])
Mprot = prot.groupby(["pfam","species"]).size().unstack(fill_value=0)
print("[3] protein-level matrix:", Mprot.shape, flush=True)

# ---- GENE-level counts: distinct gene_id carrying the domain ----
gene = ex.drop_duplicates(subset=["species","gene_id","pfam"])
Mgene = gene.groupby(["pfam","species"]).size().unstack(fill_value=0)
print("[4] gene-level matrix:", Mgene.shape, flush=True)

Mprot.to_csv(OUT+"pfam_protein_level_counts.tsv", sep="\t")
Mgene.to_csv(OUT+"pfam_gene_level_counts.tsv", sep="\t")

# ================== identical permutation machinery (from hog_fair.py) ==================
events=[["chinese_sucker"],["goldfish","crucian_carp"],["barbus_barbus"],["rainbow_trout","atlantic_salmon"]]
wgd_all=[s for ev in events for s in ev]
cherries=[("crucian_carp","goldfish"),("mexican_tetra","red_bellied_piranha"),
 ("atlantic_salmon","rainbow_trout"),("brown_marbled_grouper","giant_grouper"),
 ("copperband_butterflyfish","yellowfin_seabream"),("blue_tilapia","boesemans_rainbowfish"),
 ("common_dab","european_flounder"),("banded_archerfish","barramundi_perch"),
 ("southern_bluefin_tuna","yellowfin_tuna")]
eps=1e-9

def analyse(M, tag):
    alls=[c for c in M.columns]
    missing=[s for s in wgd_all if s not in alls]
    if missing: raise SystemExit("missing WGD species in matrix: %s" % missing)
    def stat(evlist,thr,minocc):
        ev_sp=[s for ev in evlist for s in ev]
        non=[s for s in alls if s not in ev_sp and s!="spotted_gar"]
        nm=M[non].mean(axis=1); present=nm>=1; testable=nm>=minocc
        flags=[]
        for ev in evlist:
            raw=M[list(ev)].mean(axis=1)/(nm+eps)
            flags.append(raw/np.median(raw[present])>=thr)
        ne=pd.DataFrame({i:f for i,f in enumerate(flags)}).sum(axis=1)
        return ne,testable,nm
    free=[c for c in cherries if not any(s in wgd_all for s in c)]
    singles=[s for s in alls if s!="spotted_gar" and s not in wgd_all]
    def run(thr,mo,N=10000,seed=42):
        rng=np.random.default_rng(seed)
        ne,test,nm=stat(events,thr,mo)
        obs={k:int(((ne>=k)&test).sum()) for k in (2,3,4)}
        acc={2:[],3:[],4:[]}
        for i in range(N):
            ci=rng.choice(len(free),2,replace=False)
            ev=[list(free[ci[0]]),list(free[ci[1]])]
            used=set(s for e in ev for s in e); avail=[s for s in singles if s not in used]
            si=rng.choice(len(avail),2,replace=False); ev+=[[avail[si[0]]],[avail[si[1]]]]
            ne2,t2,_=stat(ev,thr,mo)
            for k in (2,3,4): acc[k].append(int(((ne2>=k)&t2).sum()))
        o={}
        for k in (2,3,4):
            a=np.array(acc[k]); o[str(k)]={"obs":obs[k],"null_mean":float(a.mean()),"p":float((a>=obs[k]).mean())}
        o["n_testable"]=int(test.sum())
        return o,ne,test,nm
    res={}
    for thr,mo in [(1.3,3),(1.5,3),(1.3,5),(1.5,5),(2.0,5),(3.0,5),(1.5,10),(2.0,10)]:
        o,ne,test,nm=run(thr,mo)
        res["thr%s_minocc%s"%(thr,mo)]=o
        print("   [%s] thr=%s minocc=%s testable=%d all4 obs=%d null=%.1f p=%.4f"%(
            tag,thr,mo,o["n_testable"],o["4"]["obs"],o["4"]["null_mean"],o["4"]["p"]), flush=True)
        if (thr,mo)==(1.5,5):
            fam=M.loc[(ne==4)&test].copy(); fam["nonwgd_mean"]=nm[(ne==4)&test].values
            fam.to_csv(OUT+"convergent_all4_%s_thr1.5_minocc5.tsv"%tag, sep="\t")
    return res

print("[5] permutation on PROTEIN-level (isoform) counts", flush=True)
res_prot = analyse(Mprot, "protein")
print("[6] permutation on GENE-level counts", flush=True)
res_gene = analyse(Mgene, "gene")

json.dump({"protein_level":res_prot,"gene_level":res_gene,
           "n_families_protein":int(Mprot.shape[0]),"n_families_gene":int(Mgene.shape[0]),
           "species":list(Mgene.columns)},
          open(OUT+"pfam_genelevel_convergence.json","w"), indent=2)
print("DONE", flush=True)
