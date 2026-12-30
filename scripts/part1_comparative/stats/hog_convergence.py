#!/usr/bin/env python
import pandas as pd, numpy as np, json, sys

N0 = "${AQUAGENAI_WORK_ROOT}/results/orthofinder/run/output/Results_teleost25/Phylogenetic_Hierarchical_Orthogroups/N0.tsv"
df = pd.read_csv(N0, sep="\t", dtype=str)
meta = ["HOG","OG","Gene Tree Parent Clade"]
sp_cols = [c for c in df.columns if c not in meta]
# per-HOG per-species gene COUNT = number of comma-separated gene ids
def cnt(x):
    if pd.isna(x) or x=="" : return 0
    return x.count(",")+1
M = pd.DataFrame({s: df[s].map(cnt) for s in sp_cols})
M.insert(0,"HOG",df["HOG"].values)
print("HOG matrix:", M.shape, "species:", len(sp_cols), file=sys.stderr)

events = [["chinese_sucker"], ["goldfish","crucian_carp"], ["barbus_barbus"], ["rainbow_trout","atlantic_salmon"]]
wgd_all = [s for ev in events for s in ev]
all_species = sp_cols
cherries = [("crucian_carp","goldfish"),("mexican_tetra","red_bellied_piranha"),
            ("atlantic_salmon","rainbow_trout"),("brown_marbled_grouper","giant_grouper"),
            ("copperband_butterflyfish","yellowfin_seabream"),("blue_tilapia","boesemans_rainbowfish"),
            ("common_dab","european_flounder"),("banded_archerfish","barramundi_perch"),
            ("southern_bluefin_tuna","yellowfin_tuna")]
eps=1e-9

def stat_events(evlist, thr, minocc):
    ev_sp=[s for ev in evlist for s in ev]
    non=[s for s in all_species if s not in ev_sp and s!="spotted_gar"]
    nm=M[non].mean(axis=1); present=nm>=1; testable=nm>=minocc
    flags=[]
    for ev in evlist:
        raw=M[list(ev)].mean(axis=1)/(nm+eps)
        flags.append(raw/np.median(raw[present])>=thr)
    ne=pd.DataFrame({i:f for i,f in enumerate(flags)}).sum(axis=1)
    return ne, testable, nm

free_cherries=[c for c in cherries if not any(s in wgd_all for s in c)]
singles_pool=[s for s in all_species if s!="spotted_gar" and s not in wgd_all]

def run_point(thr, minocc, N=10000, seed=42):
    rng=np.random.default_rng(seed)
    ne,testable,nm=stat_events(events,thr,minocc)
    obs={k:int(((ne>=k)&testable).sum()) for k in (2,3,4)}
    acc={2:[],3:[],4:[]}
    for i in range(N):
        ci=rng.choice(len(free_cherries),2,replace=False)
        ev=[list(free_cherries[ci[0]]),list(free_cherries[ci[1]])]
        used=set(s for e in ev for s in e)
        avail=[s for s in singles_pool if s not in used]
        si=rng.choice(len(avail),2,replace=False)
        ev.append([avail[si[0]]]); ev.append([avail[si[1]]])
        ne2,test2,_=stat_events(ev,thr,minocc)
        for k in (2,3,4): acc[k].append(int(((ne2>=k)&test2).sum()))
    out={}
    for k in (2,3,4):
        a=np.array(acc[k]); out[str(k)]={"obs":obs[k],"null_mean":float(a.mean()),"p":float((a>=obs[k]).mean())}
    return out, ne, testable, nm

# headline point + a small robustness set
results={}
for (thr,mo) in [(1.5,5),(1.3,5),(1.5,3),(1.3,3),(2.0,5),(1.5,10)]:
    out,ne,testable,nm=run_point(thr,mo,N=10000)
    results[f"thr{thr}_minocc{mo}"]=out
    if (thr,mo)==(1.5,5):
        conv=M.loc[(ne==4)&testable,"HOG"].tolist()
        conv_df=M.loc[(ne==4)&testable].copy()
        conv_df["nonwgd_mean"]=nm[(ne==4)&testable].values
        conv_df.to_csv("hog_convergent_all4_thr1.5_minocc5.tsv",sep="\t",index=False)
        results["n_testable_thr1.5_minocc5"]=int(testable.sum())
        results["n_HOG_total"]=int(len(M))

json.dump(results, open("hog_convergence_results.json","w"), indent=2)
print(json.dumps(results, indent=2))
