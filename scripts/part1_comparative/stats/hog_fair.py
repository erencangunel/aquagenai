#!/usr/bin/env python
import pandas as pd, numpy as np, json, sys
N0="${AQUAGENAI_WORK_ROOT}/results/orthofinder/run/output/Results_teleost25/Phylogenetic_Hierarchical_Orthogroups/N0.tsv"
df=pd.read_csv(N0,sep="\t",dtype=str)
meta=["HOG","OG","Gene Tree Parent Clade"]
sp=[c for c in df.columns if c not in meta]
def cnt(x):
    if pd.isna(x) or x=="":return 0
    return x.count(",")+1
M=pd.DataFrame({s:df[s].map(cnt) for s in sp}); M.insert(0,"HOG",df["HOG"].values)
events=[["chinese_sucker"],["goldfish","crucian_carp"],["barbus_barbus"],["rainbow_trout","atlantic_salmon"]]
wgd_all=[s for ev in events for s in ev]; alls=sp
cherries=[("crucian_carp","goldfish"),("mexican_tetra","red_bellied_piranha"),
 ("atlantic_salmon","rainbow_trout"),("brown_marbled_grouper","giant_grouper"),
 ("copperband_butterflyfish","yellowfin_seabream"),("blue_tilapia","boesemans_rainbowfish"),
 ("common_dab","european_flounder"),("banded_archerfish","barramundi_perch"),
 ("southern_bluefin_tuna","yellowfin_tuna")]
eps=1e-9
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
for thr,mo in [(1.5,2),(2.0,2),(1.5,1.5),(2.0,1.5),(1.5,3),(2.0,3),(3.0,2)]:
    o,ne,test,nm=run(thr,mo)
    res[f"thr{thr}_minocc{mo}"]=o
    if (thr,mo)==(1.5,2):
        cdf=M.loc[(ne==4)&test].copy(); cdf["nonwgd_mean"]=nm[(ne==4)&test].values
        cdf.to_csv("hog_convergent_all4_thr1.5_minocc2.tsv",sep="\t",index=False)
json.dump(res,open("hog_convergence_fair.json","w"),indent=2)
print(json.dumps(res,indent=2))
