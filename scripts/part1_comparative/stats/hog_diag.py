#!/usr/bin/env python
import pandas as pd, numpy as np, sys
N0="${AQUAGENAI_WORK_ROOT}/results/orthofinder/run/output/Results_teleost25/Phylogenetic_Hierarchical_Orthogroups/N0.tsv"
df=pd.read_csv(N0,sep="\t",dtype=str)
meta=["HOG","OG","Gene Tree Parent Clade"]
sp=[c for c in df.columns if c not in meta]
print("n_species_cols",len(sp))
print("species:",sorted(sp))
# spot-check raw cells
sub=df[sp].head(3).to_dict("records")
print("SAMPLE CELLS (first HOG, 3 species):")
for s in sp[:3]:
    print(" ",s,"=>",repr(df[s].iloc[0]))
def cnt(x):
    if pd.isna(x) or x=="":return 0
    return x.count(",")+1
M=pd.DataFrame({s:df[s].map(cnt) for s in sp})
# verify event + cherry species names all present
events=["chinese_sucker","goldfish","crucian_carp","barbus_barbus","rainbow_trout","atlantic_salmon"]
cherries=["crucian_carp","goldfish","mexican_tetra","red_bellied_piranha","atlantic_salmon","rainbow_trout",
 "brown_marbled_grouper","giant_grouper","copperband_butterflyfish","yellowfin_seabream","blue_tilapia",
 "boesemans_rainbowfish","common_dab","european_flounder","banded_archerfish","barramundi_perch",
 "southern_bluefin_tuna","yellowfin_tuna","spotted_gar"]
missing=[s for s in set(events+cherries) if s not in sp]
print("MISSING event/cherry species in columns:",missing)
# nonwgd mean distribution (18 diploid non-outgroup)
wgd=["chinese_sucker","goldfish","crucian_carp","barbus_barbus","rainbow_trout","atlantic_salmon"]
non=[s for s in sp if s not in wgd and s!="spotted_gar"]
print("n_nonwgd",len(non))
nm=M[non].mean(axis=1)
print("nonwgd_mean quantiles:",{q:round(float(nm.quantile(q)),3) for q in (0.5,0.9,0.95,0.99,1.0)})
for mo in (1,2,3,5,10):
    print(f"  testable(nonwgd_mean>={mo}) = {int((nm>=mo).sum())}")
print("max per-HOG count any species:",int(M[sp].values.max()))
print("HOGs with a nonwgd_mean>=2:",int((nm>=2).sum()))
print("total_genes_per_species (sanity):",{s:int(M[s].sum()) for s in ["barbus_barbus","rainbow_trout","chinese_sucker","spotted_gar"]})
