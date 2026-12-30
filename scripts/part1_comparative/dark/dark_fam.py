
import pandas as pd, numpy as np, json
R="${AQUAGENAI_WORK_ROOT}/results"; OUT=f"{R}/dark_proteome"
D = pd.read_csv(f"{OUT}/dark_proteins.tsv.gz", sep="\t")
n0 = pd.read_csv(f"{R}/orthofinder/run/output/Results_teleost25/Phylogenetic_Hierarchical_Orthogroups/N0.tsv",
                 sep="\t", dtype=str, na_filter=False)
spcols=[c for c in n0.columns if c not in ("HOG","OG","Gene Tree Parent Clade")]
hog_nsp = {h: sum(1 for c in row if c) for h,row in zip(n0["HOG"], n0[spcols].itertuples(index=False))}

B2 = D[D.tier=="B2_dark_clade"]
g = B2.groupby("hog")
fam = pd.DataFrame({"n_dark_prot":g.size(),
                    "n_dark_species":g.species.nunique(),
                    "median_len":g.length.median()}).reset_index()
fam["hog_total_species"]=fam.hog.map(hog_nsp)
fam["frac_species_dark"]=fam.n_dark_species/fam.hog_total_species
fam=fam.sort_values("n_dark_species",ascending=False)
fam.to_csv(f"{OUT}/dark_families_B2.tsv",sep="\t",index=False)

res={"n_B2_families":int(len(fam)),
 "n_B2_proteins":int(len(B2)),
 "species_dist":{str(k):int(v) for k,v in fam.n_dark_species.value_counts().sort_index().items()},
 "fam_ge5sp":int((fam.n_dark_species>=5).sum()),
 "fam_ge10sp":int((fam.n_dark_species>=10).sum()),
 "fam_ge15sp":int((fam.n_dark_species>=15).sum()),
 "fam_ge20sp":int((fam.n_dark_species>=20).sum()),
 "median_len_ge10":float(fam[fam.n_dark_species>=10].median_len.median()) if (fam.n_dark_species>=10).any() else None,
 "fully_dark_fams":int((fam.frac_species_dark>=0.999).sum()),
 "top20":fam.head(20)[["hog","n_dark_prot","n_dark_species","hog_total_species","median_len"]].to_dict("records")}

A = D[D.tier=="A_rescuable"]
res["A_hogs"]=int(A.hog.nunique())
Bl = D[D.tier=="B_lineage_restricted"]
res["B_hogs"]=int(Bl.hog.nunique())
res["B_by_species"]={k:int(v) for k,v in Bl.species.value_counts().items()}
json.dump(res, open(f"{OUT}/dark_families_summary.json","w"), indent=1)
print(json.dumps(res, indent=1)[:4000], flush=True)
print("DONE")
