
import pandas as pd, numpy as np, json, glob, os, re, gzip

R   = "${AQUAGENAI_WORK_ROOT}/results"
OUT = f"{R}/dark_proteome"
META = f"{R}/tables/protein_meta/protein_meta_table_v6.tsv.gz"

# ---------- 1. B2 families ----------
fam = pd.read_csv(f"{OUT}/dark_families_B2.tsv", sep="\t")
print("### dark_families_B2 cols:", list(fam.columns))
print("### n rows:", len(fam))
hogcol = [c for c in fam.columns if "hog" in c.lower() or "orthogroup" in c.lower() or c.lower()=="og"][0]
B2_HOGS = set(fam[hogcol].astype(str))
print("### n B2 hogs:", len(B2_HOGS))

# ---------- 2. dark proteins ----------
dp = pd.read_csv(f"{OUT}/dark_proteins.tsv.gz", sep="\t")
print("### dark_proteins cols:", list(dp.columns))
print("### dark_proteins shape:", dp.shape)
tiercol = [c for c in dp.columns if "tier" in c.lower()][0]
print("### tier counts:"); print(dp[tiercol].value_counts().to_string())
pidcol = [c for c in dp.columns if c.lower() in ("protein_id","protein","pid")][0]
hcol2  = [c for c in dp.columns if "hog" in c.lower() or "orthogroup" in c.lower()]
hcol2  = hcol2[0] if hcol2 else None
print("### pid col:", pidcol, "| hog col:", hcol2)

b2 = dp[dp[tiercol].astype(str).str.contains("B2")].copy()
print("### B2 proteins:", len(b2))

# ---------- 3. description columns from meta ----------
hdr = pd.read_csv(META, sep="\t", nrows=0)
cols = list(hdr.columns)
desc_cands = [c for c in cols if re.search(r"desc|product|name|title|defline|header", c, re.I)]
print("### description-like meta cols:", desc_cands)
keep = [c for c in cols if c in ("protein_id","species","length","seq_len","protein_length",
                                 "is_hypothetical_or_uncharacterized")] + desc_cands
keep = list(dict.fromkeys(keep))
print("### keeping:", keep)

want = set(b2[pidcol].astype(str))
chunks = []
for ch in pd.read_csv(META, sep="\t", usecols=keep, chunksize=200000, low_memory=False):
    ch = ch[ch["protein_id"].astype(str).isin(want)]
    if len(ch): chunks.append(ch)
m = pd.concat(chunks) if chunks else pd.DataFrame(columns=keep)
print("### matched in meta:", len(m), "/", len(want))

b2 = b2.merge(m, left_on=pidcol, right_on="protein_id", how="left", suffixes=("","_meta"))
b2.to_csv(f"{OUT}/dark_B2_proteins_annot.tsv", sep="\t", index=False)

# ---------- 4. how many have a real NCBI name ----------
UNCHAR = re.compile(r"uncharacteriz|hypothetical|unnamed|^LOC\d+$|predicted protein|"
                    r"unknown|open reading frame|DUF|protein of unknown function", re.I)
for dc in desc_cands:
    if dc not in b2.columns: continue
    s = b2[dc].astype(str).fillna("")
    nonempty = (s.str.strip()!="") & (s.str.lower()!="nan")
    unch = nonempty & s.str.contains(UNCHAR)
    print(f"### [{dc}] nonempty={nonempty.sum()} ({100*nonempty.mean():.1f}%) "
          f"uncharacterized-like={unch.sum()} ({100*unch.sum()/max(nonempty.sum(),1):.1f}% of nonempty)")
    print("    sample real names:", list(s[nonempty & ~unch].unique()[:8]))

if "is_hypothetical_or_uncharacterized" in b2.columns:
    print("### is_hypothetical flag:", b2["is_hypothetical_or_uncharacterized"].value_counts().to_dict())

# ---------- 5. one representative per family (longest) ----------
lencol = next((c for c in b2.columns if c in ("length","seq_len","protein_length","aa_len")), None)
print("### len col:", lencol)
hk = hcol2 if hcol2 else None
if hk is None:
    n0 = pd.read_csv(f"{R}/orthofinder/run/output/Results_teleost25/Phylogenetic_Hierarchical_Orthogroups/N0.tsv",
                     sep="\t", low_memory=False)
    print("### had to remap from N0 — cols:", list(n0.columns)[:5])
else:
    if lencol:
        reps = b2.sort_values(lencol, ascending=False).groupby(hk, as_index=False).first()
    else:
        reps = b2.groupby(hk, as_index=False).first()
    spcol = next((c for c in reps.columns if c.startswith("species")), None)
    cols_out = [hk, spcol, pidcol] + ([lencol] if lencol else []) + desc_cands
    cols_out = [c for c in dict.fromkeys(cols_out) if c and c in reps.columns]
    reps[cols_out].to_csv(f"{OUT}/dark_B2_representatives.tsv", sep="\t", index=False)
    print("### representatives:", len(reps), "cols:", cols_out)

    # ---------- 6. FASTA of representatives ----------
    faa_dir = f"{R}/proteins_canonical"
    files = glob.glob(f"{faa_dir}/*.fa*")
    print("### canonical faa files:", len(files), files[:3])
    need = {}
    for _, row in reps.iterrows():
        need.setdefault(str(row[spcol]), set()).add(str(row[pidcol]))
    written = 0
    with open(f"{OUT}/dark_B2_representatives.faa", "w") as fo:
        for f in files:
            sp = os.path.basename(f).split(".")[0]
            if sp not in need: continue
            tgt = need[sp]; keepflag = False
            for line in open(f):
                if line.startswith(">"):
                    acc = line[1:].split()[0]
                    keepflag = acc in tgt
                    if keepflag:
                        fo.write(f">{acc} {sp}\n"); written += 1
                elif keepflag:
                    fo.write(line)
    print("### fasta seqs written:", written)

print("### DONE")
