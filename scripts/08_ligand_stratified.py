import os  # noqa: F401
from config import ROOT, DATA_DIR  # noqa: F401
#!/usr/bin/env python
"""
Step 08 — Ligand-stratified analysis (reviewer round 3).

1. per-ligand paired difference (pseudobulk), n=2 (GEX-matched) and n=3
2. per-ligand expression-matched null -> z / empirical p
3. ligand source decomposition for ALL ligands, split tissue vs blood
4. T-cell abundance table (cells + %)
5. PJI_5 depth-matched sensitivity

Usage: python 08_ligand_stratified.py
"""
import os
import sys

import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

RNG = 0
NPERM = 1000
H5 = str(ROOT / "results/human_pji/human_pji_qc.h5ad")
OUT = str(ROOT / "results/ligand_stratified")
os.makedirs(OUT, exist_ok=True)

LIGANDS = ["ARG1", "IL10", "TGFB1", "CD274", "LGALS9", "IDO1", "PTGS2"]
CTYPE = ["score_Tcell", "score_Mono", "score_GM_myeloid", "score_B_plasma",
         "score_M2_macro", "score_Osteoclast", "score_Fibroblast", "score_Endothelial"]

a = ad.read_h5ad(H5)
obs = a.obs.copy()
print("loaded", a.shape)

genes = list(a.raw.var_names)
X = a.raw.X
X = X.toarray() if sp.issparse(X) else np.asarray(X, dtype=float)

# coarse cell type
for c in CTYPE:
    if c not in obs:
        obs[c] = 0.0
obs["ctype"] = obs[CTYPE].idxmax(axis=1).str.replace("score_", "", regex=False)

# ---------------------------------------------------------------- pseudobulk
def pseudobulk(mask):
    pos = np.where(mask)[0]
    sub = obs.iloc[pos]
    groups = sub.groupby([sub["patient"], sub["compartment"]], observed=True).indices
    rows, idx = [], []
    for (pt, grp), ii in groups.items():
        v = X[pos[ii], :].sum(axis=0)
        rows.append(v); idx.append((pt, grp))
    pb = pd.DataFrame(np.vstack(rows), index=pd.MultiIndex.from_tuples(idx, names=["patient", "comp"]),
                      columns=genes)
    cpm = pb.div(pb.sum(axis=1), axis=0) * 1e6
    return np.log1p(cpm)

pb = pseudobulk(np.ones(len(obs), dtype=bool))
print("pseudobulk:", pb.shape)

def paired(gene, pbdf, patients=None):
    w = pbdf[gene].unstack()
    if "Tissue" not in w.columns or "Blood" not in w.columns:
        return np.nan, 0, None
    d = (w["Tissue"] - w["Blood"])
    if patients is not None:
        d = d.loc[[p for p in patients if p in d.index]]
    d = d.dropna()
    return (float(d.mean()) if len(d) else np.nan), int((d > 0).sum()), d

# expression-matched null (1 gene)
gene_mean = pd.Series(X.mean(axis=0), index=genes)
dec = pd.qcut(gene_mean.rank(method="first"), 10, labels=False)
members = {b: dec[dec == b].index.tolist() for b in range(10)}
rng = np.random.default_rng(RNG)

rows = []
for g in LIGANDS:
    if g not in pb.columns:
        continue
    obs2, npos2, d2 = paired(g, pb, ["PJI_1", "PJI_2"])
    obs3, npos3, d3 = paired(g, pb)
    b = dec[g]
    null = np.array([paired(rng.choice(members[b]), pb, ["PJI_1", "PJI_2"])[0] for _ in range(NPERM)])
    null = null[~np.isnan(null)]
    z = (obs2 - null.mean()) / null.std(ddof=1) if len(null) > 50 else np.nan
    p = (np.sum(null >= obs2) + 1) / (len(null) + 1) if len(null) > 50 else np.nan
    rows.append({"ligand": g, "n2_diff": obs2, "n2_pos": f"{npos2}/2",
                 "n3_diff": obs3, "n3_pos": f"{npos3}/3",
                 "null_mean": null.mean(), "z_vs_matched_null": z, "empirical_p": p})
res = pd.DataFrame(rows)
res.to_csv(os.path.join(OUT, "ligand_stratified.csv"), index=False)
print("\n=== ligand-stratified (n=2 primary) ===")
print(res.round(3).to_string(index=False))

# ---------------------------------------------------------------- ligand source
src = []
for g in LIGANDS:
    if g not in genes:
        continue
    v = X[:, genes.index(g)]
    for comp in ["Tissue", "Blood"]:
        m = (obs["compartment"] == comp).values
        if m.sum() == 0:
            continue
        tab = pd.DataFrame({"ctype": obs["ctype"].values[m], "v": v[m]}).groupby("ctype")["v"].agg(["sum", "size"])
        tab["pct_of_total"] = tab["sum"] / tab["sum"].sum() * 100
        tab = tab.reset_index()
        tab["ligand"] = g; tab["compartment"] = comp
        src.append(tab)
srcdf = pd.concat(src, ignore_index=True)
srcdf.to_csv(os.path.join(OUT, "ligand_source_all.csv"), index=False)
print("\n=== ligand source (% of total expression, Tissue) ===")
print(srcdf[srcdf.compartment == "Tissue"].pivot(index="ctype", columns="ligand",
      values="pct_of_total").round(1).to_string())

# ---------------------------------------------------------------- T cell abundance
tt = obs.groupby(["patient", "compartment"], observed=True).agg(
    n_cells=("score_Tcell", "size")).reset_index()
tmp = obs.assign(isT=(obs["ctype"] == "Tcell"))
tt = tmp.groupby(["patient", "compartment"], observed=True).agg(
    n_cells=("ctype", "size"), n_T=("isT", "sum")).reset_index()
tt["pct_T"] = (tt["n_T"] / tt["n_cells"] * 100).round(2)
tt.to_csv(os.path.join(OUT, "Tcell_abundance.csv"), index=False)
print("\n=== T-cell abundance ===")
print(tt.to_string(index=False))

# ---------------------------------------------------------------- depth matching
# thin PJI_5 counts so its median UMI matches the PJI_1/PJI_2 median
counts = a.layers["counts"] if "counts" in a.layers else None
if counts is not None:
    tot = np.asarray(counts.sum(axis=1)).ravel()
    ref = np.median(tot[(obs.patient.isin(["PJI_1", "PJI_2"])).values])
    print(f"\ndepth matching: reference median UMI = {ref:.0f}")
    idx5 = np.where(obs.patient.values == "PJI_5")[0]
    cur = np.median(tot[idx5])
    print(f"PJI_5 median UMI = {cur:.0f} -> thinning factor {ref/cur:.2f}")
    Xth = X.copy()
    rng2 = np.random.default_rng(RNG)
    pthin = min(1.0, ref / cur)
    # thin raw counts then renormalise to 1e4 and log1p (approximate depth matching)
    C = counts.tocsr()
    for i in idx5:
        row = C[i, :].toarray().ravel()
        row = rng2.binomial(row.astype(int), pthin).astype(float)
        s = row.sum()
        if s > 0:
            Xth[i, :] = np.log1p(row / s * 1e4)
    X_orig = X.copy()
    X = Xth
    pb2 = pseudobulk(np.ones(len(obs), dtype=bool))
    obs3b, npos3b, _ = paired("ARG1", pb2)
    L1_th = [paired(g, pb2)[0] for g in LIGANDS if g in pb2.columns]
    X = X_orig
    L1_or = [paired(g, pb)[0] for g in LIGANDS if g in pb.columns]
    dm = pd.DataFrame({"ligand": [g for g in LIGANDS if g in pb.columns],
                       "diff_original": L1_or, "diff_depth_matched": L1_th})
    dm.to_csv(os.path.join(OUT, "depth_matched.csv"), index=False)
    print(dm.round(3).to_string(index=False))

print("\nDONE ->", OUT)
