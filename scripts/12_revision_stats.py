import os  # noqa: F401
from config import ROOT, DATA_DIR  # noqa: F401
#!/usr/bin/env python
"""
Step 12 — Analyses demanded by peer review.

1. two-sided empirical P and BH-FDR across the 7 ligands
2. per-cell expression WITHIN the main source cell type (abundance vs regulation)
3. depth matching applied to the primary pair as well
4. ARG1 dual-positive definition requiring >=2 granulocytic markers (sensitivity)
5. mye_cl6 sub-clustering (PMN-MDSC heterogeneity check)

Outputs CSVs + Figures 1-4.
"""
import os
import sys

import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RNG = 0
NPERM = 1000
H5 = str(ROOT / "results/human_pji/human_pji_qc.h5ad")
OUT = str(ROOT / "results/revision")
os.makedirs(OUT, exist_ok=True)

LIG = ["ARG1", "IL10", "TGFB1", "CD274", "LGALS9", "IDO1", "PTGS2"]
GRAN = ["S100A8", "S100A9", "FCGR3B", "CXCR2", "S100A12"]
CT = ["score_Tcell", "score_Mono", "score_GM_myeloid", "score_B_plasma",
      "score_M2_macro", "score_Osteoclast", "score_Fibroblast", "score_Endothelial"]

a = ad.read_h5ad(H5)
obs = a.obs.copy()
genes = list(a.raw.var_names)
X = a.raw.X
X = X.toarray() if sp.issparse(X) else np.asarray(X, dtype=float)
for c in CT:
    if c not in obs: obs[c] = 0.0
obs["ctype"] = obs[CT].idxmax(axis=1).str.replace("score_", "", regex=False)
print("loaded", a.shape)

def pb(mask):
    pos = np.where(mask)[0]; sub = obs.iloc[pos]
    g = sub.groupby([sub.patient, sub.compartment], observed=True).indices
    rows, idx = [], []
    for (pt, grp), ii in g.items():
        rows.append(X[pos[ii], :].sum(0)); idx.append((pt, grp))
    d = pd.DataFrame(np.vstack(rows), index=pd.MultiIndex.from_tuples(idx, names=["patient", "comp"]),
                     columns=genes)
    return np.log1p(d.div(d.sum(1), axis=0) * 1e6)

pbdf = pb(np.ones(len(obs), bool))

def paired(gene, df, pts=None):
    w = df[gene].unstack()
    if "Tissue" not in w or "Blood" not in w: return np.nan, 0
    d = w["Tissue"] - w["Blood"]
    if pts: d = d.loc[[p for p in pts if p in d.index]]
    d = d.dropna()
    return (float(d.mean()) if len(d) else np.nan), int((d > 0).sum())

# ---------------- 1. two-sided P + BH ----------------
gm = pd.Series(X.mean(0), index=genes)
dec = pd.qcut(gm.rank(method="first"), 10, labels=False)
mem = {b: dec[dec == b].index.tolist() for b in range(10)}
rng = np.random.default_rng(RNG)
rows = []
for g in LIG:
    obs2, npos = paired(g, pbdf, ["PJI_1", "PJI_2"])
    b = dec[g]
    null = np.array([paired(rng.choice(mem[b]), pbdf, ["PJI_1", "PJI_2"])[0] for _ in range(NPERM)])
    null = null[~np.isnan(null)]
    up = (np.sum(null >= obs2) + 1) / (len(null) + 1)
    lo = (np.sum(null <= obs2) + 1) / (len(null) + 1)
    p2 = min(1.0, 2 * min(up, lo))
    z = (obs2 - null.mean()) / null.std(ddof=1)
    obs3, npos3 = paired(g, pbdf)
    rows.append({"ligand": g, "diff_n2": obs2, "pos_n2": f"{npos}/2", "z": z,
                 "p_upper": up, "p_two_sided": p2, "diff_n3": obs3, "pos_n3": f"{npos3}/3",
                 "null_mean": null.mean(), "null_sd": null.std(ddof=1)})
res = pd.DataFrame(rows).sort_values("p_two_sided")
res["q_BH"] = (res.p_two_sided * len(res) / np.arange(1, len(res) + 1)).cummin().clip(upper=1)
res.to_csv(os.path.join(OUT, "ligand_two_sided_fdr.csv"), index=False)
print("\n=== two-sided P + BH ===")
print(res.round(3).to_string(index=False))

# ---------------- 2. per-cell expression within source type ----------------
src = pd.read_csv(str(ROOT / "results/ligand_stratified/ligand_source_all.csv"))
src_t = src[src.compartment == "Tissue"]
main_src = src_t.loc[src_t.groupby("ligand").pct_of_total.idxmax()].set_index("ligand")["ctype"]
percell = []
for g in LIG:
    ct = main_src.get(g)
    if ct is None or ct not in set(obs.ctype): continue
    v = X[:, genes.index(g)]
    for (pt, grp), ii in obs.groupby(["patient", "compartment"], observed=True).indices.items():
        sel = ii[obs.ctype.values[ii] == ct]
        if len(sel) >= 20:
            percell.append({"ligand": g, "source_ctype": ct, "patient": pt,
                            "compartment": grp, "n_source_cells": len(sel),
                            "mean_expr": float(v[sel].mean())})
pc = pd.DataFrame(percell)
pc.to_csv(os.path.join(OUT, "per_cell_expr_in_source.csv"), index=False)
piv = pc.pivot_table(index=["ligand", "source_ctype", "patient"], columns="compartment",
                     values="mean_expr").reset_index()
piv["diff"] = piv.get("Tissue", np.nan) - piv.get("Blood", np.nan)
print("\n=== per-cell expression within main source cell type ===")
print(piv.round(3).to_string(index=False))
piv.to_csv(os.path.join(OUT, "per_cell_expr_wide.csv"), index=False)

# ---------------- 3. depth matching for ALL samples ----------------
counts = a.layers["counts"] if "counts" in a.layers else None
if counts is not None:
    C = counts.tocsr()
    tot = np.asarray(C.sum(1)).ravel()
    target = np.median(tot)
    X2 = X.copy()
    rng2 = np.random.default_rng(RNG)
    for i in range(len(tot)):
        if tot[i] > target:
            pthin = target / tot[i]
            row = C[i, :].toarray().ravel()
            row = rng2.binomial(row.astype(int), pthin).astype(float)
            s = row.sum()
            if s > 0: X2[i, :] = np.log1p(row / s * 1e4)
    X_orig = X; X = X2
    pb2 = pb(np.ones(len(obs), bool))
    dm = []
    for g in LIG:
        d0, _ = paired(g, pbdf, ["PJI_1", "PJI_2"])
        d1, _ = paired(g, pb2, ["PJI_1", "PJI_2"])
        dm.append({"ligand": g, "diff_original": d0, "diff_depth_matched": d1})
    X = X_orig
    pd.DataFrame(dm).to_csv(os.path.join(OUT, "depth_matching_primary.csv"), index=False)
    print("\n=== depth matching, primary pair ===")
    print(pd.DataFrame(dm).round(3).to_string(index=False))

# ---------------- 4. ARG1 dual with >=2 markers ----------------
arg1 = X[:, genes.index("ARG1")]
gmat = np.column_stack([(X[:, genes.index(g)] > 0) for g in GRAN if g in genes])
n_gran = gmat.sum(1)
for k in [1, 2, 3]:
    dual = (arg1 > 0) & (n_gran >= k)
    tab = pd.DataFrame({"patient": obs.patient.values, "comp": obs.compartment.values,
                        "dual": dual}).groupby(["patient", "comp"]).dual.agg(["size", "sum"])
    tab["pct"] = (tab["sum"] / tab["size"] * 100).round(2)
    print(f"\n=== ARG1 + >={k} granulocyte markers ===")
    print(tab.to_string())
    tab.to_csv(os.path.join(OUT, f"arg1_dual_ge{k}.csv"))

# ---------------- 5. mye_cl6 subclustering ----------------
if os.path.exists(str(ROOT / "results/gmdsc_pji/myeloid.h5ad")):
    my = ad.read_h5ad(str(ROOT / "results/gmdsc_pji/myeloid.h5ad"))
    sub = my[my.obs.mye_cl == "6"].copy()
    print("\nmye_cl6 cells:", sub.shape)
    if sub.n_obs > 200:
        import scanpy as sc
        sc.pp.highly_variable_genes(sub, n_top_genes=800)
        sc.pp.scale(sub, max_value=10)
        sc.tl.pca(sub, n_comps=20, svd_solver="arpack", random_state=RNG)
        sc.pp.neighbors(sub, n_neighbors=15, n_pcs=15, random_state=RNG)
        sc.tl.leiden(sub, resolution=0.5, random_state=RNG, key_added="sub")
        tab = sub.obs.groupby("sub").agg(n=("sub", "size"),
              arg1=("arg1_level", "mean"), coexp=("gmdcsc_coexp", "mean"))
        tab.to_csv(os.path.join(OUT, "mye6_subclusters.csv"))
        print(tab.round(3).to_string())

print("\nDONE ->", OUT)
