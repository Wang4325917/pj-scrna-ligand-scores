import os  # noqa: F401
from config import ROOT, DATA_DIR  # noqa: F401
#!/usr/bin/env python
"""
Step 14 — Tests demanded by review round 6.

1. do the 1,862 ARG1+ 'granulocytes' co-express monocyte genes? (ambient/doublet check)
2. per-cell differences after matching cells on detected-gene count (library-complexity control)
3. two-class fold-change table (whole tissue vs per cell)

Outputs to results/composition/.
"""
import os
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

H5 = str(ROOT / "results/human_pji/human_pji_qc.h5ad")
OUT = str(ROOT / "results/composition")
os.makedirs(OUT, exist_ok=True)

LIG = ["ARG1", "IL10", "TGFB1", "CD274", "LGALS9", "IDO1", "PTGS2"]
MONO = ["CD14", "LYZ", "FCN1", "VCAN"]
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

# ---------------- 1. monocyte-marker co-expression in the ARG1+ cluster ----------------
my = ad.read_h5ad(str(ROOT / "results/gmdsc_pji/myeloid.h5ad"))
cl6 = my.obs.index[my.obs.mye_cl == "6"]
pos = np.array([list(obs.index).index(i) for i in cl6]) if all(i in set(obs.index) for i in cl6) else None

if pos is not None:
    sub = X[pos, :]
    mono_expr = {g: sub[:, genes.index(g)] for g in MONO if g in genes}
    gran_expr = {g: sub[:, genes.index(g)] for g in GRAN if g in genes}
    rows = []
    for g in MONO:
        if g in mono_expr:
            rows.append({"gene": g, "set": "monocyte", "pct_detected": float((mono_expr[g] > 0).mean() * 100),
                         "mean": float(mono_expr[g].mean())})
    for g in GRAN:
        if g in gran_expr:
            rows.append({"gene": g, "set": "granulocyte", "pct_detected": float((gran_expr[g] > 0).mean() * 100),
                         "mean": float(gran_expr[g].mean())})
    co = pd.DataFrame(rows)
    co.to_csv(os.path.join(OUT, "arg1_cluster_marker_coexpression.csv"), index=False)
    print("\n=== markers inside the 1,862-cell ARG1 cluster ===")
    print(co.round(2).to_string(index=False))

    # comparison: the same markers in monocytes and granulocytes overall
    for ct in ["Mono", "GM_myeloid"]:
        m = (obs.ctype == ct).values
        s = X[m, :]
        rec = {"cell_type": ct, "n": int(m.sum())}
        for g in MONO + GRAN:
            if g in genes: rec[g] = round(float((s[:, genes.index(g)] > 0).mean() * 100), 1)
        print(rec)

# ---------------- 2. complexity-matched per-cell difference ----------------
src = pd.read_csv(str(ROOT / "results/ligand_stratified/ligand_source_all.csv"))
st = src[src.compartment == "Tissue"]
main_src = st.loc[st.groupby("ligand").pct_of_total.idxmax()].set_index("ligand")["ctype"]

ng = obs["n_genes_by_counts"].values.astype(float)
# global quintile bins so tissue and blood are compared within the same complexity stratum
bins = pd.qcut(ng, 5, labels=False, duplicates="drop")
obs["ngbin"] = bins

rows = []
for g in LIG:
    ct = main_src.get(g)
    if ct is None or g not in genes: continue
    v = X[:, genes.index(g)]
    diffs = []
    for pt in obs.patient.unique():
        for b in sorted(pd.unique(obs.ngbin)):
            m_t = (obs.patient == pt) & (obs.compartment == "Tissue") & (obs.ctype == ct) & (obs.ngbin == b)
            m_b = (obs.patient == pt) & (obs.compartment == "Blood") & (obs.ctype == ct) & (obs.ngbin == b)
            if m_t.sum() >= 10 and m_b.sum() >= 10:
                diffs.append(v[m_t].mean() - v[m_b].mean())
    if diffs:
        rows.append({"ligand": g, "source": ct, "n_strata": len(diffs),
                     "diff_complexity_matched": float(np.mean(diffs))})
cm = pd.DataFrame(rows)
cm.to_csv(os.path.join(OUT, "percell_complexity_matched.csv"), index=False)
print("\n=== per-cell, complexity-matched ===")
print(cm.round(4).to_string(index=False))

# ---------------- 3. two-class table ----------------
pc = pd.read_csv(str(ROOT / "results/revision/per_cell_expr_wide.csv"))
pc_mean = pc.groupby(["ligand", "source_ctype"])["diff"].mean().reset_index()
whole = pd.read_csv(str(ROOT / "results/revision/ligand_two_sided_fdr.csv"))
whole = whole[["ligand", "diff_n3"]].rename(columns={"diff_n3": "whole_diff"})
m = whole.merge(pc_mean, on="ligand", how="left")
m["whole_fold"] = np.exp(m.whole_diff)
m["percell_fold"] = np.exp(m["diff"])
m["percell_minus_whole"] = m["diff"] - m.whole_diff
m = m.sort_values("percell_minus_whole", ascending=False)
m.to_csv(os.path.join(OUT, "two_class_table.csv"), index=False)
print("\n=== whole-tissue vs per-cell fold change ===")
print(m.round(3).to_string(index=False))
print("\nDONE ->", OUT)
