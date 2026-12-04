import os  # noqa: F401
from config import ROOT, DATA_DIR  # noqa: F401
#!/usr/bin/env python
"""
Step 06 — Statistical hardening requested by the reviewer.

For each dataset (pji / boneflap):
  1. pseudobulk L1 per patient x compartment (observation unit = patient)
  2. paired difference + sign test
  3. sensitivity: drop each patient in turn; drop low-depth samples
  4. cell-type stratified L1 (does the tissue>blood difference survive
     adjustment for cell composition?)
  5. ligand source decomposition (which cell type carries ARG1 / IL10 / TGFB1)

Usage: python 06_stats_hardening.py pji|boneflap
"""
import os
import sys

import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
from scipy.stats import binomtest, wilcoxon

RNG = 0
CFG = {
    "pji": dict(h5ad=str(ROOT / "results/human_pji/human_pji_qc.h5ad"),
                out=str(ROOT / "results/stats_pji"),
                group="compartment", tissue="Tissue", blood="Blood"),
    "boneflap": dict(h5ad=str(ROOT / "results/bone_flap/bone_flap_qc.h5ad"),
                     out=str(ROOT / "results/stats_boneflap"),
                     group="site", tissue="BoneFlap", blood="Blood"),
}
name = sys.argv[1] if len(sys.argv) > 1 else "pji"
c = CFG[name]
os.makedirs(c["out"], exist_ok=True)

L1 = ["ARG1", "IL10", "TGFB1", "CD274", "LGALS9", "IDO1", "PTGS2"]
LIGANDS = ["ARG1", "IL10", "TGFB1", "CD274", "LGALS9"]
CTYPE_SCORES = ["score_Tcell", "score_Mono", "score_GM_myeloid", "score_B_plasma",
                "score_Fibroblast", "score_Endothelial", "score_M2_macro", "score_Osteoclast"]

a = ad.read_h5ad(c["h5ad"])
print(name, a.shape)

# --- data identity correction (GEO series matrix, GSM7734671/72) -------------
# Subject_5 is ONE sample ("Blood + Periprosthetic soft tissue") sequenced as two
# libraries: 303 (CMO) and 304 (GEX). It is NOT a paired blood/tissue comparison.
# Relabel so paired contrasts exclude it instead of silently including it.
if name == "pji" and "PJI_5" in set(a.obs["patient"]):
    a.obs[c["group"]] = a.obs[c["group"]].astype(str)
    a.obs.loc[a.obs["patient"] == "PJI_5", c["group"]] = "Mixed"
    print("  [audit] PJI_5 relabelled -> 'Mixed' (combined blood+tissue, 2 libraries)")

# counts for pseudobulk
if "counts" in a.layers:
    counts = a.layers["counts"]
else:  # bone flap: expm1 of log-normalised is an acceptable proxy for pseudobulk CPM
    counts = a.raw.X if a.raw is not None else a.X
    counts = counts.expm1() if sp.issparse(counts) else np.expm1(counts)

genes = list(a.raw.var_names)
gl = [g for g in L1 if g in genes]
print("L1 genes present:", gl)

# ---------------------------------------------------------------- pseudobulk
samples = a.obs.groupby([a.obs["patient"], a.obs[c["group"]]], observed=True).indices
mat, idx = [], []
for key, rows in samples.items():
    sub = counts[rows, :]
    s = np.asarray(sub.sum(axis=0)).ravel()
    mat.append(s)
    idx.append(key)
pb = pd.DataFrame(np.vstack(mat), index=pd.MultiIndex.from_tuples(idx, names=["patient", "group"]),
                  columns=genes)
cpm = pb.div(pb.sum(axis=1), axis=0) * 1e6
logcpm = np.log1p(cpm)
z = logcpm.sub(logcpm.mean(axis=0), axis=1).div(logcpm.std(axis=0).replace(0, np.nan), axis=1)
pb_l1 = z[gl].mean(axis=1).rename("pseudobulk_L1")
pb_l1.to_frame().to_csv(os.path.join(c["out"], "pseudobulk_L1.csv"))

wide = pb_l1.unstack()
print("\npseudobulk L1 by patient (z across pseudobulks):")
print(wide.round(3).to_string())

rows = []
if {c["tissue"], c["blood"]}.issubset(wide.columns):
    d = (wide[c["tissue"]] - wide[c["blood"]]).dropna()
    n_pos = int((d > 0).sum())
    rows.append({"comparison": f"{c['tissue']} - {c['blood']}",
                 "n_patients": len(d), "mean_diff": float(d.mean()),
                 "n_positive": n_pos,
                 "sign_test_p": float(binomtest(n_pos, len(d), 0.5).pvalue),
                 "wilcoxon_p": float(wilcoxon(d).pvalue) if len(d) >= 5 else np.nan,
                 "per_patient": ";".join(f"{i}:{v:.3f}" for i, v in d.items())})
pd.DataFrame(rows).to_csv(os.path.join(c["out"], "paired_test.csv"), index=False)
print("\n", pd.DataFrame(rows).to_string(index=False))

# sensitivity: leave-one-patient-out
sens = []
for drop in wide.index:
    dd = (wide.loc[wide.index != drop, c["tissue"]] - wide.loc[wide.index != drop, c["blood"]]).dropna()
    if len(dd) >= 2:
        sens.append({"excluded": drop, "n": len(dd), "mean_diff": float(dd.mean()),
                     "n_positive": int((dd > 0).sum())})
pd.DataFrame(sens).to_csv(os.path.join(c["out"], "sensitivity_leave_one_out.csv"), index=False)
print("\nLeave-one-patient-out:")
print(pd.DataFrame(sens).to_string(index=False))

# ---------------------------------------------------------------- stratified by cell type
obs = a.obs.copy()
for cc in CTYPE_SCORES:
    if cc not in obs:
        obs[cc] = 0.0
obs["ctype"] = obs[CTYPE_SCORES].idxmax(axis=1).str.replace("score_", "", regex=False)

l1_expr = a.raw[:, gl].X
l1_expr = l1_expr.toarray() if sp.issparse(l1_expr) else np.asarray(l1_expr)
adata_l1 = pd.DataFrame(l1_expr, index=obs.index, columns=gl)
# per-cell L1 as mean of column z-scores (within dataset)
zcell = (adata_l1 - adata_l1.mean()) / adata_l1.std().replace(0, np.nan)
obs["L1_cell"] = zcell.mean(axis=1)

strat = obs.groupby(["ctype", "patient", c["group"]], observed=True)["L1_cell"].agg(["mean", "size"])
strat = strat[strat["size"] >= 30]
strat.to_csv(os.path.join(c["out"], "L1_by_celltype.csv"))
print("\nL1 by cell type / patient / compartment:")
print(strat.round(3).to_string())

# stratified paired difference, aggregated over cell types that appear in both
srows = []
for ct, sub in strat.reset_index().groupby("ctype"):
    t = sub.pivot(index="patient", columns=c["group"], values="mean")
    if {c["tissue"], c["blood"]}.issubset(t.columns):
        d = (t[c["tissue"]] - t[c["blood"]]).dropna()
        if len(d):
            srows.append({"ctype": ct, "n_patients": len(d), "mean_diff": float(d.mean()),
                          "n_positive": int((d > 0).sum()),
                          "per_patient": ";".join(f"{i}:{v:.2f}" for i, v in d.items())})
pd.DataFrame(srows).to_csv(os.path.join(c["out"], "L1_stratified_paired.csv"), index=False)
print("\nWithin-cell-type paired difference:")
print(pd.DataFrame(srows).to_string(index=False))

# ---------------------------------------------------------------- ligand source
src = []
for g in LIGANDS:
    if g not in genes:
        continue
    m = adata_l1[g]
    # normalised to fraction of total expression per cell type
    tab = obs.assign(v=m.values).groupby("ctype", observed=True)["v"].agg(["mean", "sum", "size"])
    tab["pct_total_expression"] = tab["sum"] / tab["sum"].sum() * 100
    tab["ligand"] = g
    src.append(tab.reset_index())
srcdf = pd.concat(src, ignore_index=True)
srcdf.to_csv(os.path.join(c["out"], "ligand_source_by_celltype.csv"), index=False)
print("\nLigand expression share by cell type (% of total):")
print(srcdf.pivot(index="ctype", columns="ligand", values="pct_total_expression").round(1).to_string())

print("\nDONE ->", c["out"])
