import os  # noqa: F401
from config import ROOT, DATA_DIR  # noqa: F401
#!/usr/bin/env python
"""
Step 04 — Redefine G-MDSC by co-expression (ARG1 AND granulocytic markers),
then localise the co-expressing subpopulation by cluster.

Rationale: a bulk "granulocyte score" (S100A8/9+FCGR3B+CXCR2) is higher in blood
than in infected tissue simply because blood is neutrophil-rich. Suppressive
G-MDSC must be defined by co-expression of ARG1 with granulocytic identity, not
by granulocytic identity alone.

Usage:  python 04_gmdsc_redefine.py pji|boneflap
"""
import os
import sys
import json

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RNG = 0
CFG = {
    "pji": dict(
        h5ad=str(ROOT / "results/human_pji/human_pji_qc.h5ad"),
        out=str(ROOT / "results/gmdsc_pji"),
        group="compartment", tissue="Tissue", blood="Blood",
    ),
    "boneflap": dict(
        h5ad=str(ROOT / "results/bone_flap/bone_flap_qc.h5ad"),
        out=str(ROOT / "results/gmdsc_boneflap"),
        group="site", tissue="BoneFlap", blood="Blood",
    ),
}
name = sys.argv[1] if len(sys.argv) > 1 else "pji"
c = CFG[name]
os.makedirs(c["out"], exist_ok=True)
sc.settings.figdir = c["out"]

adata = sc.read_h5ad(c["h5ad"])
print("loaded", name, adata.shape)

GRAN = ["S100A8", "S100A9", "FCGR3B", "CXCR2", "S100A12"]
MARGINAL = ["CD14", "LYZ", "FCN1", "VCAN"]
SUPP = ["ARG1", "IL1R2", "S100A8", "S100A9"]

def expr(genes):
    g = [x for x in genes if x in adata.raw.var_names]
    m = adata.raw[:, g].X
    m = m.toarray() if hasattr(m, "toarray") else np.asarray(m)
    return pd.DataFrame(m, index=adata.obs_names, columns=g)

E = expr(GRAN + MARGINAL + SUPP)
gran_level = E[[g for g in GRAN if g in E]].mean(1)
cd14_level = E[[g for g in MARGINAL if g in E]].mean(1)
arg1 = E["ARG1"] if "ARG1" in E else pd.Series(0.0, index=E.index)

# --- cell-level co-expression definition -------------------------------
# "detected" = non-zero log-normalised value
gran_pos = gran_level > 0
arg1_pos = arg1 > 0
dual = gran_pos & arg1_pos

# continuous co-expression score: geometric mean of the two (0 if either is 0)
coexp = np.sqrt(np.clip(gran_level, 0, None) * np.clip(arg1, 0, None))

adata.obs["gran_level"] = gran_level.values
adata.obs["arg1_level"] = arg1.values
adata.obs["arg1_pos"] = arg1_pos.values
adata.obs["dual_pos"] = dual.values
adata.obs["gmdcsc_coexp"] = coexp.values

print(f"ARG1 detected in {arg1_pos.sum()} / {adata.n_obs} cells "
      f"({arg1_pos.mean()*100:.2f}%)")
print(f"granulocytic-marker detected in {gran_pos.sum()} cells")
print(f"co-expressing (dual) cells: {dual.sum()} ({dual.mean()*100:.2f}%)")

# --- localisation by cluster -------------------------------------------
loc = adata.obs.groupby("leiden", observed=True).agg(
    n=("dual_pos", "size"),
    pct_arg1=("arg1_pos", "mean"),
    pct_gran=("gran_level", lambda s: (s > 0).mean()),
    pct_dual=("dual_pos", "mean"),
    mean_coexp=("gmdcsc_coexp", "mean"),
    mean_gran=("gran_level", "mean"),
).sort_values("pct_dual", ascending=False)
loc[["pct_arg1", "pct_gran", "pct_dual"]] *= 100
loc.to_csv(os.path.join(c["out"], "cluster_localisation.csv"))
print("\nCluster localisation (top 10 by % dual-positive):")
print(loc.head(10).round(2).to_string())

# --- by sample ----------------------------------------------------------
by_s = adata.obs.groupby(["patient", c["group"]], observed=True).agg(
    n=("dual_pos", "size"),
    n_dual=("dual_pos", "sum"),
    pct_dual=("dual_pos", "mean"),
    pct_arg1=("arg1_pos", "mean"),
    mean_coexp=("gmdcsc_coexp", "mean"),
)
by_s[["pct_dual", "pct_arg1"]] *= 100
by_s.to_csv(os.path.join(c["out"], "by_sample.csv"))
print("\nBy sample:")
print(by_s.round(3).to_string())

rows = []
for col in ["pct_dual", "pct_arg1", "mean_coexp"]:
    t = by_s[col].unstack()
    if {c["tissue"], c["blood"]}.issubset(t.columns):
        d = t[c["tissue"]] - t[c["blood"]]
        rows.append({"metric": col, "n": int(d.notna().sum()),
                     "mean_diff": float(d.mean()),
                     "per_patient": ";".join(f"{i}:{v:.3f}" for i, v in d.dropna().items())})
cmp = pd.DataFrame(rows)
cmp.to_csv(os.path.join(c["out"], "tissue_vs_blood.csv"), index=False)
print("\nTissue - Blood (paired):")
print(cmp.to_string(index=False))

# --- myeloid subclustering ---------------------------------------------
mye = adata[(gran_level > 0) | (cd14_level > 0)].copy()
print("\nmyeloid compartment:", mye.shape)
if mye.n_obs > 500:
    sc.pp.highly_variable_genes(mye, n_top_genes=1500)
    sc.pp.scale(mye, max_value=10)
    sc.tl.pca(mye, n_comps=40, svd_solver="arpack", random_state=RNG)
    sc.pp.neighbors(mye, n_neighbors=15, n_pcs=30, random_state=RNG)
    sc.tl.leiden(mye, resolution=1.0, random_state=RNG, key_added="mye_cl")
    sc.tl.umap(mye, random_state=RNG)
    tab = mye.obs.groupby("mye_cl", observed=True).agg(
        n=("dual_pos", "size"),
        pct_dual=("dual_pos", "mean"),
        pct_arg1=("arg1_pos", "mean"),
        mean_gran=("gran_level", "mean"),
        mean_cd14=("cd14_level", "mean") if "cd14_level" in mye.obs else ("gran_level", "mean"),
    ).sort_values("pct_dual", ascending=False)
    tab["pct_dual"] *= 100
    tab["pct_arg1"] *= 100
    tab.to_csv(os.path.join(c["out"], "myeloid_subclusters.csv"))
    print("\nMyeloid subclusters (by % ARG1+ granulocytic):")
    print(tab.round(2).to_string())

    # composition of each subcluster across tissue/blood
    comp = mye.obs.groupby(["mye_cl", c["group"]], observed=True).size().unstack(fill_value=0)
    comp.to_csv(os.path.join(c["out"], "myeloid_subcluster_composition.csv"))
    sc.pl.umap(mye, color=["mye_cl", "dual_pos", "arg1_level", c["group"]],
               ncols=4, show=False, save="_myeloid.png")
    mye.write_h5ad(os.path.join(c["out"], "myeloid.h5ad"), compression="gzip")

# figure: cluster-level localisation
fig, ax = plt.subplots(figsize=(7, 4))
x = np.arange(len(loc[:15]))
ax.bar(x - 0.2, loc["pct_arg1"].values[:15], width=0.4, label="ARG1+")
ax.bar(x + 0.2, loc["pct_dual"].values[:15], width=0.4, label="ARG1+ granulocytic (G-MDSC)")
ax.set_xticks(x); ax.set_xticklabels(loc.index[:15], rotation=90)
ax.set_ylabel("% of cells in cluster"); ax.legend()
plt.tight_layout(); plt.savefig(os.path.join(c["out"], "cluster_localisation.png"), dpi=160)

json.dump({"dataset": name, "n_cells": int(adata.n_obs),
           "n_arg1_pos": int(arg1_pos.sum()), "n_dual": int(dual.sum()),
           "pct_dual": float(dual.mean() * 100)},
          open(os.path.join(c["out"], "summary.json"), "w"), indent=2)
print("\nDONE ->", c["out"])
