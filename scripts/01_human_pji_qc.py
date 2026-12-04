import os  # noqa: F401
from config import ROOT, DATA_DIR  # noqa: F401
#!/usr/bin/env python
"""
Step 01 — Human PJI scRNA (GSE241739 replacement for D4): QC, clustering, state scoring.

Input : six 10x HDF5 files (3 patients x {Blood, Tissue})
Output: results/human_pji/{human_pji_qc.h5ad, qc_summary.csv, composition.csv, *.png}

Runs offline. No network needed.
"""
import os
import sys
import glob
import json

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA_DIR = str(DATA_DIR)                    # user's folder (read-only)
WORK_DIR = str(DATA_DIR / "GSE241739_human")  # extracted PJI_1 / PJI_2
OUT = str(ROOT / "results/human_pji")
os.makedirs(OUT, exist_ok=True)
sc.settings.figdir = OUT
sc.settings.verbosity = 1
RNG = 0

# ---------------------------------------------------------------- load
files = {
    ("PJI_1", "Blood"):  os.path.join(WORK_DIR, "GSM7734667_PJI_1_Blood.h5"),
    ("PJI_1", "Tissue"): os.path.join(WORK_DIR, "GSM7734668_PJI_1_Tissue.h5"),
    ("PJI_2", "Blood"):  os.path.join(WORK_DIR, "GSM7734669_PJI_2_Blood.h5"),
    ("PJI_2", "Tissue"): os.path.join(WORK_DIR, "GSM7734670_PJI_2_Tissue.h5"),
    ("PJI_5", "Blood"):  os.path.join(DATA_DIR, "GSE241739_PJI_5_Blood.h5"),
    ("PJI_5", "Tissue"): os.path.join(DATA_DIR, "GSE241739_PJI_5_Tissue.h5"),
}

adatas = []
for (pt, comp), f in files.items():
    if not os.path.exists(f):
        sys.exit(f"MISSING: {f}")
    a = sc.read_10x_h5(f, gex_only=True)
    a.var_names_make_unique()
    a.obs["patient"] = pt
    a.obs["compartment"] = comp
    a.obs["sample"] = f"{pt}_{comp}"
    a.obs_names = [f"{pt}_{comp}_{b}" for b in a.obs_names]
    print(f"{pt:6} {comp:6} cells={a.n_obs:6d} genes={a.n_vars}")
    adatas.append(a)

adata = ad.concat(adatas, join="outer", label="batch", index_unique=None, fill_value=0)
adata.obs_names_make_unique()
print("combined:", adata.shape)

# ---------------------------------------------------------------- QC
adata.var["mt"] = adata.var_names.str.startswith(("MT-", "mt-"))
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

qc = adata.obs.groupby(["patient", "compartment"], observed=True).agg(
    cells=("n_genes_by_counts", "size"),
    median_genes=("n_genes_by_counts", "median"),
    median_counts=("total_counts", "median"),
    median_pct_mt=("pct_counts_mt", "median"),
).reset_index()
qc.to_csv(os.path.join(OUT, "qc_summary_prefilter.csv"), index=False)
print(qc.to_string(index=False))

# per-sample thresholds are recorded, not shared across datasets (plan 3.1)
adata = adata[adata.obs["n_genes_by_counts"] >= 200].copy()
adata = adata[adata.obs["pct_counts_mt"] <= 20].copy()
sc.pp.filter_genes(adata, min_cells=3)
print("after QC:", adata.shape)

qf = adata.obs.groupby(["patient", "compartment"], observed=True).size().rename("cells_after_qc").reset_index()
qf.to_csv(os.path.join(OUT, "qc_summary_postfilter.csv"), index=False)
print(qf.to_string(index=False))

# ---------------------------------------------------------------- normalise / cluster
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.raw = adata

sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="sample")
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=50, svd_solver="arpack", random_state=RNG)
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=40, random_state=RNG)
sc.tl.leiden(adata, resolution=0.8, random_state=RNG, key_added="leiden")
sc.tl.umap(adata, random_state=RNG)

# ---------------------------------------------------------------- signatures
SIG = {
    "GM_myeloid":  ["S100A8", "S100A9", "S100A12", "FCGR3B", "CXCR2"],
    "L1_suppressive": ["ARG1", "IL10", "TGFB1", "CD274", "LGALS9", "IDO1", "PTGS2"],
    "Exhausted_T": ["HAVCR2", "LAG3", "PDCD1", "TOX", "CTLA4", "TIGIT"],
    "M2_macro":    ["MRC1", "CD163", "IL10", "FOLR2", "TGFB1"],
    "Tcell":       ["CD3D", "CD3E", "TRAC", "IL7R"],
    "B_plasma":    ["MS4A1", "MZB1", "JCHAIN", "IGHG1"],
    "Mono":        ["CD14", "LYZ", "FCN1", "VCAN"],
    "Fibroblast":  ["COL1A1", "COL1A2", "DCN", "PDGFRA"],
    "Endothelial": ["PECAM1", "VWF", "CDH5"],
    "Osteoclast":  ["ACP5", "CTSK", "MMP9", "NFATC1"],
}
for k, genes in SIG.items():
    present = [g for g in genes if g in adata.raw.var_names]
    missing = [g for g in genes if g not in adata.raw.var_names]
    if missing:
        print(f"  [warn] {k}: missing {missing}")
    if len(present) >= 2:
        sc.tl.score_genes(adata, present, score_name=f"score_{k}",
                          use_raw=True, random_state=RNG)

# ---------------------------------------------------------------- outputs
adata.write_h5ad(os.path.join(OUT, "human_pji_qc.h5ad"), compression="gzip")

comp = adata.obs.groupby(["patient", "compartment", "leiden"], observed=True).size().rename("n").reset_index()
comp.to_csv(os.path.join(OUT, "composition.csv"), index=False)

score_cols = [c for c in adata.obs.columns if c.startswith("score_")]
by_s = adata.obs.groupby(["patient", "compartment"], observed=True)[score_cols].mean()
by_s.to_csv(os.path.join(OUT, "signature_by_sample.csv"))
print("\nMean signature scores by sample:")
print(by_s.round(3).to_string())

# tissue vs blood, paired by patient
piv = by_s.reset_index()
rows = []
for s in score_cols:
    t = piv.pivot(index="patient", columns="compartment", values=s)
    if {"Tissue", "Blood"}.issubset(t.columns):
        d = t["Tissue"] - t["Blood"]
        rows.append({"signature": s, "n_patients": len(d),
                     "mean_diff_tissue_minus_blood": d.mean(),
                     "per_patient": ";".join(f"{i}:{v:.3f}" for i, v in d.items())})
pd.DataFrame(rows).to_csv(os.path.join(OUT, "tissue_vs_blood_paired.csv"), index=False)
print("\nTissue - Blood (paired):")
print(pd.DataFrame(rows).to_string(index=False))

# figures
sc.pl.umap(adata, color=["leiden", "compartment", "patient"], ncols=3,
           show=False, save="_overview.png")
sc.pl.umap(adata, color=score_cols, ncols=3, show=False, save="_signatures.png")
sc.pl.violin(adata, ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
             jitter=0.3, multi_panel=True, show=False, save="_qc.png")

json.dump({"n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars),
           "clusters": int(adata.obs["leiden"].nunique())},
          open(os.path.join(OUT, "summary.json"), "w"), indent=2)
print("\nDONE ->", OUT)
