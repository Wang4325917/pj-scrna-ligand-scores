import os  # noqa: F401
from config import ROOT, DATA_DIR  # noqa: F401
#!/usr/bin/env python
"""
Step 03 — Human infected bone (GSE249319, craniotomy infection, n=4 patients).
BoneFlap is the only public human *bone* sample set with infection.

Question: do the suppressive states seen in PJI soft tissue (G-MDSC-like,
exhausted T, IL10-high macrophages) also appear inside infected bone, and are
they enriched in bone relative to the patient's own blood?
"""
import os
import glob
import json

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RAW = str(DATA_DIR / "raw_gse249319")
OUT = str(ROOT / "results/bone_flap")
os.makedirs(OUT, exist_ok=True)
sc.settings.figdir = OUT
RNG = 0

if not os.path.isdir(RAW) or not glob.glob(os.path.join(RAW, "*.h5")):
    os.makedirs(RAW, exist_ok=True)
    import tarfile
    with tarfile.open(str(DATA_DIR / "GSE249319_RAW.tar")) as t:
        t.extractall(RAW)

files = sorted(glob.glob(os.path.join(RAW, "*.h5")))
adatas = []
for f in files:
    base = os.path.basename(f).replace("GSM", "").split("_", 1)[1].replace(".h5", "")
    patient, site = base.split("_", 1)
    a = sc.read_10x_h5(f, gex_only=True)
    a.var_names_make_unique()
    a.obs["patient"] = patient
    a.obs["site"] = site
    a.obs["sample"] = base
    a.obs_names = [f"{base}_{b}" for b in a.obs_names]
    adatas.append(a)
    print(f"{base:16} cells={a.n_obs:6d}")

adata = ad.concat(adatas, join="outer", label="batch", index_unique=None, fill_value=0)
adata.obs_names_make_unique()
print("combined:", adata.shape)

adata.var["mt"] = adata.var_names.str.startswith(("MT-", "mt-"))
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)
adata = adata[adata.obs["n_genes_by_counts"] >= 200].copy()
adata = adata[adata.obs["pct_counts_mt"] <= 20].copy()
sc.pp.filter_genes(adata, min_cells=3)
print("after QC:", adata.shape)

sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.raw = adata

SIG = {
    "GM_myeloid":  ["S100A8", "S100A9", "S100A12", "FCGR3B", "CXCR2"],
    "L1_suppressive": ["ARG1", "IL10", "TGFB1", "CD274", "LGALS9", "IDO1", "PTGS2"],
    "Exhausted_T": ["HAVCR2", "LAG3", "PDCD1", "TOX", "CTLA4", "TIGIT"],
    "M2_macro":    ["MRC1", "CD163", "IL10", "FOLR2"],
    "Tcell":       ["CD3D", "CD3E", "TRAC", "IL7R"],
    "Mono":        ["CD14", "LYZ", "FCN1", "VCAN"],
    "B_plasma":    ["MS4A1", "MZB1", "JCHAIN"],
    "Osteoclast":  ["ACP5", "CTSK", "MMP9", "NFATC1"],
    "Osteoblast":  ["RUNX2", "SP7", "COL1A1", "ALPL"],
}
for k, genes in SIG.items():
    present = [g for g in genes if g in adata.raw.var_names]
    if len(present) >= 2:
        sc.tl.score_genes(adata, present, score_name=f"score_{k}", use_raw=True,
                          random_state=RNG)

sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="sample")
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=50, svd_solver="arpack", random_state=RNG)
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=40, random_state=RNG)
sc.tl.leiden(adata, resolution=0.8, random_state=RNG, key_added="leiden")
sc.tl.umap(adata, random_state=RNG)

adata.write_h5ad(os.path.join(OUT, "bone_flap_qc.h5ad"), compression="gzip")

score_cols = [c for c in adata.obs.columns if c.startswith("score_")]
by_s = adata.obs.groupby(["patient", "site"], observed=True)[score_cols].mean()
by_s.to_csv(os.path.join(OUT, "signature_by_site.csv"))
print("\n", by_s.round(3).to_string())

piv = by_s.reset_index()
rows = []
for s in score_cols:
    t = piv.pivot(index="patient", columns="site", values=s)
    if {"BoneFlap", "Blood"}.issubset(t.columns):
        d = t["BoneFlap"] - t["Blood"]
        rows.append({"signature": s, "n_patients": int(d.notna().sum()),
                     "mean_bone_minus_blood": float(d.mean()),
                     "per_patient": ";".join(f"{i}:{v:.3f}" for i, v in d.dropna().items())})
pd.DataFrame(rows).to_csv(os.path.join(OUT, "bone_vs_blood_paired.csv"), index=False)
print("\nBoneFlap - Blood (paired):")
print(pd.DataFrame(rows).to_string(index=False))

comp = adata.obs.groupby(["patient", "site", "leiden"], observed=True).size().rename("n").reset_index()
comp.to_csv(os.path.join(OUT, "composition.csv"), index=False)

sc.pl.umap(adata, color=["leiden", "site", "patient"], ncols=3, show=False, save="_overview.png")
sc.pl.umap(adata, color=score_cols, ncols=3, show=False, save="_signatures.png")

json.dump({"n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars),
           "clusters": int(adata.obs["leiden"].nunique()), "samples": len(files)},
          open(os.path.join(OUT, "summary.json"), "w"), indent=2)
print("\nDONE")
