import os  # noqa: F401
from config import ROOT, DATA_DIR  # noqa: F401
#!/usr/bin/env python
"""
Step 07 — Signature permutation null + leave-one-ligand-out.

Reviewer's priority #1 and #2:
  - is the L1 tissue-vs-blood difference better than a random gene set of the
    same size and expression level?
  - does the result survive dropping individual ligands / patients?

Statistic: pseudobulk paired difference (tissue - blood), averaged over patients.
Null: 1,000 random gene sets, each gene sampled from the SAME expression decile
      as the corresponding real gene (expression-matched).

Usage: python 07_signature_null.py pji|boneflap [--exclude PATIENT]
"""
import os
import sys

import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp

RNG = 0
NPERM = 1000

CFG = {
    "pji": dict(h5ad=str(ROOT / "results/human_pji/human_pji_qc.h5ad"),
                out=str(ROOT / "results/null_pji"),
                group="compartment", tissue="Tissue", blood="Blood"),
    "boneflap": dict(h5ad=str(ROOT / "results/bone_flap/bone_flap_qc.h5ad"),
                     out=str(ROOT / "results/null_boneflap"),
                     group="site", tissue="BoneFlap", blood="Blood"),
}
name = sys.argv[1] if len(sys.argv) > 1 else "pji"
exclude = None
if "--exclude" in sys.argv:
    exclude = sys.argv[sys.argv.index("--exclude") + 1]
c = CFG[name]
outdir = c["out"] + (f"_excl_{exclude}" if exclude else "")
os.makedirs(outdir, exist_ok=True)

L1 = ["ARG1", "IL10", "TGFB1", "CD274", "LGALS9", "IDO1", "PTGS2"]
TCELL = ["CD3D", "CD3E", "TRAC", "IL7R", "CD2"]
GMSIG = ["S100A8", "S100A9", "S100A12", "FCGR3B", "CXCR2"]

a = ad.read_h5ad(c["h5ad"])
if exclude:
    a = a[a.obs["patient"] != exclude].copy()
print(name, "excluded:", exclude, "->", a.shape)

genes_all = list(a.raw.var_names)
X = a.raw.X
X = X.toarray() if sp.issparse(X) else np.asarray(X, dtype=float)
gene_mean = pd.Series(X.mean(axis=0), index=genes_all)
gene_det = pd.Series((X > 0).mean(axis=0), index=genes_all)

# pseudobulk per patient x group, from log-normalised values (already log1p)
obs = a.obs
groups = obs.groupby([obs["patient"], obs[c["group"]]], observed=True).indices
pb = {}
for (pt, grp), rows in groups.items():
    pb[(pt, grp)] = X[rows, :].mean(axis=0)
pb = pd.DataFrame(pb, index=genes_all).T
print("pseudobulk samples:", pb.shape)

def paired_stat(genes):
    g = [x for x in genes if x in pb.columns]
    if not g:
        return np.nan
    val = pb[g].mean(axis=1)          # signature score per pseudobulk
    w = val.unstack()
    if c["tissue"] not in w.columns or c["blood"] not in w.columns:
        return np.nan
    d = (w[c["tissue"]] - w[c["blood"]]).dropna()
    return float(d.mean()) if len(d) else np.nan

# expression bins for matching
dec = pd.qcut(gene_mean.rank(method="first"), 10, labels=False)
bin_members = {b: dec[dec == b].index.tolist() for b in range(10)}

def null_dist(sig, n=NPERM, seed=RNG):
    rng = np.random.default_rng(seed)
    real = [g for g in sig if g in dec.index]
    bins = [dec[g] for g in real]
    out = np.empty(n)
    for i in range(n):
        pick = [rng.choice(bin_members[b]) for b in bins]
        out[i] = paired_stat(pick)
    return out

results = []
for label, sig in [("L1", L1), ("Tcell", TCELL), ("GM", GMSIG)]:
    obs_stat = paired_stat(sig)
    null = null_dist(sig)
    null = null[~np.isnan(null)]
    if len(null) < 50 or np.isnan(obs_stat):
        print(f"{label}: insufficient null ({len(null)})"); continue
    z = (obs_stat - null.mean()) / null.std(ddof=1)
    p = (np.sum(null >= obs_stat) + 1) / (len(null) + 1)
    results.append({"signature": label, "n_genes": len([g for g in sig if g in pb.columns]),
                    "obs_paired_diff": obs_stat, "null_mean": float(null.mean()),
                    "null_sd": float(null.std(ddof=1)), "z": float(z),
                    "empirical_p": float(p), "n_perm": len(null)})
    print(f"{label:6s} obs={obs_stat:+.4f}  null={null.mean():+.4f}±{null.std(ddof=1):.4f}  z={z:+.2f}  p={p:.3f}")

pd.DataFrame(results).to_csv(os.path.join(outdir, "signature_null.csv"), index=False)

# ---------------- leave-one-ligand-out ----------------
loo = []
for drop in L1:
    sub = [g for g in L1 if g != drop]
    loo.append({"dropped": drop, "n_genes": len(sub),
                "paired_diff": paired_stat(sub)})
loo.append({"dropped": "(none)", "n_genes": len(L1), "paired_diff": paired_stat(L1)})
loo = pd.DataFrame(loo)
loo.to_csv(os.path.join(outdir, "leave_one_ligand_out.csv"), index=False)
print("\nLeave-one-ligand-out:")
print(loo.round(4).to_string(index=False))

# ---------------- per-ligand contribution ----------------
per = []
for g in L1:
    if g in pb.columns:
        w = pb[g].unstack()
        if {c["tissue"], c["blood"]}.issubset(w.columns):
            d = (w[c["tissue"]] - w[c["blood"]]).dropna()
            per.append({"ligand": g, "n": len(d), "mean_diff": float(d.mean()),
                        "n_pos": int((d > 0).sum()),
                        "per_patient": ";".join(f"{i}:{v:+.3f}" for i, v in d.items())})
pd.DataFrame(per).to_csv(os.path.join(outdir, "per_ligand_difference.csv"), index=False)
print("\nPer-ligand paired difference:")
print(pd.DataFrame(per).to_string(index=False))

print("\nDONE ->", outdir)
