import os  # noqa: F401
from config import ROOT, DATA_DIR  # noqa: F401
#!/usr/bin/env python
"""
Step 02 — Spatial pilot on GSE206621 (oral mucosa, Visium).
EXPLORATORY ONLY: n = 3 disease sections, 160-501 spots each.
Per plan 3.7 this cannot support cross-patient inference; descriptive only.

Question asked here: does the suppressive-ligand score (L1) peak at an
INTERMEDIATE distance from the bacterial/epithelial interface (core-edge),
rather than decaying monotonically?
"""
import os
import json
import glob

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import squidpy as sq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from scipy.stats import rankdata

BASE = str(DATA_DIR / "visium/GSE206621")
OUT = str(ROOT / "results/spatial_pilot")
os.makedirs(OUT, exist_ok=True)
RNG = 0
NPERM = 1000

manifest = pd.read_csv(os.path.join(BASE, "manifest.tsv"), sep=r"\s+", header=None,
                       names=["sample", "condition"])

SIG = {
    "L1":        ["ARG1", "IL10", "TGFB1", "CD274", "LGALS9", "IDO1", "PTGS2"],
    "Neutrophil": ["S100A8", "S100A9", "FCGR3B", "CXCR2", "S100A12"],
    "Epithelial": ["KRT5", "KRT14", "KRT13", "KRT17", "SFN"],
    "Plasma":    ["MZB1", "JCHAIN", "IGHG1", "IGKC"],
    "Fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM"],
    "Tcell":     ["CD3D", "CD3E", "TRAC", "IL7R"],
    "Osteoclast": ["ACP5", "CTSK", "MMP9"],
}

rows = []
per_sample = {}

for _, r in manifest.iterrows():
    sid, cond = r["sample"], r["condition"]
    d = os.path.join(BASE, sid)
    lid = sid.split("_")[1]
    a = sq.read.visium(d, counts_file="matrix.mtx.gz", library_id=lid)
    a = a[a.obs["in_tissue"] == 1].copy()
    sc.pp.filter_genes(a, min_cells=3)
    sc.pp.calculate_qc_metrics(a, percent_top=None, log1p=False, inplace=True)
    a = a[a.obs["n_genes_by_counts"] >= 100].copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    a.raw = a

    for k, genes in SIG.items():
        present = [g for g in genes if g in a.raw.var_names]
        if len(present) >= 2:
            sc.tl.score_genes(a, present, score_name=f"score_{k}", use_raw=True,
                              random_state=RNG)

    xy = a.obsm["spatial"].astype(float)
    if a.n_obs < 80:
        print(f"{lid}: skip, only {a.n_obs} spots")
        continue
    if "score_L1" not in a.obs:
        print(f"{lid}: skip, L1 score could not be built (genes filtered)")
        continue

    # interface = spots with the highest epithelial + neutrophil signal
    # (proxy for the bacterial front at the sulcular/junctional epithelium)
    front = rankdata(a.obs["score_Epithelial"]) + rankdata(a.obs["score_Neutrophil"])
    thr = np.quantile(front, 0.85)
    iface = xy[front >= thr]
    dist = cKDTree(iface).query(xy, k=1)[0]
    a.obs["dist_iface"] = dist
    r_norm = dist / dist.max()
    a.obs["r_norm"] = r_norm

    # profile: quantile bins, then LOWESS-free moving average
    nb = 8
    bins = pd.qcut(pd.Series(r_norm), nb, labels=False, duplicates="drop")
    a.obs["bin"] = bins.values
    prof = a.obs.groupby("bin")["score_L1"].agg(["mean", "size", "std"])
    prof["r_mid"] = prof.index.map(lambda b: np.median(r_norm[bins == b]))
    prof = prof.sort_values("r_mid")

    # permutation test on peak-vs-monotone shape (simplified N1):
    # statistic = peak height above the profile's own linear trend
    def peak_stat(vals, rb):
        order = np.argsort(rb)
        v = vals[order]
        x = rb[order]
        trend = np.polyval(np.polyfit(x, v, 1), x)
        return (v - trend).max()

    obs_stat = peak_stat(a.obs["score_L1"].values, r_norm)
    rng = np.random.default_rng(RNG)
    null = np.empty(NPERM)
    v = a.obs["score_L1"].values
    for i in range(NPERM):
        null[i] = peak_stat(rng.permutation(v), r_norm)
    p_perm = (np.sum(null >= obs_stat) + 1) / (NPERM + 1)

    peak_r = float(prof["r_mid"].iloc[int(np.argmax(prof["mean"].values))])
    rows.append({
        "sample": lid, "condition": cond, "n_spots": int(a.n_obs),
        "median_genes": float(np.median(a.obs["n_genes_by_counts"])),
        "L1_mean": float(a.obs["score_L1"].mean()),
        "L1_peak_r": peak_r, "peak_stat": float(obs_stat),
        "p_perm_N1": float(p_perm),
        "monotone": bool(peak_r in (prof["r_mid"].iloc[[0, -1]].values)),
    })
    per_sample[lid] = (prof, cond, a)
    print(f"{lid} ({cond:7s}) spots={a.n_obs:4d} peak_r={peak_r:.2f} "
          f"stat={obs_stat:.3f} p={p_perm:.3f}")

    a.write_h5ad(os.path.join(OUT, f"{lid}.h5ad"), compression="gzip")

res = pd.DataFrame(rows)
res.to_csv(os.path.join(OUT, "profile_summary.csv"), index=False)
print("\n", res.to_string(index=False))

# figure: spatial L1 maps + profiles
samples = list(per_sample)
if samples:
    fig, axes = plt.subplots(2, max(len(samples), 1), figsize=(3.2 * len(samples), 6.2))
    axes = np.atleast_2d(axes)
    for j, lid in enumerate(samples):
        prof, cond, a = per_sample[lid]
        ax = axes[0, j]
        s = ax.scatter(a.obsm["spatial"][:, 0], a.obsm["spatial"][:, 1],
                       c=a.obs["score_L1"], s=8, cmap="viridis")
        ax.set_title(f"{lid} ({cond})\nL1 score", fontsize=9)
        ax.invert_yaxis(); ax.set_xticks([]); ax.set_yticks([])
        ax2 = axes[1, j]
        ax2.errorbar(prof["r_mid"], prof["mean"], yerr=prof["std"] / np.sqrt(prof["size"]),
                     marker="o", capsize=2)
        ax2.set_xlabel("normalised distance from interface")
        ax2.set_ylabel("L1 score")
        ax2.axvline(prof["r_mid"].iloc[int(np.argmax(prof["mean"].values))], ls="--", c="r")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT, "spatial_L1_profiles.png"), dpi=160)
    print("figure ->", os.path.join(OUT, "spatial_L1_profiles.png"))

json.dump({"n_sections": len(samples), "n_perm": NPERM},
          open(os.path.join(OUT, "summary.json"), "w"), indent=2)
print("DONE")
