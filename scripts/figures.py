import os  # noqa: F401
from config import ROOT, DATA_DIR  # noqa: F401
#!/usr/bin/env python
"""Step 13 — Figures 1-4 for the manuscript (300 dpi, Times New Roman)."""
import os
import numpy as np
import pandas as pd
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DejaVu Serif"],
    "font.size": 9,
    "axes.linewidth": 0.8,
})
OUT = str(ROOT / "results/figures")
os.makedirs(OUT, exist_ok=True)

# ---------------------------------------------------------------- Fig 1
d = pd.read_csv(str(ROOT / "results/revision/ligand_two_sided_fdr.csv"))
d = d.sort_values("diff_n2")
fig, ax = plt.subplots(figsize=(3.6, 2.6))
colors = ["#b03a2e" if v > 0 else "#2471a3" for v in d.diff_n2]
ax.barh(d.ligand, d.diff_n2, color=colors, height=0.62)
for i, r in enumerate(d.itertuples()):
    txt = f"q={r.q_BH:.2f}"
    ax.text(r.diff_n2 + (0.05 if r.diff_n2 > 0 else -0.05), i, txt,
            va="center", ha="left" if r.diff_n2 > 0 else "right", fontsize=7)
ax.axvline(0, color="k", lw=0.8)
ax.set_xlabel("Pseudobulk log-CPM difference (tissue − blood)")
ax.set_xlim(-1.1, 1.6)
ax.set_title("Ligand-level tissue enrichment", fontsize=9)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "Figure1.png"), dpi=300)
plt.close()

# ---------------------------------------------------------------- Fig 2 (two panels)
src = pd.read_csv(str(ROOT / "results/ligand_stratified/ligand_source_all.csv"))
st = src[src.compartment == "Tissue"]
piv = st.pivot_table(index="ligand", columns="ctype", values="pct_of_total", fill_value=0)
order_ct = ["GM_myeloid", "Mono", "M2_macro", "Tcell", "B_plasma", "Fibroblast", "Endothelial", "Osteoclast"]
piv = piv[[c for c in order_ct if c in piv.columns]]
lig_order = ["ARG1", "CD274", "PTGS2", "IDO1", "TGFB1", "LGALS9", "IL10"]
piv = piv.loc[[l for l in lig_order if l in piv.index]]
pc = pd.read_csv(str(ROOT / "results/revision/per_cell_expr_wide.csv"))
pc = pc.dropna(subset=["diff"]).sort_values("diff")
fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.7), gridspec_kw={"width_ratios": [1.05, 1]})
ax = axes[0]
bottom = np.zeros(len(piv))
palette = plt.cm.tab20(np.linspace(0, 1, len(piv.columns)))
for j, c in enumerate(piv.columns):
    ax.barh(piv.index, piv[c].values, left=bottom, color=palette[j], label=c, height=0.62, edgecolor="white", linewidth=0.3)
    bottom += piv[c].values
ax.set_xlim(0, 100)
ax.set_xlabel("Share of total tissue expression (%)")
ax.legend(fontsize=5.4, ncol=2, frameon=False, loc="lower right")
ax.set_title("A  Ligand sources", fontsize=8, loc="left")
ax = axes[1]
cols = ["#b03a2e" if v > 0 else "#2471a3" for v in pc["diff"]]
ylabels = [f"{l} ({c})" for l, c in zip(pc.ligand, pc.source_ctype)]
ax.barh(ylabels, pc["diff"], color=cols, height=0.6)
ax.axvline(0, color="k", lw=0.8)
ax.set_xlabel("Per-cell change (tissue - blood)")
ax.set_title("B  Within the main source cell", fontsize=8, loc="left")
plt.tight_layout()
plt.savefig(os.path.join(OUT, "Figure2.png"), dpi=300)
plt.close()
# ---------------------------------------------------------------- Fig 3
g = pd.read_csv(str(ROOT / "results/revision/arg1_dual_ge2.csv"))
piv = g.pivot(index="patient", columns="comp", values="pct").fillna(0)
for c in ["Blood", "Tissue"]:
    if c not in piv: piv[c] = 0.0
piv = piv[["Blood", "Tissue"]]
fig, ax = plt.subplots(figsize=(3.0, 2.4))
x = np.arange(len(piv))
w = 0.36
ax.bar(x - w / 2, piv["Blood"], w, label="Blood", color="#95a5a6")
ax.bar(x + w / 2, piv["Tissue"], w, label="Tissue", color="#b03a2e")
ax.set_xticks(x); ax.set_xticklabels(piv.index)
ax.set_ylabel("ARG1⁺ granulocytic cells (%)")
ax.legend(frameon=False, fontsize=7)
ax.set_title("Patient-restricted ARG1⁺ state", fontsize=9)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "Figure3.png"), dpi=300)
plt.close()

# ---------------------------------------------------------------- Fig 4
a = ad.read_h5ad(str(ROOT / "results/human_pji/human_pji_qc.h5ad"))
obs = a.obs.copy()
CT = ["score_Tcell", "score_Mono", "score_GM_myeloid", "score_B_plasma",
      "score_M2_macro", "score_Osteoclast", "score_Fibroblast", "score_Endothelial"]
for c in CT:
    if c not in obs: obs[c] = 0.0
obs["ctype"] = obs[CT].idxmax(axis=1).str.replace("score_", "", regex=False)
um = a.obsm["X_umap"]

fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.9))
for ax, key, title in [(axes[0], "leiden", "Leiden clusters"),
                       (axes[1], "ctype", "Coarse cell type")]:
    cats = sorted(obs[key].astype(str).unique())
    cmap = plt.cm.tab20(np.linspace(0, 1, len(cats)))
    for i, c in enumerate(cats):
        m = (obs[key].astype(str) == c).values
        ax.scatter(um[m, 0], um[m, 1], s=0.6, color=cmap[i], label=c, linewidths=0)
    ax.set_title(title, fontsize=9)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel("UMAP-1", fontsize=8); ax.set_ylabel("UMAP-2", fontsize=8)
axes[1].legend(markerscale=6, fontsize=5, frameon=False, loc="center left",
               bbox_to_anchor=(1.0, 0.5))
plt.tight_layout()
plt.savefig(os.path.join(OUT, "Figure4_umap.png"), dpi=300, bbox_inches="tight")
plt.close()

# dot plot of canonical markers
import scanpy as sc
mk = {"Tcell": ["CD3D", "CD3E", "TRAC"], "Mono": ["CD14", "LYZ", "FCN1"],
      "GM_myeloid": ["S100A8", "S100A9", "FCGR3B"], "B_plasma": ["MS4A1", "MZB1", "JCHAIN"],
      "M2_macro": ["MRC1", "CD163"], "Osteoclast": ["ACP5", "CTSK"],
      "Fibroblast": ["COL1A1", "DCN"], "Endothelial": ["PECAM1", "VWF"]}
flat = [g for v in mk.values() for g in v if g in a.raw.var_names]
fig, ax = plt.subplots(figsize=(5.4, 2.6))
rows = list(mk.keys())
mat = np.zeros((len(rows), len(flat)))
for i, ct in enumerate(rows):
    m = (obs.ctype == ct).values
    if m.sum() == 0: continue
    sub = a.raw[:, flat].X[m]
    sub = sub.toarray() if hasattr(sub, "toarray") else np.asarray(sub)
    mat[i] = sub.mean(0)
mat = mat / (mat.max(0) + 1e-9)
im = ax.imshow(mat, aspect="auto", cmap="Reds")
ax.set_yticks(range(len(rows))); ax.set_yticklabels(rows, fontsize=7)
ax.set_xticks(range(len(flat))); ax.set_xticklabels(flat, rotation=90, fontsize=6)
ax.set_title("Canonical markers by coarse cell type (column-scaled mean)", fontsize=8)
plt.colorbar(im, ax=ax, fraction=0.025)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "Figure4b_markers.png"), dpi=300)
plt.close()

print("figures ->", OUT)
print(sorted(os.listdir(OUT)))
