import os  # noqa: F401
from config import ROOT, DATA_DIR  # noqa: F401
#!/usr/bin/env python
"""
Step 05 — GSE210722: S. aureus transcriptome, chronic vs acute PJI (4 vs 4).

Only a DESeq2 result table is deposited (no counts), so this is a targeted
functional-program analysis, not a re-clustering.

IMPORTANT: GEO does not state whether RNA came from bacteria in vivo (sonicate
fluid) or from cultured isolates. The series text says "isolates ... assayed by
RNA-sequencing". Direction of log2FC is assumed to be chronic - acute.
Both caveats are carried into the output.
"""
import os
import re
import sys
import json

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu

SRC = str(DATA_DIR / "GSE210722_Series_Matrix_Files.txt.gz")
OUT = str(ROOT / "results/gse210722")
os.makedirs(OUT, exist_ok=True)

df = pd.read_csv(SRC, sep="\t")
df.columns = [c.strip() for c in df.columns]
print("table:", df.shape)
print("columns:", list(df.columns))

df["Product"] = df["Product"].fillna("").astype(str)
gcol = "GeneName" if "GeneName" in df.columns else "GeneID"
prod = df["Product"].str.lower()
go = df["GO_Biological_Process"].fillna("").astype(str).str.lower()

PROGRAMS = {
    "translation_ribosome": [r"ribosomal protein", r"translation (initiation|elongation) factor",
                             r"trna (synthetase|ligase)", r"rrna"],
    "glycolysis": [r"glyceraldehyde[- ]3[- ]phosphate dehydrogenase", r"enolase",
                   r"pyruvate kinase", r"fructose[- ]bisphosphate aldolase",
                   r"phosphoglycerate (kinase|mutase)", r"triosephosphate isomerase",
                   r"pyruvate dehydrogenase"],
    "TCA_cycle": [r"citrate synthase", r"aconitase", r"isocitrate dehydrogenase",
                  r"succinyl[- ]coa", r"succinate dehydrogenase", r"fumarase|fumarate hydratase",
                  r"malate dehydrogenase", r"2-oxoglutarate"],
    "respiration_ETC": [r"cytochrome", r"atp synthase", r"nadh dehydrogenase",
                        r"quinone", r"terminal oxidase", r"menaquinone"],
    "nitrate_respiration": [r"nitrate reductase", r"nitrite reductase", r"nitrate",
                            r"nar[ghij]", r"nir[bcd]"],
    "fermentation": [r"lactate dehydrogenase", r"acetate kinase", r"phosphotransacetylase",
                     r"alcohol dehydrogenase", r"formate"],
    "toxins": [r"hemolysin", r"leukocidin", r"phenol[- ]soluble modulin", r"enterotoxin",
               r"exfoliative", r"toxin"],
    "adhesion_biofilm": [r"clumping factor", r"fibronectin[- ]binding", r"collagen[- ]binding",
                         r"intercellular adhesion", r"biofilm", r"autolysin",
                         r"serine[- ]aspartate repeat", r"elastin[- ]binding",
                         r"extracellular matrix[- ]binding", r"fibrinogen[- ]binding"],
    "iron_heme": [r"\biron\b", r"siderophore", r"heme", r"ferrichrome", r"staphyloferrin",
                  r"ferric", r"ferrous"],
    "stress_chaperone": [r"cold shock", r"heat shock", r"chaperone", r"clp",
                         r"groel|groes|dna[kj]", r"general stress", r"universal stress",
                         r"oxidative stress", r"sigma factor", r"protease"],
    "capsule_cellwall": [r"capsular", r"capsule", r"peptidoglycan", r"teichoic acid",
                         r"penicillin[- ]binding"],
    "quorum_agr": [r"accessory gene regulator", r"autoinducing", r"agr[abcd]",
                   r"rna iii", r"quorum"],
}

df["program"] = ""
for name, pats in PROGRAMS.items():
    m = prod.str.contains("|".join(pats), regex=True, na=False)
    df.loc[m & (df["program"] == ""), "program"] = name

# supplement with GO-based translation assignment when product text is vague
df.loc[(df["program"] == "") & go.str.contains("translation", na=False), "program"] = "translation_ribosome"
df.loc[(df["program"] == "") & go.str.contains("tricarboxylic acid", na=False), "program"] = "TCA_cycle"
df.loc[(df["program"] == "") & go.str.contains("glycoly", na=False), "program"] = "glycolysis"

df.to_csv(os.path.join(OUT, "gene_level_programs.csv"), index=False)

lab = df[df["program"] != ""].copy()
print("\nannotated genes:", len(lab), "of", len(df))

rows = []
bg = df["log2FoldChange"].dropna()
for name, sub in lab.groupby("program"):
    x = sub["log2FoldChange"].dropna()
    if len(x) < 3:
        continue
    p = mannwhitneyu(x, bg, alternative="two-sided").pvalue
    rows.append({
        "program": name, "n_genes": len(x),
        "median_log2FC": float(np.median(x)),
        "pct_up": float((x > 0).mean() * 100),
        "n_padj_lt_0.1": int((sub["padj"].fillna(1) < 0.1).sum()),
        "mannwhitney_p_vs_background": float(p),
    })
res = pd.DataFrame(rows).sort_values("median_log2FC")
res.to_csv(os.path.join(OUT, "program_summary.csv"), index=False)
print("\n" + res.round(3).to_string(index=False))

# named genes of interest (report even if not in a program)
WATCH = {
    "hemolysin": r"hemolysin", "leukocidin": r"leukocidin",
    "ica operon": r"intercellular adhesion",
    "fibronectin-binding": r"fibronectin[- ]binding",
    "clumping factor": r"clumping factor",
    "siderophore": r"siderophore", "heme/isd": r"\bisd|\bheme\b",
    "nitrate reductase": r"nitrate reductase", "nitrite reductase": r"nitrite reductase",
    "ATP synthase": r"atp synthase", "cytochrome": r"cytochrome",
    "cold shock": r"cold shock", "sigma B": r"sigma factor b|sigb|general stress",
    "urease": r"urease", "arginine deiminase": r"arginine deiminase",
    "agr": r"accessory gene regulator|agr[abcd]",
}
hits = []
for label, pat in WATCH.items():
    m = prod.str.contains(pat, regex=True, na=False)
    if m.any():
        hits.append({"category": label, "n": int(m.sum()),
                     "median_log2FC": float(df.loc[m, "log2FoldChange"].median()),
                     "genes": "; ".join(df.loc[m, gcol].astype(str).head(4))})
pd.DataFrame(hits).to_csv(os.path.join(OUT, "watchlist.csv"), index=False)
print("\nWatchlist:")
print(pd.DataFrame(hits).round(3).to_string(index=False))

fig, ax = plt.subplots(figsize=(8, 4.2))
order = res["program"].tolist()
vals = res["median_log2FC"].values
ax.barh(order, vals, color=["#c0392b" if v > 0 else "#2980b9" for v in vals])
ax.axvline(0, c="k", lw=0.8)
ax.set_xlabel("median log2 fold change (chronic vs acute; positive = higher in chronic)")
plt.tight_layout(); plt.savefig(os.path.join(OUT, "program_shifts.png"), dpi=170)

json.dump({"n_genes_table": int(len(df)), "n_annotated": int(len(lab)),
           "direction_assumption": "chronic - acute",
           "provenance_caveat": "GEO does not state in vivo vs cultured isolates"},
          open(os.path.join(OUT, "summary.json"), "w"), indent=2)
print("\nDONE ->", OUT)
