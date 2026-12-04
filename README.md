# Composite inhibitory-ligand scores in PJI single-cell data

Analysis code for the manuscript *"Composite inhibitory-ligand scores are unreliable in
small-n periprosthetic joint infection single-cell studies"* (Zhang Q, Wang G, Kang X, Hu R,
Sun X).

The repository contains every script needed to go from public GEO data to the derived tables
and to Figures 1-4. Processed expression matrices (`.h5ad`) are not tracked; all tables are.

## Data

| Accession | Content | Used in |
|---|---|---|
| [GSE241739](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE241739) | PJI synovial tissue and blood, 3 patients, 10x | steps 01, 04, 06-08, 12, 14 |
| [GSE249319](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE249319) | Infected craniotomy bone ("bone flap"), 4 patients | steps 03, 04, 06 |
| [GSE210722](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210722) | *S. aureus* transcriptome, chronic vs acute PJI (summary table only) | step 05 |
| [GSE206621](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206621) | Visium, oral mucosa (exploratory spatial pilot) | step 02 |

Download the raw files and place them under `data/` (or point `PJI_DATA_DIR` at that folder):

```
data/
  GSE241739_human/            # GSE241739_RAW.tar extracted, one folder per sample
  GSE241739_PJI_5_Blood.h5
  GSE241739_PJI_5_Tissue.h5
  GSE249319_RAW.tar
  GSE210722_Series_Matrix_Files.txt.gz
  visium/GSE206621/           # optional, step 02 only
```

`data/` is excluded by `.gitignore`; the repository never redistributes GEO data.

## Environment

Tested with Python 3.12 and scanpy 1.12 / anndata 0.13 / squidpy 1.8 / numpy 2.x /
pandas 3.x / scipy 1.18 / matplotlib 3.11.

```
python -m venv .venv
. .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

## Layout

```
scripts/
  config.py               # ROOT and DATA_DIR (override with PJI_DATA_DIR)
  01_human_pji_qc.py      # QC, clustering, marker scoring -> results/human_pji/
  02_spatial_pilot.py     # exploratory Visium analysis (not part of the main claims)
  03_bone_flap.py         # infected bone vs blood -> results/bone_flap/
  04_gmdsc_redefine.py    # ARG1 x granulocytic co-expression definition (pji|boneflap)
  05_gse210722.py         # targeted bacterial-program analysis
  06_stats_hardening.py   # pseudobulk paired tests, leave-one-patient-out, stratified L1
  07_signature_null.py    # expression-matched permutation null, leave-one-ligand-out
  08_ligand_stratified.py # per-ligand effects, nulls, source decomposition
  12_revision_stats.py    # two-sided P + BH-FDR, within-cell-type expression, depth matching
  14_composition_tests.py # monocyte-gene co-expression, complexity-matched comparisons
  figures.py              # Figures 1-4 (300 dpi, Times New Roman)
  manuscript.py           # builds the manuscript .docx from the derived tables
results/                  # derived CSV/JSON tables, by analysis step
figures/                  # Figure1-4 as submitted
```

## Running

Run from the repository root, in this order:

```bash
python scripts/01_human_pji_qc.py
python scripts/04_gmdsc_redefine.py pji
python scripts/12_revision_stats.py          # Fig. 1-3 inputs
python scripts/06_stats_hardening.py
python scripts/07_signature_null.py
python scripts/08_ligand_stratified.py
python scripts/14_composition_tests.py

# optional: infected bone
python scripts/03_bone_flap.py
python scripts/04_gmdsc_redefine.py boneflap

python scripts/figures.py                    # Figures 1-4
python scripts/manuscript.py                 # optional, needs python-docx
```

Steps 02 and 05 are independent and only used for the exploratory/supplementary material.

## Statistical conventions

- The observation unit for tissue-versus-blood comparisons is the **patient**, not the cell:
  ligand scores are pseudobulked per patient x compartment before testing.
- The primary pairing uses the two patients with matched tissue and blood (n = 2); the third
  patient enters sensitivity analyses (n = 3).
- Permutation nulls use 1,000 expression-matched gene sets (same expression decile as the real
  gene); two-sided empirical P values are reported with Benjamini-Hochberg FDR across the seven
  ligands.
- Cell-level tests are reported only as supporting evidence and are always paired with a
  patient-level or pseudobulk statistic.

## Outputs

| File | Figure/table |
|---|---|
| `results/revision/ligand_two_sided_fdr.csv` | Fig. 1 |
| `results/ligand_stratified/ligand_source_all.csv`, `results/revision/per_cell_expr_wide.csv` | Fig. 2 |
| `results/revision/*` | Fig. 3 |
| `results/human_pji/*`, `results/revision/arg1_dual_ge2.csv` | Fig. 4 |

## Citation and licence

If you use this code, please cite the manuscript (citation to be added on publication). No
licence has been applied yet; add one (e.g. MIT) before publishing the repository if you wish
to permit reuse.
