import os  # noqa: F401
from config import ROOT, DATA_DIR  # noqa: F401
#!/usr/bin/env python
"""Build Paper 1 in BMC Musculoskeletal Disorders format (Times New Roman 10 pt)."""
import os
import csv
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn

OUT = str(ROOT / "manuscript" / "Manuscript_BMC_v4.docx")

REFS = {
 "parvizi": "Parvizi J, Tan TL, Goswami K, et al. The 2018 definition of periprosthetic hip and knee infection: an evidence-based and validated criteria. J Arthroplasty. 2018;33(5):1309\u201314.",
 "stewart2015": "Stewart PS. Antimicrobial tolerance in biofilms. Microbiol Spectr. 2015;3(3):MB-0010-2014.",
 "bjarnsholt_apmis": "Bjarnsholt T. The role of bacterial biofilms in chronic infections. APMIS Suppl. 2013;(136):1\u201351.",
 "heim2014": "Heim CE, Vidlak D, Scherr TD, et al. Myeloid-derived suppressor cells contribute to Staphylococcus aureus orthopedic biofilm infection. J Immunol. 2014;192(8):3778\u201392.",
 "horn2024": "Horn CM, Arumugam P, Heim CE, et al. Tissue niche influences immune and metabolic profiles to Staphylococcus aureus biofilm infection. Nat Commun. 2024;15:8923.",
 "heim2015": "Heim CE, Vidlak D, Kielian T. Interleukin-10 production by myeloid-derived suppressor cells contributes to bacterial persistence during Staphylococcus aureus orthopedic biofilm infection. J Leukoc Biol. 2015;98(6):1003\u201313.",
 "vanroy": "Van Roy Z, et al. Single-cell profiling reveals a conserved role for hypoxia-inducible factor signaling during human craniotomy infection. Cell Rep Med. 2024;5(8):101790.",
 "wu2024": "Wu X, Pan B, Chu C, et al. CXCL16/CXCR6/TGF-beta feedback loop between M-MDSCs and Treg inhibits anti-bacterial immunity during biofilm infection. Adv Sci. 2025;12(7):2409537.",
 "yu2023": "Yu J, Wang B, Zhang F, et al. Single-cell transcriptome reveals Staphylococcus aureus modulating fibroblast differentiation in the bone-implant interface. Mol Med. 2023;29:35.",
 "masters2022": "Masters TL, Bhagwate AV, Dehankar MR, et al. Human transcriptomic response to periprosthetic joint infection. Gene. 2022;825:146400.",
 "masters2021": "Masters TL, Bhagwate AV, Dehankar MR, et al. Comparative transcriptomic analysis of Staphylococcus aureus associated with periprosthetic joint infection under in vivo and in vitro conditions. J Mol Diagn. 2021;23(8):986\u201399.",
 "caetano2023": "Caetano AJ, Redhead Y, Karim F, et al. Spatially resolved transcriptomics reveals pro-inflammatory fibroblast involved in lymphocyte recruitment through CXCL8 and CXCL10. eLife. 2023;12:e81525.",
 "quinn2024": "Quinn RA, et al. Single-cell and spatially resolved interactomics of tooth-associated keratinocytes in periodontitis. Nat Commun. 2024;15:5036.",
 "wolf": "Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. Genome Biol. 2018;19:15.",
 "palla": "Palla G, Spitzer H, Klein M, et al. Squidpy: a scalable framework for spatial omics analysis. Nat Methods. 2022;19:171\u20138.",
 "squair": "Squair JW, Gautier M, Fastre B, et al. Confronting false discoveries in single-cell differential expression. Nat Commun. 2021;12:5692.",
 "denisenko": "Denisenko E, Guo BB, Jones M, et al. Systematic assessment of tissue dissociation and storage biases in single-cell and single-nucleus RNA-seq workflows. Genome Biol. 2020;21:130.",
 "korsunsky": "Korsunsky I, Millard N, Fan J, et al. Fast, sensitive and accurate integration of single-cell data with Harmony. Nat Methods. 2019;16:1289\u201396.",
 "dominguez": "Dominguez Conde C, Xu C, Jarvis LB, et al. Cross-tissue immune cell analysis reveals tissue-specific features in humans. Science. 2022;376(6594):eabl5197.",
}
DOIS = {
 "parvizi":"10.1016/j.arth.2018.02.078","stewart2015":"10.1128/microbiolspec.mb-0010-2014",
 "bjarnsholt_apmis":"10.1111/apm.12099","heim2014":"10.4049/jimmunol.1303408",
 "horn2024":"10.1038/s41467-024-53353-8","heim2015":"10.1189/jlb.4vma0315-125rr",
 "vanroy":"10.1016/j.xcrm.2024.101790","wu2024":"10.1002/advs.202409537",
 "yu2023":"10.1186/s10020-023-00632-7","masters2022":"10.1016/j.gene.2022.146400",
 "masters2021":"10.1016/j.jmoldx.2021.05.011","caetano2023":"10.7554/eLife.81525",
 "quinn2024":"10.1038/s41467-024-49037-y","wolf":"10.1186/s13059-017-1382-0",
 "palla":"10.1038/s41592-021-01358-2","squair":"10.1038/s41467-021-25960-2",
 "denisenko":"10.1186/s13059-020-02048-6","korsunsky":"10.1038/s41592-019-0619-0",
 "dominguez":"10.1126/science.abl5197",
}

order = []
def cite(keys):
    nums = []
    for k in keys:
        if k not in REFS: raise KeyError(k)
        if k not in order: order.append(k)
        nums.append(order.index(k) + 1)
    nums.sort()
    parts, i = [], 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1: j += 1
        parts.append(str(nums[i]) if j == i else f"{nums[i]}-{nums[j]}")
        i = j + 1
    return "[" + ",".join(parts) + "]"

doc = Document()
st = doc.styles["Normal"]
st.font.name = "Times New Roman"; st.font.size = Pt(10)
st.element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
st.paragraph_format.space_after = Pt(6); st.paragraph_format.line_spacing = 1.5
sec = doc.sections[0]
for m in ("top_margin", "bottom_margin", "left_margin", "right_margin"):
    setattr(sec, m, Cm(2.5))

def H(text, size=12, before=10):
    p = doc.add_paragraph(); r = p.add_run(text)
    r.bold = True; r.font.size = Pt(size); r.font.name = "Times New Roman"
    p.paragraph_format.space_before = Pt(before); p.paragraph_format.space_after = Pt(4)

def P(text, indent=True, size=10, italic=False, bold_prefix=None):
    p = doc.add_paragraph()
    if bold_prefix:
        r0 = p.add_run(bold_prefix); r0.bold = True; r0.font.size = Pt(size)
    r = p.add_run(text)
    r.font.size = Pt(size); r.italic = italic; r.font.name = "Times New Roman"
    if indent: p.paragraph_format.first_line_indent = Cm(0.5)
    return p

def CAP(prefix, text):
    p = doc.add_paragraph()
    r0 = p.add_run(prefix); r0.bold = True; r0.font.size = Pt(10)
    r = p.add_run(text); r.font.size = Pt(10); r.font.name = "Times New Roman"
    p.paragraph_format.space_before = Pt(10); p.paragraph_format.space_after = Pt(2)

def table(rows):
    t = doc.add_table(rows=len(rows), cols=len(rows[0])); t.style = "Table Grid"
    for i, row in enumerate(rows):
        for j, val in enumerate(row):
            cell = t.cell(i, j); cell.text = ""
            r = cell.paragraphs[0].add_run(str(val))
            r.font.size = Pt(9); r.font.name = "Times New Roman"
            if i == 0: r.bold = True

# ---------------------------------------------------------------- title page
p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("Composite inhibitory-ligand scores are unreliable in small-n periprosthetic "
              "joint infection single-cell studies")
r.bold = True; r.font.size = Pt(14); r.font.name = "Times New Roman"

p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("[Author names and affiliations to be completed]"); r.font.size = Pt(10)
p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("Corresponding author: [name, address, e-mail]"); r.font.size = Pt(10)

# ---------------------------------------------------------------- abstract
H("Abstract")

P("Composite scores over inhibitory ligands are widely used to summarise immunosuppression "
  "in infected tissue, yet their internal coherence has not been tested. We asked whether "
  "such scores are valid summaries in small single-cell datasets.", indent=False,
  bold_prefix="Background ")

P("We re-analysed public single-cell RNA sequencing data from paired peripheral blood and "
  "periprosthetic tissue of three patients with periprosthetic joint infection (33,950 "
  "cells). Two patients sequenced with the same chemistry formed the primary paired "
  "analysis; a third, multiplexed patient was analysed as an extension. Ligands were tested "
  "individually using patient-level pseudobulk, an expression-matched permutation null and "
  "Benjamini-Hochberg correction. To separate abundance from regulation, each ligand was "
  "also measured within its dominant source cell type, with cells matched on detected-gene "
  "count. A second cautionary analysis used an independent craniotomy infection cohort in "
  "which several tissue sites were sampled with the same dissociation protocol.",
  indent=False, bold_prefix="Methods ")

P("No ligand survived correction across the seven ligands tested (smallest q = 0.23). "
  "Within the granulocyte compartment itself, PTGS2 rose 1.83-fold and TGFB1 fell to 0.66 of "
  "blood levels in tissue in all three patients; because both are measured within the same "
  "cell type, a change in granulocyte abundance cannot produce them. By contrast, IL10, "
  "CD274, IDO1 and LGALS9 changed by 11% or less per cell despite whole-tissue differences "
  "of 1.6- to 3.1-fold, and are attributable to shifts in source-cell abundance. A "
  "seven-ligand composite mixed these two classes and was sign-unstable: removing PTGS2 "
  "reversed the sign of the paired difference (+0.048 to -0.050). An ARG1-positive "
  "granulocytic state was confined to one patient and was not explained by mature monocyte "
  "contamination (CD14 and VCAN detected in under 7% of these cells). In the craniotomy "
  "cohort, tissue T-cell fractions were low irrespective of site, so a bone-specific "
  "interpretation was not supported.", indent=False, bold_prefix="Results ")

P("Composite inhibitory-ligand scores aggregate abundance-driven and regulation-driven "
  "signals into a number whose sign is not a stable property in small samples. Ligand-level "
  "reporting, with composition correction and explicit multiple-testing control, is the more "
  "defensible standard for this literature.", indent=False, bold_prefix="Conclusions ")

P("Keywords: periprosthetic joint infection; single-cell RNA sequencing; composite scores; "
  "IL-10; PD-L1; myeloid-derived suppressor cells", indent=False)

# ---------------------------------------------------------------- introduction
H("Introduction")
P(f"Periprosthetic joint infection remains one of the most feared complications of "
  f"arthroplasty, with failure rates that have changed little despite decades of surgical "
  f"and antimicrobial refinement {cite(['parvizi'])}. Its persistence is attributed to "
  f"bacterial biofilm, which confers tolerance to antibiotics and shields bacteria from "
  f"phagocytosis {cite(['stewart2015','bjarnsholt_apmis'])}. Alongside this pathogen-side "
  f"explanation, a host-side mechanism has emerged: the infected periprosthetic milieu is "
  f"enriched for myeloid-derived suppressor cells (MDSCs) and regulatory T cells, which "
  f"suppress antibacterial immunity and correlate with persistence "
  f"{cite(['heim2014','horn2024','heim2015'])}.")
P(f"Almost all of this literature summarises the suppressive state with a composite score "
  f"over a handful of ligands — ARG1, IL-10, TGF-beta and PD-L1 — implicitly treating them "
  f"as one program {cite(['heim2014','heim2015','wu2024'])}. The assumption is rarely "
  f"tested. Ligands differ in their cellular sources and regulation, and whole-tissue "
  f"averages confound per-cell expression with the abundance of the cells that produce each "
  f"ligand {cite(['yu2023','masters2021'])}. A composite can therefore remain stable while "
  f"its components move in opposite directions.")
P(f"We report two cautionary analyses in the same small dataset: a test of whether "
  f"inhibitory ligand scores are internally coherent, and a test of whether a tissue-local "
  f"T-cell deficit is disease-specific. For the first, we used paired blood and "
  f"periprosthetic tissue single-cell data {cite(['horn2024'])}, patient-level pseudobulk to "
  f"avoid pseudoreplication {cite(['squair'])}, ligand-by-ligand testing with "
  f"false-discovery control, and per-cell expression within each ligand's dominant source "
  f"cell to separate abundance from regulation. For the second, we used an independent "
  f"craniotomy infection cohort in which several tissue sites were sampled with the same "
  f"protocol {cite(['vanroy'])}.")

# ---------------------------------------------------------------- methods
H("Methods")
H("Data sources", 11, before=8)
P(f"Paired blood and periprosthetic tissue single-cell data were obtained from GEO accession "
  f"GSE241739 {cite(['horn2024'])}. Craniotomy infection data were obtained from GSE249319 "
  f"{cite(['vanroy'])}. Both datasets are public and de-identified; no new ethical approval "
  f"was required.")
H("Quality control and normalisation", 11, before=8)
P(f"Libraries were read as 10x HDF5 matrices. Cells with fewer than 200 detected genes or "
  f"more than 20% mitochondrial counts were removed; genes detected in fewer than three "
  f"cells were discarded. Counts were normalised to 10,000 per cell and log1p-transformed "
  f"(natural logarithm). Processing used Scanpy {cite(['wolf'])}.")
H("Patient-level pseudobulk", 11, before=8)
P(f"To avoid pseudoreplication, the observation unit was the patient-compartment pair "
  f"{cite(['squair'])}. Counts were summed across cells within each unit, converted to counts "
  f"per million, log1p-transformed, and the paired difference (tissue minus blood) computed "
  f"per patient.")
H("Expression-matched permutation null and false-discovery control", 11, before=8)
P("For each ligand, 1,000 surrogate gene sets were generated by drawing one gene from the "
  "same decile of mean expression, and the identical pseudobulk statistic was recomputed. "
  "Two-sided empirical P values were calculated as twice the smaller tail probability, "
  "capped at 1. Benjamini-Hochberg correction was applied across the seven ligands.")
H("Cell-type assignment and denominator definitions", 11, before=8)
P(f"Coarse cell types were assigned by the maximum of eight marker-based scores (T cell, "
  f"monocyte, granulocyte, B/plasma, M2-like macrophage, osteoclast, fibroblast, "
  f"endothelial) following established annotation practice {cite(['dominguez'])}. Three "
  f"fractions are reported and are defined as follows: 11.6% is the number of dual-positive "
  f"cells divided by all 33,950 cells; 82.0% is the fraction of dual-positive cells within "
  f"the 1,862-cell myeloid subcluster; and 26.5% is the number of dual-positive cells divided "
  f"by all cells in that sample.")
H("Composition correction and classification", 11, before=8)
P("Ligand expression share was computed per cell type separately in tissue and blood. For "
  "the per-cell analysis, mean log-normalised expression of each ligand was computed within "
  "its dominant tissue source cell type, per patient and compartment, retaining compartments "
  "with at least 20 such cells. To control for library complexity, cells were binned into "
  "global quintiles of detected-gene count; the tissue-minus-blood difference was computed "
  "within each stratum present in both compartments and averaged across strata. The "
  "attributable fraction was defined as the per-cell log difference divided by the "
  "whole-tissue log difference, truncated to the interval 0-1; values of 0.75 or greater "
  "were classified as regulation-driven, values of 0.25 or less as abundance-driven, and "
  "intermediate values were left unclassified.")
H("ARG1-positive state and ambient check", 11, before=8)
P("A cell was classified as dual-positive when ARG1 and at least one granulocytic marker "
  "(S100A8, S100A9, FCGR3B, CXCR2, S100A12) were detected; a sensitivity analysis required "
  "two markers. The myeloid compartment was re-clustered using 1,500 highly variable genes, "
  "40 principal components and Leiden clustering at resolution 1.0. Monocyte contamination "
  "was assessed by the detection rate of CD14, LYZ, FCN1 and VCAN within the ARG1-positive "
  "cluster, compared with the monocyte and granulocyte compartments.")
H("Depth matching", 11, before=8)
P("Counts were thinned by binomial sampling so that every library matched the median unique "
  "molecular identifier count, and all ligand estimates were recomputed.")
H("Statistical reporting", 11, before=8)
P(f"The primary analysis contains two paired patients; a sign test at n = 2 has a minimum "
  f"attainable P of 0.50 and was therefore not used for inference, and at n = 3 the minimum "
  f"is 0.125. All inferential statements rest on the expression-matched permutation null, "
  f"which compares a ligand with arbitrary genes of similar abundance rather than with a "
  f"population of patients. Integration, where required, used Harmony {cite(['korsunsky'])}; "
  f"spatial utilities used Squidpy {cite(['palla'])}. Analyses were performed in Python 3.12.")

# ---------------------------------------------------------------- results
H("Results")
H("Cohort and data", 11, before=8)
P(f"We analysed six 10x Genomics libraries from three patients with PJI, comprising paired "
  f"periprosthetic soft tissue and peripheral blood leukocytes (Table 1) "
  f"{cite(['horn2024'])}. After quality control, 33,950 cells were retained (97.0% of "
  f"34,979; Figure 4). Two patients (PJI_1, PJI_2) were sequenced with the same chemistry "
  f"and form the primary paired analysis; the third (PJI_5) used a cell-multiplexing "
  f"chemistry (98.7% CMO303-dominant in the blood library, 100% CMO304-dominant in the "
  f"tissue library by hashtag demultiplexing) and was analysed as an extension.")
CAP("Table 1. ", "Patient, library and cell-level characteristics.")
table([
 ["Patient","Compartment","Library chemistry","Cells (QC)","Median genes","Median mitochondrial %"],
 ["PJI_1","Blood","GEX","6,627","1,150","2.0"],
 ["PJI_1","Tissue","GEX","7,320","1,281","3.0"],
 ["PJI_2","Blood","GEX","6,799","1,222","1.7"],
 ["PJI_2","Tissue","GEX","7,773","947","1.3"],
 ["PJI_5","Blood","CMO","3,004","2,255","2.4"],
 ["PJI_5","Tissue","CMO","2,427","1,213","0.5"],
])

H("No ligand survives multiple-testing correction", 11, before=8)
P(f"Pseudobulk comparison of tissue against matched blood gave nominal signals for IL10 "
  f"(difference +1.12 natural-log units; two-sided P = 0.042) and CD274 (+0.68; P = 0.076), "
  f"and weaker ones for PTGS2 (+0.45; P = 0.114) and ARG1 (+0.43; P = 0.134) (Table 2, "
  f"Figure 1). Across the seven ligands tested, however, none survived Benjamini-Hochberg "
  f"correction (smallest q = 0.23). We therefore describe these as nominal observations, not "
  f"as established enrichment. The pattern persisted when the third patient was included as "
  f"an extension (IL10, CD274 and PTGS2 each higher in 3/3 patients).")
CAP("Table 2. ", "Ligand-level tissue enrichment with false-discovery control.")
table([
 ["Ligand","Difference (n=2)","Direction (n=2)","Two-sided P","q (BH)","Difference (n=3)","Direction (n=3)"],
 ["IL10","+1.12","2/2","0.042","0.23","+1.12","3/3"],
 ["CD274","+0.68","2/2","0.076","0.23","+0.99","3/3"],
 ["PTGS2","+0.45","2/2","0.114","0.23","+0.73","3/3"],
 ["ARG1","+0.43","1/2","0.134","0.23","+0.12","1/3"],
 ["LGALS9","-0.42","0/2","0.206","0.27","-0.49","0/3"],
 ["IDO1","+0.46","2/2","0.228","0.27","+0.58","3/3"],
 ["TGFB1","-0.25","0/2","0.531","0.53","-0.25","0/3"],
])
P("Differences are pseudobulk log-counts-per-million values (tissue minus blood, natural-log "
  "scale) averaged across patients. P values are two-sided and derive from 1,000 "
  "expression-matched random gene sets; q is the Benjamini-Hochberg value across the seven "
  "ligands. Direction counts are descriptive and are not used as evidence.", indent=False,
  size=9, italic=True)

H("Composition-corrected analysis separates two classes of ligand", 11, before=8)
P(f"Within the granulocyte compartment itself, PTGS2 rose 1.83-fold and TGFB1 fell to 0.66 "
  f"of blood levels in tissue, in all three patients (Table 3, Figure 2B). Because both are "
  f"measured within the same cell type, a change in granulocyte abundance cannot produce "
  f"them; they are therefore cell-intrinsic. By contrast, IL10, CD274, IDO1 and LGALS9 "
  f"changed by 11% or less per cell while differing 1.6- to 3.1-fold at whole-tissue level, "
  f"and are attributable to shifts in the abundance of their source cells.")
P(f"The distinction survives control for library complexity. After matching cells on detected "
  f"gene count, PTGS2 remained +0.61 natural-log units and TGFB1 -0.32 within granulocytes, "
  f"whereas IL10 (+0.05), CD274 (+0.08) and IDO1 (+0.02) remained small. Absolute values "
  f"differ from the whole-tissue estimates because the two are different estimators "
  f"(log-of-mean versus mean-of-log) and are compared only for direction and magnitude.")
CAP("Table 3. ", "Whole-tissue and per-cell changes, attributable fraction and classification.")
table([
 ["Ligand","Source cell","PJI_1","PJI_2","PJI_5","Mean per-cell","Whole tissue","Attributable fraction","Class"],
 ["PTGS2","Granulocyte","+0.19","+1.14","+0.48","+0.60","+0.73","0.83","Regulation-driven"],
 ["TGFB1","Granulocyte","-0.10","-0.47","-0.66","-0.41","-0.25","1.00","Regulation-driven"],
 ["ARG1","Granulocyte","+0.89","-0.14","-0.55","+0.07","+0.12","0.55","Unclassified"],
 ["LGALS9","Granulocyte","-0.11","-0.07","-0.16","-0.11","-0.49","0.23","Abundance-driven"],
 ["CD274","Granulocyte","+0.08","+0.00","+0.20","+0.10","+0.99","0.10","Abundance-driven"],
 ["IL10","Monocyte","+0.06","+0.05","+0.07","+0.06","+1.12","0.05","Abundance-driven"],
 ["IDO1","Granulocyte","+0.01","+0.00","+0.06","+0.02","+0.58","0.04","Abundance-driven"],
])
P("Values are natural-log differences (tissue minus blood). Per-cell values are measured "
  "within the dominant source cell type; whole-tissue values use the three-patient "
  "extension. The attributable fraction is the per-cell change divided by the whole-tissue "
  "change, truncated to 0-1; the raw ratio for TGFB1 is 1.65. Values of 0.75 or more were "
  "classified as regulation-driven, 0.25 or less as abundance-driven, and intermediate values "
  "were left unclassified. ARG1 was additionally patient-restricted (higher in 1/3).",
  indent=False, size=9, italic=True)

H("The ARG1-positive state is not explained by mature monocyte contamination", 11, before=8)
P(f"Defining the state by co-expression of ARG1 with granulocytic markers identified 3,930 "
  f"dual-positive cells, 11.6% of all 33,950 cells. Myeloid re-clustering recovered a "
  f"discrete cluster of 1,862 cells with 82.0% co-expression within that cluster, of which "
  f"1,701 (91.4% of the cluster) were tissue-derived. Requiring two granulocytic markers "
  f"instead of one gave indistinguishable fractions (PJI_1 tissue 26.5% versus 26.7% of all "
  f"cells in that sample). CD14 and VCAN were near-absent within the cluster (6.9% and 6.2%, "
  f"against 90.6% and 81.6% in monocytes), excluding mature monocytes; the higher LYZ and "
  f"FCN1 detection (96.4% and 91.6%) is consistent with an immature myeloid state, which we "
  f"interpret as PMN-MDSC-like but cannot formally distinguish from a monocyte-dendritic "
  f"progenitor. Tissue ARG1-positive cells were nevertheless confined to PJI_1 (1,805 cells); "
  f"PJI_2 and PJI_5 contributed none (Figure 3).")
CAP("Table 4. ", "T-cell abundance by sampling site in infected bone and comparator tissues.")
table([
 ["Patient","Blood","Bone flap","Dura","Intracranial","Epigalea","Subgalea"],
 ["P7","66.7%","6.5%","3.5%","11.0%","-","-"],
 ["P11","79.2%","2.6%","-","-","-","6.1%"],
 ["P14","19.0%","8.2%","-","-","-","56.2%"],
 ["P15","29.2%","3.1%","-","-","42.8%","2.2%"],
])

H("Second cautionary analysis: T-cell scarcity is not bone-specific", 11, before=8)
P(f"In an independent cohort of four patients with craniotomy infection {cite(['vanroy'])}, "
  f"T-cell abundance was lower in bone flap than in blood, but equally low in non-bone sites "
  f"from the same patients (dura 3.5%, subgalea 2.2-6.1%) (Table 4). The same dissociation "
  f"protocol recovered abundant T cells from epigalea in P15 (42.8%) and subgalea in P14 "
  f"(56.2%), arguing against a protocol-wide failure. Blood T-cell fractions varied "
  f"three-fold between patients (19.0-79.2%). A bone-specific interpretation of the "
  f"bone-flap deficit is therefore not supported; the pattern is more consistent with "
  f"site-dependent recovery {cite(['denisenko'])}.")

H("Sensitivity analyses", 11, before=8)
P("Depth matching all libraries to a common median depth left every ligand estimate "
  "essentially unchanged (IL10 +1.12 to +0.99; CD274 +0.68 to +0.70; TGFB1 -0.25 to -0.27; "
  "LGALS9 -0.42 to -0.44). Leave-one-ligand-out analysis showed that the seven-ligand "
  "composite was driven almost entirely by PTGS2: removing it reversed the sign of the "
  "paired difference (+0.048 to -0.050), whereas removing TGFB1 increased it to +0.115.")

# ---------------------------------------------------------------- discussion
H("Discussion")
P(f"The main finding is a property of the summary statistic rather than of the disease: a "
  f"composite score over these ligands is sign-unstable in small-n data. Within the same "
  f"patients, PTGS2 and TGFB1 move in opposite directions inside the granulocyte "
  f"compartment, and IL10 changes almost entirely through monocyte abundance. A single "
  f"number cannot represent both.")
P(f"The composition-corrected comparison is what makes the two classes separable. Because "
  f"PTGS2 and TGFB1 were both measured within granulocytes, their opposing changes cannot be "
  f"produced by a shift in granulocyte abundance, and are therefore cell-intrinsic. The "
  f"remaining ligands changed little per cell but substantially at tissue level, which is the "
  f"signature of an abundance effect. Reporting a single composite mixes a genuine regulatory "
  f"signal with an abundance signal, which is why removing one ligand can flip its sign.")
P(f"The ARG1-positive population should be reported as a state marker rather than as "
  f"evidence of expansion. It was present in one patient, its abundance was insensitive to "
  f"the marker threshold, and mature monocyte contamination was excluded, although an "
  f"immature monocyte-dendritic origin cannot be formally excluded. Its sub-structure could "
  f"not be resolved because of the patient restriction, and recent evidence that the PMN-MDSC "
  f"compartment itself comprises transcriptionally distinct subsets {cite(['horn2024'])} "
  f"suggests that a single cluster label may be an over-simplification.")
P(f"The T-cell analysis is the second cautionary case. Bone-flap fractions were low, but so "
  f"were those of non-bone sites, and the same protocol recovered abundant T cells from other "
  f"compartments in the same patients. Reporting the bone-flap deficit alone would have "
  f"produced a plausible but unsupported claim of local immune exclusion.")
P(f"Spatially resolved studies of biofilm-driven oral inflammation have begun to map "
  f"immunosuppressive niches at tissue level {cite(['caetano2023','quinn2024'])}. No "
  f"equivalent dataset exists for infected bone, and the available oral datasets were "
  f"insufficient to test spatial hypotheses here.")

H("Limitations", 11, before=8)
P(f"The sample size is small and all conclusions are descriptive. Doublet removal and ambient "
  f"RNA correction were not applied; we mitigated the latter by testing monocyte-specific "
  f"transcripts within the ARG1-positive cluster, but a formal correction would be "
  f"preferable. No independent validation layer (immunofluorescence or deconvolution of a "
  f"bulk cohort) was available: the bulk PJI cohort with aseptic controls "
  f"{cite(['masters2022'])} does not release per-specimen labels. The comparison is tissue "
  f"versus matched blood, which addresses the infected site relative to the circulation but "
  f"not infected versus uninfected tissue. Pathogen identity and infection stage are not "
  f"recorded in the source metadata, and the tissues are leukocyte-enriched suspensions, so "
  f"parenchymal sources are under-represented.")

H("Conclusions", 11, before=8)
P("Composite inhibitory-ligand scores aggregate abundance-driven and regulation-driven "
  "signals into a number whose sign is not a stable property in small samples. Ligand-level "
  "reporting, with composition correction and explicit multiple-testing control, is the more "
  "defensible standard for this literature.")

# ---------------------------------------------------------------- declarations
H("Declarations")
H("Ethics approval and consent to participate", 10, before=6)
P("Not applicable. This study re-analysed publicly available, de-identified data; no new "
  "human subjects were recruited.", indent=False)
H("Consent for publication", 10, before=6)
P("Not applicable.", indent=False)
H("Availability of data and materials", 10, before=6)
P("The datasets analysed are publicly available in the GEO repository under accessions "
  "GSE241739 and GSE249319. Analysis code and derived tables are available from the "
  "corresponding author on reasonable request.", indent=False)
H("Competing interests", 10, before=6)
P("The authors declare that they have no competing interests.", indent=False)
H("Funding", 10, before=6)
P("[To be completed]", indent=False)
H("Authors' contributions", 10, before=6)
P("[To be completed]", indent=False)
H("Acknowledgements", 10, before=6)
P("[To be completed]", indent=False)

# ---------------------------------------------------------------- references
H("References")
for i, k in enumerate(order, 1):
    p = doc.add_paragraph()
    r = p.add_run(f"{i}. {REFS[k]}")
    r.font.size = Pt(9); r.font.name = "Times New Roman"
    p.paragraph_format.space_after = Pt(2)
    p.paragraph_format.left_indent = Cm(0.6)
    p.paragraph_format.first_line_indent = Cm(-0.6)

H("Figure legends")
CAP("Fig. 1 ", "Ligand-level tissue enrichment. Pseudobulk difference between periprosthetic "
    "tissue and matched blood for each inhibitory ligand (primary analysis, n = 2 "
    "chemistry-matched pairs; the third patient was analysed separately). Positive values "
    "indicate higher expression in tissue. Annotations give the Benjamini-Hochberg adjusted q "
    "across the seven ligands; none survives correction.")
CAP("Fig. 2 ", "(A) Share of total tissue expression attributable to each coarse cell type, "
    "for each ligand. (B) Per-cell expression within each ligand's dominant source cell type, "
    "expressed as the tissue-minus-blood difference (mean of the three patients). PTGS2 and "
    "TGFB1 change within the shared granulocyte compartment, whereas IL10, CD274 and IDO1 "
    "change little per cell.")
CAP("Fig. 3 ", "Patient-restricted ARG1-positive granulocytic state. Percentage of cells that "
    "are ARG1-positive and positive for at least two granulocytic markers, by patient and "
    "compartment. Tissue-localised cells were confined to PJI_1.")
CAP("Fig. 4 ", "Cell-type annotation. (A) UMAP coloured by Leiden cluster and by coarse cell "
    "type. (B) Mean expression of canonical markers across coarse cell types (column-scaled).")

doc.save(OUT)
csv_path = os.path.join(os.path.dirname(OUT), "Reference_DOIs.csv")
with open(csv_path, "w", encoding="utf-8", newline="") as f:
    w = csv.writer(f); w.writerow(["ref", "doi", "short"])
    for i, k in enumerate(order, 1): w.writerow([i, DOIS[k], k])
print("saved", OUT)
print("refs:", len(order), "of", len(REFS), "| uncited:", [k for k in REFS if k not in order])
