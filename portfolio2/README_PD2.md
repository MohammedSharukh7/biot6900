# BIOT 6900 · Portfolio Deliverable 2 — Genomics & Precision Medicine Case Study (PDAC)

**Name:** Mohammed Sharukh
**Course:** BIOT 6900 AI-Powered Biotech Workflows, Fall 2026 · Part II synthesis (Labs 5–8)
**Disease:** Pancreatic ductal adenocarcinoma (PDAC)
**Part I targets carried forward:** ERBB4 (lead; Module 2 rank 4, Module 4 druggable kinase pocket) and CEL (secondary; tissue-composition control)

## What this is
A 7-page precision-medicine case study that assembles my Lab 5–8 results into one argument. It covers inherited risk (PRS), genotype-guided drug choice (CYP2C19), a knowledge graph that links targets to phenotypes, pathways and drugs, and the cell types and tissue zones where an ErbB-family target is expressed. No new analysis was run. Figure 1 and Figure 2B were re-plotted from numbers already in my lab outputs.

## Contents
| File | Description |
|---|---|
| `PD2_PDAC_CaseStudy_MSharukh.pdf` | The case study (submitted on Canvas) |
| `figures/fig1_evidence.png` | Integrated evidence map: targets × evidence layers |
| `figures/fig2_prs.png` | PDAC PRS distribution, top-10% cutoff fractions, AUC and calibration by ancestry |
| `figures/fig4_sc.png` | Lab 8 ERBB2 single-cell UMAP and Visium spatial panels |
| Figure 3 | Knowledge graph, from `module7/my_knowledge_graph.png` |

## Where each section's numbers come from
| Section | Source in this repo |
|---|---|
| Variant interpretation and PGx | `module5/` (CYP2C19 report and notebook) |
| Polygenic risk | `module6/` (graded run PGS000334; PDAC extension PGS000725; `build_pdac_data.py`; `figures/`) |
| Knowledge graph | `module7/` (Neo4j notebook, node/edge tables, `biomarkers_ranked.csv`, graph figure) |
| Single-cell and spatial | `module8/` (scVI/Harmony notebook, Visium analysis, report) |
| Part I targets | `module2/` (CPTAC-PDAC ranking), `module4/` (ERBB4/CEL structural report) |

## Data sources (all open)
CPTAC-PDAC via LinkedOmics (Cao et al., 2021); ClinVar, CADD, REVEL, AlphaMissense and gnomAD via MyVariant.info; AlphaGenome Atlas; 1000 Genomes phase 3 via Ensembl REST; PGS Catalog (PGS000334, PGS000725); HPO, Reactome, Ensembl; CZ CELLxGENE Census (release 2025-11-08); 10x Genomics Visium V1_Breast_Cancer_Block_A_Section_1; CPIC guidelines for CYP2C19 (clopidogrel 2022; PPIs 2021).

## What did not work, and what is missing
- **Non-PDAC data in three labs.** Lab 5 had to use a course-list pharmacogene (CYP2C19). The Lab 6 graded run used the Canvas Alzheimer's panel. Lab 8 used breast cancer (ERBB2). The report treats each as supportive-care, methodological or ErbB-family evidence and says so explicitly.
- **No AUC or calibration for the PDAC PRS.** 1000 Genomes has no PDAC labels, and a phenotype simulated from the same score would be circular. Graded-run AUC and calibration use a simulated phenotype and are illustrative only.
- **One PDAC PRS variant missing.** rs16986825 was not retrieved (Ensembl server errors); 21 of 22 variants were used.
- **No PDAC single-cell localisation of ERBB4 or CEL.** My only direct check was in PBMC 3k, which has no pancreatic cells, so it is not used as evidence. Running the Lab 8 pipeline on a PDAC atlas is the proposed validation.
- **Germline layer is disconnected in the graph.** GWAS gene–variant pairs form isolated communities. Variant-to-gene edges use the nearest gene and are marked low confidence.
- **Submitted after the November 19 deadline.**

## Use of AI
Claude helped assemble, write and format the report and README from my lab outputs. Identifiers (rsIDs, star alleles, PGS/PDB IDs) and CPIC recommendations were checked against primary sources.
