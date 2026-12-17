# BIOT 6900 · Portfolio Deliverable 3 — Clinical AI Application (PDAC)

**Name:** Mohammed Sharukh Sikkanthar Batsha
**Course:** BIOT 6900 AI-Powered Biotech Workflows, Fall 2026 · Part III synthesis (Labs 9–12)
**Disease:** Pancreatic ductal adenocarcinoma (PDAC)

## What this is
A 6-page clinical AI application that answers one stratification question: can a post-resection,
pre-adjuvant risk score separate basal-like from classical-like PDAC well enough to stratify
randomisation in an adjuvant mFOLFIRINOX vs gemcitabine/nab-paclitaxel trial? It assembles the
Lab 9 (clinical NLP), Lab 10 (pathology imaging + explainability), Lab 11 (multimodal fusion) and
Lab 12 (survival stratification and trial design) results. No new model was trained. The Lab 9 and
Lab 11 notebooks were re-run unchanged to recover per-patient predictions for the ROC, calibration
and importance plots; every number matches the original notebook output.

## Files
| File | Contents |
|---|---|
| `PD3_PDAC_ClinicalAI_MSharukh.pdf` | The deliverable (submitted on Canvas) |
| `PD3_PDAC_ClinicalAI_MSharukh.docx` | Editable source of the same document |
| `make_pd3_figures.py` | Rebuilds Figures 1–3 and copies Figure 4 into `figures/` |
| `figures/fig1_schematic.png` | Figure 1 — multimodal integration schematic |
| `figures/fig2_explain.png` | Figure 2 — Grad-CAM/occlusion (Lab 10) and permutation importance (Lab 9) |
| `figures/fig3_performance.png` | Figure 3 — ROC, calibration and subgroup AUCs (Lab 11) |
| `figures/fig4_km.png` | Figure 4 — Kaplan-Meier by basal-vs-classical score (copy of `m12_km_basal_classical.png`) |

## Where each section's numbers come from
| Section | Source in this repo |
|---|---|
| EHR / NLP layer | `module9/BIOT6900_Module9_Notebook3_Graded.ipynb`, `module9/BIOT6900_Module9_Report_PDAC.pdf` |
| Imaging layer | `module10/outputs/results.json`, `module10/outputs/figures/B_clean_probe.png` |
| Multimodal fusion | `module11/module11_assignment.ipynb`, `module11/Module11_Report_Sharukh.pdf` |
| Stratification and trial design | `BIOT6900_Module12_Graded_ClinicalTrials.ipynb`, `PDAC_Module12_TrialDesign.pdf`, `m12_*.png` |
| Part I / II links | `targets_pdac.csv` (Module 2), `pd1/`, `portfolio2/`, `module7/biomarkers_ranked.csv` |

## How to re-run (Windows, Python 3.11 + pip)
```powershell
cd C:\Users\USER\biot6900
pip install numpy pandas scikit-learn matplotlib pillow notebook
python portfolio3\make_pd3_figures.py
```
Runtime is about 1–2 minutes on CPU. Intermediate files go to `portfolio3/_work/` (git-ignored).
The script reads the Lab 10 and Lab 12 figure files already in the repo, so it does not retrain the
DenseNet121 or need the CPTAC download.

## Data provenance (important)
| Layer | Data | Real or synthetic |
|---|---|---|
| Lab 9 EHR | 400 simulated PDAC ICU admissions, generated in the notebook | **Synthetic** |
| Lab 10 imaging | PathMNIST H&E tiles (colorectal tissue) | Real images, **not pancreatic** |
| Lab 11 fusion | Course synthetic stand-in for TCGA-BRCA | **Synthetic** |
| Lab 12 stratification | CPTAC-PDAC via LinkedOmics, 134 resected tumours, 76 deaths | **Real PDAC** |

Only the Lab 12 results are clinical findings about PDAC. The document labels the others as method
evidence.

## What did not work / what is missing
- **No fused PDAC model.** The four labs used different cohorts, so the PDAC strata come from the RNA layer alone. Rebuilding fusion on CPTAC-PDAC tumours with matched H&E slides is the first proposed validation step.
- **No survival calibration.** Calibration is shown for the Lab 11 fusion model only (slope 0.35, overconfident). Observed vs predicted OS by stratum was not computed.
- **No per-stage Kaplan-Meier.** With 134 patients, the subgroup view for PDAC is the stage-, node-, age- and cellularity-adjusted Cox model.
- **Post hoc marker.** The basal-vs-classical score was chosen after the pre-specified Module 2 signature failed (p = 0.11); its HR is probably optimistic.
- **ERBB4 and CEL (Part I lead targets) were not tested** in Part III, and the Part II PRS (risk of developing PDAC) does not bear on post-resection prognosis. The report says so rather than forcing a link.

## Use of AI
Claude (Anthropic) re-ran the Lab 9 and Lab 11 notebooks, wrote `make_pd3_figures.py`, drew Figures 1–3,
and drafted and formatted the document and this README from my lab outputs.
