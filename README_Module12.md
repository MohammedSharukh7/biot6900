# Module 12 - Computational Analysis of Clinical Trial Data (PDAC)

**Student:** Mohammed Sharukh
**Disease:** pancreatic ductal adenocarcinoma (PDAC)

## What I did
I turned my Module 2 PDAC signature into a clinical-trial design using real CPTAC-PDAC survival data.
- **Part A:** I built `data/cohort.csv` from the CPTAC-PDAC clinical table (134 patients with follow-up, 76 deaths) and attached my Module 2 signature per patient. The signature is the mean z-score of the top 15 concordant tumour-up genes in tumour RNA-seq.
- **Part B:** Median-split KM and log-rank (plus tertiles as a sensitivity check). My Module 2 signature was **not clearly prognostic** (p = 0.11). A per-gene Cox model showed why: classical mucins lean protective and basal/stromal genes are adverse. A post-hoc basal-vs-classical score using the published Moffitt gene lists was strongly prognostic (HR 2.67, p = 1.7e-5) and independent of stage. The PH assumption held.
- **Part C:** CPTAC has no treatment variable, so I argued predictive value from biology and external trials (COMPASS, PASS-01). Chosen design: **biomarker-stratified**.
- **Part D:** Primary endpoint is OS in the classical stratum, HR 0.70 → 247 events → ~484 classical / ~730 total patients. I added a threshold trade-off table and an HR × event-rate sensitivity grid.
- **Part E:** ClinicalTrials.gov API v2 returned 808 PDAC studies. 414 are active, 43 are phase 3 (median n = 408-450), and 26% of terminated studies cite poor accrual.
- **Part F:** Poisson-gamma accrual of 730 patients at 60 sites and 0.40/site/month: median 30.4 months, 95th percentile 34.3 months. About 69 sites are needed to finish within 30 months.

## Data sources (all real; no synthetic data)
| Data | File | Source |
|---|---|---|
| Clinical / survival | `data_pdac/clinical_table_140.tsv` | LinkedOmics CPTAC-PDAC, https://linkedomics.org/data_download/CPTAC-PDAC/clinical_table_140.tsv (open access) |
| Tumour RNA-seq | `data_pdac/mRNA_RSEM_UQ_log2_Tumor.cct` | LinkedOmics CPTAC-PDAC (same file as Module 2) |
| Signature genes | `targets_pdac.csv` | my Module 2 ranking |
| Trial registry | `ctgov_cache.csv` | ClinicalTrials.gov API v2, query.cond = "pancreatic ductal adenocarcinoma", pulled 10 Dec 2026 |

`data_pdac/` and `data/` are git-ignored because of file size. To rerun, download the clinical table into `data_pdac/` with the URL above.

## Files
- `BIOT6900_Module12_Graded_ClinicalTrials.ipynb` - the completed graded notebook (Restart & Run All)
- `PDAC_Module12_TrialDesign.pdf` - the 4-page trial design document
- `ctgov_cache.csv` - the registry snapshot used if the live API is down
- `m12_*.png` - figures saved by the notebook

## What did not run / known issues
- **No treatment variable in CPTAC-PDAC**, so the treatment-by-marker interaction (Part C) could not be estimated. The provided cell prints the fallback message, and the predictive argument comes from the literature.
- **The basal-vs-classical score is a post-hoc refinement**, chosen after my pre-specified Module 2 signature failed. Its effect size is probably optimistic and it needs external validation.
- 43/134 patients are flagged lost to follow-up in CPTAC. They are treated as censored at last contact.
- The registry pull uses one search term. Live API results change from day to day, so the numbers may differ slightly from the PDF.
