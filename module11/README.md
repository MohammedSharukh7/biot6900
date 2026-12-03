# Module 11 — Multimodal Data Integration for Precision Medicine (Computational Lab 11)

**BIOT 6900 · AI-Powered Biotech Workflows · Fall 2026**
Mohammed Sharukh Sikkanthar Batsha

## What this is
Comparison of six strategies for predicting **5-year survival** (alive vs. deceased) from three
modalities (gene expression, slide-image embeddings, clinical variables): each modality alone,
**late** fusion (average per-modality probabilities), **early** fusion (concatenate, one MLP) and
**joint** fusion (end-to-end NumPy network), followed by subgroup and missing-modality evaluation.

## Files
| File | Contents |
|---|---|
| `module11_assignment.ipynb` | Completed notebook (Parts A–D), runs top to bottom |
| `Module11_Report_Sharukh.pdf` | 4-page written report (Part E) with scoreboard figure |
| `figures/module11_scoreboard.png` | Scoreboard figure, saved by the notebook |

## How to run (Windows, Python 3.11 + pip)
```powershell
cd C:\Users\USER\biot6900
pip install numpy pandas scikit-learn matplotlib notebook
python -m notebook
```
Open `module11/module11_assignment.ipynb` → **Kernel → Restart & Run All**.
Runtime is under a minute. No network or conda tools needed.

## Data
`load_cohort()` uses `data/brca_multimodal.npz` (TCGA-BRCA) if present; otherwise it falls back to the
course's **synthetic stand-in**. The submitted run used the **synthetic stand-in** (printed as
`DATA SOURCE` in Part A), so results demonstrate the methods rather than real breast-cancer biology.

## Pipeline choices
- **Target:** `survival` (justified in report §1)
- **Matched cohort:** intersection of expression, imaging, clinical → 616 of 950 patients (334 dropped, all missing imaging)
- **Split:** 70/30 stratified, `random_state=7` → 431 train / 185 test
- **Prep:** `prep()` fits StandardScaler + PCA on the **training split only** (no leakage). Expression 800 → 20 PCs, imaging 128 → 10 PCs, clinical scaled only (6 features)
- **Models:** provided `mlp()` (48×24 MLP) for single, late and early; provided `joint_fusion()` for joint

## Key results (test AUC, n = 185)
| genomics | imaging | clinical | late | early | joint |
|---|---|---|---|---|---|
| 0.668 | 0.573 | 0.559 | 0.656 | 0.870 | 0.878 |

- **Subgroups (early fusion):** weakest in stage 2 (0.82) and Luminal A (0.86). Her2 (n = 25) flagged as too small to trust. 95% bootstrap CIs reported.
- **Missing imaging:** late (drop vote) 0.658 vs early (mean-impute) 0.741 → deploy early fusion with imputation, flagged as reduced confidence.

Exact values may shift slightly with a different scikit-learn version; the notebook output is authoritative.
