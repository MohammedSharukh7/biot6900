# Finding EGFR binders in silico

**What the predictions got right, and what they didn't.**

A compound screen against the EGFR kinase domain, anchored on erlotinib.
Erlotinib binds EGFR and we know exactly how — there is a crystal
structure of the complex (PDB 1M17) and hundreds of independent potency
measurements. This project puts fifteen other compounds through the same
structure-and-affinity prediction pipeline, against the same receptor,
and asks how they behave by comparison.

**The headline result:** the screen identified every real binder and
rejected every decoy, separating the two groups by 1.89 log units with no
overlap. It could not rank the binders against each other — a
110,000-fold measured potency range came out as less than one log unit.

---

## The question this supports

Before committing laboratory time to a compound, you want to know two
things: *is this worth testing at all*, and *is it worth testing first*.
This project tests whether a structure-prediction screen can answer
either. The answer is the first, not the second.

---

## Quick start

```bash
git clone <this-repo>
cd <this-repo>

# Python 3.11 is required (see "Environment" below)
python3.11 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# reproduce every table and figure from the committed results
python src/06_parse_results.py       # results -> data/boltz_summary.csv
python src/08_figure_affinity.py     # Figure: affinity, probability, confidence
python src/09_figure_contacts.py     # Figure: binding-site contact map
python src/10_figure_compression.py  # Figure: predicted vs measured
python src/11_figure_rankflip.py     # Figure: measured vs predicted ranking
python src/12_figure_structures.py   # Figure: all compound structures
python src/13_figure_flowchart.py    # Figure: study design
```

Each script resolves its paths from the repository root, so they run from
anywhere. No GPU is needed for any of the above.

**What is and isn't committed.** `results/` holds the affinity and
confidence JSON for all 47 runs, which is what every script above reads.
The predicted structure files (`*_model_0.cif`) are not committed — they
are several megabytes each. Two steps therefore need the predictions
regenerated first:

- `src/07_pose_analysis.py` (pose RMSD and contacts) — its outputs are
  already in `data/` as `pose_rmsd.csv`, `contacts.csv` and
  `contact_matrix.csv`
- `src/14_render_poses.py` (per-compound pose renders)

Run `src/04_run_predictions.py` to regenerate the structures. That needs
a GPU and roughly four hours.

---

## Repository layout

```
src/                  numbered pipeline, run in order
  01_make_decoys.py         generate property-matched decoys from ChEMBL
  02_screen_actives.py      screen candidate binders through four gates
  03_select_unknowns.py     select approved drugs with no EGFR data
  04_run_predictions.py     run every prediction  (needs GPU)
  05_negative_controls.py   run binders against receptors they cannot bind
  06_parse_results.py       collect outputs into one table
  07_pose_analysis.py       superpose on 1M17; RMSD, fnat, contacts
  08_figure_affinity.py     Figure: affinity, probability, confidence
  09_figure_contacts.py     Figure: binding-site contact map
  10_figure_compression.py  Figure: predicted vs measured
  11_figure_rankflip.py     Figure: measured ranking vs predicted ranking
  12_figure_structures.py   Figure: all compound structures
  13_figure_flowchart.py    Figure: study design
  14_render_poses.py        per-compound pose renders  (needs PyMOL)

data/                 inputs and derived tables
  1M17.pdb                  erlotinib-EGFR crystal structure (RCSB)
  decoys.csv                decoy IDs, SMILES, properties, similarity
  boltz_summary.csv         one row per compound-seed
  boltz_per_compound.csv    means and standard deviations
  pose_rmsd.csv             30 erlotinib models: RMSD, fnat
  contacts.csv              binding-site residues per compound
  contact_matrix.csv        compounds x residues, binary

notebooks/
  analysis.ipynb            the cleaned pipeline in eight sections:
                            environment, compounds, predictions, controls,
                            results, pose analysis, figures, key numbers
  exploration.ipynb         the working record, in the order the work
                            happened, including the dead ends and the
                            finding that was later withdrawn

results/              raw prediction outputs, one directory per run
inputs/               generated YAML (written by 04)
figures/              all figures used in the report and talk
docs/                 report and presentation
```

---

## Environment

**Python 3.11 is required.** On Python 3.13 the pinned `dm-tree 0.1.8`
dependency has no wheel and fails to build from source. This is the
single most common setup failure.

```bash
# if python3.11 is not on your system
pip install uv
uv venv --python 3.11 .venv
uv pip install --python .venv/bin/python -r requirements.txt
```

The prediction step additionally needs:

- an NVIDIA GPU (developed on a T4; ~5 minutes per prediction)
- network access to a public MSA server for sequence alignments
- about 8 GB disk for model weights, cached in `boltz_cache/`

Analysis and figure scripts (06 onward) need none of these.

---

## Running the predictions

```bash
python src/04_run_predictions.py --dry-run     # inspect inputs first
python src/04_run_predictions.py               # all 38 predictions
python src/04_run_predictions.py --arm measured
python src/04_run_predictions.py --only erlotinib
```

Completed runs are skipped on re-run, so an interrupted batch resumes
where it stopped. Expect roughly four hours for the full set on a single
T4, plus a longer first run while model weights download.

Settings are fixed across every compound: 250 affinity sampling steps,
10 diffusion samples, three seeds for compounds with measured values and
for the unknowns, one seed for decoys.

---

## The compound panel

| Arm | n | Selection |
|---|---|---|
| Measured potency | 5 | ChEMBL, ≥2 independent values, pIC50 5.00–10.04 |
| Decoys | 5 | property-matched, Tanimoto < 0.30 to actives, no EGFR record |
| No EGFR data | 5 | approved drugs, no EGFR record, no kinase activity |

Candidates for the measured arm passed four gates: at least two
independent measurements, no covalent warhead (the method does not model
bond formation), no PAINS alert, and inside the property window defined
by erlotinib and vandetanib. **Of 25 candidates screened, 18 were
rejected** — four acrylamides, six assay-interference chemotypes, eight
outside the property window.

Two compounds in the measured arm form a **matched pair**: CHEMBL188762
and CHEMBL190651 share a 4-anilinoquinazoline core and carry an amide at
the same ring position, and differ by 4.37 log units in measured potency.
They cannot be distinguished on gross chemistry, which makes them the
sharpest test in the panel.

---

## What the analysis produces

| Result | Where |
|---|---|
| Pose reproduces the crystal structure to 1.30 Å, 19/20 contacts | `07`, `pose_rmsd.csv` |
| Binders separate from decoys by 1.89 log units, no overlap | `06`, `08` |
| Predicted-vs-measured slope 0.139 against an ideal of 1.0 | `10` |
| Matched pair: 0.72 log apart predicted, 1.38 Å apart in pose | `07`, `11` |
| Every compound occupies the ATP pocket, decoys included | `09` |
| Affinity score responds to the receptor; binary probability does not | `05` |

---

## Data sources

- Receptor: UniProt **P00533**, residues 712–979
- Crystal structure: **PDB 1M17** (Stamos et al. 2002)
- Reference potencies: **ChEMBL** target CHEMBL203, medians of all
  IC50/Ki/Kd records carrying a pChEMBL value
- Compound structures: ChEMBL and PubChem

No data in this repository is synthetic. Every measured potency is a
median over published measurements, and the count behind each is
reported in the tables.

---

## Limitations

Stated fully in the report; the three that matter most for anyone
reusing this code:

1. **Reference potency data is noisy.** Erlotinib's 225 ChEMBL
   measurements span 6.5 log units. Medians over many measurements are
   usable; single-assay values are not.
2. **The crystal structure predates the model's training window.** The
   pose result shows the pipeline works, not that it generalises.
3. **Scaffold diversity is partial.** Four of five measured compounds
   are 4-anilinoquinazolines, so chemotype familiarity is narrowed by
   the matched-pair result but not excluded.

---

## Report and presentation

- `docs/report.pdf` — the written report
- `docs/presentation.pptx` — the 7-minute talk
