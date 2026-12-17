"""Methods flowchart, with box heights derived from the text."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

TITLE_FS, BODY_FS, TAG_FS = 10.5, 8.8, 8.4
plt.rcParams.update({"figure.dpi": 400, "savefig.dpi": 400})

INK = "#141A1F"
ACCENT = "#0072B2"
WARM = "#C2660A"
GREY = "#5E6A74"
PALE = "#EAF3FA"
PALEW = "#FDF2E3"
LINE = "#AFBAC4"

# vertical units per line of body text, and padding
LH = 4.2
PAD_TOP = 6.6
PAD_BOT = 3.0

fig, ax = plt.subplots(figsize=(7.2, 10.5))
ax.set_xlim(0, 100)
ax.set_ylim(-34, 150)
ax.axis("off")


def height(body):
    n = len(body.split("\n")) if body else 0
    return PAD_TOP + n * LH + PAD_BOT


def box(x, ytop, w, title, body, fc="#FFFFFF", ec=LINE, lw=1.0):
    """Draw a box whose TOP edge is at ytop. Returns its bottom y."""
    h = height(body)
    y = ytop - h
    ax.add_patch(FancyBboxPatch((x, y), w, h,
                                boxstyle="round,pad=0.5,rounding_size=1.0",
                                linewidth=lw, edgecolor=ec, facecolor=fc,
                                zorder=2))
    ax.text(x + w / 2, ytop - 3.4, title, ha="center", va="top",
            fontsize=TITLE_FS, fontweight="bold", color=INK, zorder=3)
    if body:
        ax.text(x + w / 2, ytop - PAD_TOP - 0.8, body, ha="center", va="top",
                fontsize=BODY_FS, color=GREY, linespacing=1.55, zorder=3)
    return y


def arrow(x1, y1, x2, y2, head=True):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2),
                                 arrowstyle="-|>" if head else "-",
                                 mutation_scale=8, linewidth=1.0,
                                 color=LINE, zorder=1, shrinkA=0, shrinkB=0))


def tag(y, text):
    ax.text(50, y, text, ha="center", va="center", fontsize=TAG_FS,
            color=ACCENT, fontweight="bold", zorder=3)


top = 148

# ---------------------------------------------------------------- receptor
b = box(26, top, 48,
        "Receptor",
        "EGFR kinase domain  \u00b7  UniProt P00533 residues 712\u2013979\n"
        "motifs confirmed: G-loop, VAIK, HRD, DFG",
        fc=PALE, ec=ACCENT, lw=1.3)

arrow(50, b, 50, b - 4)
tag(b - 6.4, "COMPOUND SELECTION")

# -------------------------------------------------------------- selection
sel_top = b - 9.5
cols = [
    (1, 31, "Measured arm",
     "ChEMBL, EGFR target record\n\u2265 2 independent values\n"
     "no covalent warhead\nno PAINS alert\n"
     "MW 334\u2013591, logP 2.6\u20136.8\n\n"
     "25 screened \u2192 5 kept", PALE, ACCENT),
    (34.5, 31, "Decoys",
     "ChEMBL, property-matched\nTanimoto < 0.30 to all actives\n"
     "no reported EGFR activity\nsame property window\n\n\n"
     "6 generated \u2192 5 analysed", "#FFFFFF", LINE),
    (68, 31, "No measured answer",
     "approved drugs, ChEMBL\nresolved to parent compound\n"
     "no EGFR record\nno kinase activity recorded\n"
     "stratified by similarity\n\n"
     "5 compounds", PALEW, WARM),
]
bottoms = []
for x, w, t, bd, fc, ec in cols:
    bottoms.append(box(x, sel_top, w, t, bd, fc=fc, ec=ec))

merge = min(bottoms) - 4
for x, w, *_ in cols:
    arrow(x + w / 2, min(bottoms), x + w / 2, merge, head=False)
arrow(16.5, merge, 83.5, merge, head=False)
arrow(50, merge, 50, merge - 4)

# ------------------------------------------------------------- prediction
b = box(18, merge - 4, 64,
        "Co-folding prediction",
        "receptor sequence + ligand SMILES  \u00b7  no input structure\n"
        "250 sampling steps  \u00b7  10 diffusion samples\n"
        "3 seeds (measured arm, unknowns)  \u00b7  1 seed (decoys)\n"
        "47 runs in total, including the controls",
        fc=PALE, ec=ACCENT, lw=1.3)

arrow(50, b, 50, b - 4)

b = box(18, b - 4, 64,
        "Outputs per run",
        "predicted complex  \u00b7  predicted affinity  \u00b7  "
        "binding probability  \u00b7  confidence scores")

arrow(50, b, 50, b - 4)
tag(b - 6.4, "ANALYSIS")

# --------------------------------------------------------------- analysis
an_top = b - 9.5
cols2 = [
    (1, 31, "Pose validation",
     "superpose on PDB 1M17\nC\u03b1 alignment, offset +687\n"
     "ligand RMSD and fnat\ncontacts within 5 \u212b", "#FFFFFF", LINE),
    (34.5, 31, "Affinity analysis",
     "against ChEMBL median potency\npredicted vs measured slope\n"
     "binder / decoy separation\nseed variance", "#FFFFFF", LINE),
    (68, 31, "Controls",
     "scrambled EGFR sequence\ncarbonic anhydrase II\n"
     "does the score respond\nto the receptor?", PALEW, WARM),
]
bottoms2 = []
for x, w, t, bd, fc, ec in cols2:
    bottoms2.append(box(x, an_top, w, t, bd, fc=fc, ec=ec))

merge2 = min(bottoms2) - 4
for x, w, *_ in cols2:
    arrow(x + w / 2, min(bottoms2), x + w / 2, merge2, head=False)
arrow(16.5, merge2, 83.5, merge2, head=False)
arrow(50, merge2, 50, merge2 - 4)

box(14, merge2 - 4, 72,
    "Two questions answered",
    "Can it tell binders from non-binders?        "
    "Can it tell binders apart?",
    fc=PALE, ec=ACCENT, lw=1.3)

fig.tight_layout(pad=0.2)
fig.savefig("/home/claude/figs/fig_flowchart.png", bbox_inches="tight",
            facecolor="white")
print("wrote figs/fig_flowchart.png")
