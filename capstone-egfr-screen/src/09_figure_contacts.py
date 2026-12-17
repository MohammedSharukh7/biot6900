"""
Step 09 - binding-site contact map.

Every compound in the study against the EGFR residues it contacts within
5 angstroms. Residues in bold are erlotinib's 20 crystallographic
contacts in PDB 1M17; grey residues are extra contacts the predictions
made.

Reads  data/contact_matrix.csv   (written by step 07)
Writes figures/fig_contacts.png
"""

import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE, MID, SMALL = 9, 8, 6.6
plt.rcParams.update({
    "font.size": BASE, "axes.titlesize": BASE,
    "xtick.labelsize": SMALL, "ytick.labelsize": SMALL,
    "figure.dpi": 400, "savefig.dpi": 400,
})

# erlotinib's crystallographic contacts in 1M17 numbering
NATIVE = {694, 695, 702, 719, 721, 738, 742, 764, 765, 766, 767,
          768, 769, 770, 771, 772, 773, 820, 830, 831}

# key in the csv, display label, arm - in display order
GROUPS = [
    ("CHEMBL53428", "CHEMBL53428", "measured"),
    ("CHEMBL188762", "CHEMBL188762", "measured"),
    ("erlotinib", "Erlotinib", "measured"),
    ("vandetanib", "Vandetanib", "measured"),
    ("CHEMBL190651", "CHEMBL190651", "measured"),
    ("maraviroc", "Maraviroc", "no data"),
    ("CHEMBL5189739", "Berotralstat", "no data"),
    ("CHEMBL916", "Tirofiban", "no data"),
    ("CHEMBL2103873", "Macitentan", "no data"),
    ("CHEMBL21869", "Dibromsalan", "no data"),
    ("CHEMBL263079", "D1", "decoy"),
    ("CHEMBL6638", "D2", "decoy"),
    ("CHEMBL6714", "D3", "decoy"),
    ("CHEMBL7019", "D4", "decoy"),
    ("CHEMBL6647", "D5", "decoy"),
]


def resnum(label):
    digits = "".join(c for c in label if c.isdigit())
    return int(digits) if digits else -1


def main():
    path = os.path.join(HERE, "data", "contact_matrix.csv")
    rows = list(csv.reader(open(path)))
    residues = rows[0][1:]
    data = {r[0]: np.array([int(x) for x in r[1:]]) for r in rows[1:]}

    nums = [resnum(r) for r in residues]
    order = np.argsort(nums)
    residues = [residues[i] for i in order]
    nums = [nums[i] for i in order]

    present = [(k, lab, grp) for k, lab, grp in GROUPS if k in data]
    M = np.array([data[k][order] for k, _, _ in present])
    labels = [lab for _, lab, _ in present]
    groups = [grp for _, _, grp in present]

    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    ax.imshow(M, cmap=ListedColormap(["#F2F2F2", "#0072B2"]),
              aspect="auto", vmin=0, vmax=1)

    ax.set_xticks(range(len(residues)))
    ax.set_xticklabels([f"{n} {r[len(str(n)):]}"
                        for r, n in zip(residues, nums)],
                       rotation=90, fontsize=SMALL - 0.6)
    for t, n in zip(ax.get_xticklabels(), nums):
        if n in NATIVE:
            t.set_color("#000000")
            t.set_fontweight("bold")
        else:
            t.set_color("#9A9A9A")

    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels)

    for i in range(1, len(groups)):
        if groups[i] != groups[i - 1]:
            ax.axhline(i - 0.5, color="black", lw=1.0)

    ax.set_xticks(np.arange(-0.5, len(residues), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(labels), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.6)
    ax.tick_params(which="minor", length=0)
    for s in ax.spines.values():
        s.set_visible(False)

    ax.set_title("Every compound occupies the same binding site",
                 loc="left", pad=8)

    start = 0
    for i in range(len(groups) + 1):
        if i == len(groups) or (i > 0 and groups[i] != groups[i - 1]):
            mid = (start + i - 1) / 2
            ax.annotate(groups[start], xy=(1.006, mid),
                        xycoords=("axes fraction", "data"),
                        rotation=90, ha="left", va="center",
                        fontsize=SMALL, color="#6B6B6B")
            start = i

    fig.tight_layout()
    out = os.path.join(HERE, "figures", "fig_contacts.png")
    fig.savefig(out, bbox_inches="tight")

    native_idx = [j for j, n in enumerate(nums) if n in NATIVE]
    print("compound        contacts  native")
    print("-" * 34)
    for i, lab in enumerate(labels):
        print(f"{lab:<16}{int(M[i].sum()):>8}{int(M[i][native_idx].sum()):>6}"
              f"/20")
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()
