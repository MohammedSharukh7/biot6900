"""
Step 08 - affinity, binding probability and structural confidence.

Three panels across the whole compound panel:
  (a) predicted pIC50 per compound, with ChEMBL median reference values
  (b) binary binding probability
  (c) interface pTM against predicted affinity

Reads  data/boltz_summary.csv   (written by step 06)
Writes figures/fig_affinity.png
"""

import csv
import os
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE, MID, SMALL = 9, 8, 6.8
plt.rcParams.update({
    "font.size": BASE, "axes.labelsize": BASE, "axes.titlesize": BASE,
    "legend.fontsize": MID, "xtick.labelsize": SMALL,
    "ytick.labelsize": SMALL,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.8, "figure.dpi": 400, "savefig.dpi": 400,
})

STYLE = {
    "measured": dict(color="#0072B2", marker="o", label="measured potency"),
    "unknown": dict(color="#E69F00", marker="s", label="no EGFR data"),
    "decoy": dict(color="#999999", marker="^", label="decoy"),
}
GREY = "#6B6B6B"

LABEL = {
    "CHEMBL53428": "CHEMBL53428", "CHEMBL188762": "CHEMBL188762",
    "erlotinib": "erlotinib", "vandetanib": "vandetanib",
    "CHEMBL190651": "CHEMBL190651",
    "CHEMBL5189739": "berotralstat", "maraviroc": "maraviroc",
    "CHEMBL916": "tirofiban", "CHEMBL2103873": "macitentan",
    "CHEMBL21869": "dibromsalan",
    "CHEMBL263079": "D1", "CHEMBL6638": "D2", "CHEMBL6714": "D3",
    "CHEMBL7019": "D4", "CHEMBL6647": "D5",
}
IQR = {"erlotinib": (7.64, 7.10, 8.80), "vandetanib": (7.61, 6.30, 8.02)}
ORDER = {"measured": 0, "unknown": 1, "decoy": 2}


def load():
    path = os.path.join(HERE, "data", "boltz_summary.csv")
    by = defaultdict(list)
    for r in csv.DictReader(open(path)):
        if r["arm"] == "control":
            continue
        by[r["compound"]].append({
            "arm": r["arm"],
            "pIC50": float(r["pIC50_pred"]),
            "prob": float(r["binding_prob"]),
            "iptm": float(r["iptm"]) if r["iptm"] else None,
        })
    names = sorted(by, key=lambda c: (ORDER[by[c][0]["arm"]],
                                      -np.mean([x["pIC50"] for x in by[c]])))
    return by, names


def strip(ax, by, names, key, ylabel, title):
    rng = np.random.default_rng(0)
    for i, c in enumerate(names):
        rs = by[c]
        st = STYLE[rs[0]["arm"]]
        vals = [r[key] for r in rs]
        if len(vals) > 1:
            x = i + rng.uniform(-0.13, 0.13, len(vals))
            ax.scatter(x, vals, s=11, color=st["color"], marker=st["marker"],
                       linewidths=0, alpha=0.9, zorder=3)
            ax.plot([i - 0.24, i + 0.24], [np.median(vals)] * 2,
                    color=st["color"], lw=1.4, zorder=4)
        else:
            ax.scatter([i], vals, s=15, color=st["color"],
                       marker=st["marker"], linewidths=0, zorder=3)
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels([LABEL.get(c, c) for c in names], rotation=55,
                       ha="right")
    ax.set_ylabel(ylabel)
    ax.set_title(title, loc="left", pad=6)
    ax.margins(y=0.14)


def main():
    by, names = load()
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.6),
                             gridspec_kw={"width_ratios": [1.5, 1.5, 1]})

    ax = axes[0]
    strip(ax, by, names, "pIC50", "pIC50", "Binders separate from decoys")
    for i, c in enumerate(names):
        if c not in IQR:
            continue
        med, q1, q3 = IQR[c]
        ax.plot([i + 0.32] * 2, [q1, q3], color="black", lw=0.9, zorder=5)
        ax.scatter([i + 0.32], [med], s=20, facecolors="white",
                   edgecolors="black", marker="D", linewidths=0.9, zorder=6)

    binders = [np.mean([r["pIC50"] for r in by[c]])
               for c in names if by[c][0]["arm"] == "measured"]
    decoys = [np.mean([r["pIC50"] for r in by[c]])
              for c in names if by[c][0]["arm"] == "decoy"]
    ax.annotate(f"binders \u2212 decoys\n"
                f"{np.mean(binders) - np.mean(decoys):+.1f} log units",
                xy=(0.40, 0.95), xycoords="axes fraction",
                fontsize=MID, color=GREY, ha="left", va="top")

    ax = axes[1]
    strip(ax, by, names, "prob", "binding probability",
          "Probability rejects the unknowns")
    ax.axhline(0.5, color=GREY, lw=0.7, ls=(0, (3, 3)), zorder=1)

    ax = axes[2]
    for c in names:
        rs = by[c]
        st = STYLE[rs[0]["arm"]]
        i = [r["iptm"] for r in rs if r["iptm"] is not None]
        if not i:
            continue
        ax.scatter([np.mean([r["pIC50"] for r in rs])], [np.mean(i)],
                   s=18, color=st["color"], marker=st["marker"],
                   linewidths=0, zorder=3)
    ax.set_xlabel("predicted pIC50")
    ax.set_ylabel("interface pTM")
    ax.set_title("Confidence is flat", loc="left", pad=6)
    ax.margins(0.16)

    handles = [plt.Line2D([], [], color=s["color"], marker=s["marker"],
                          ls="none", markersize=4, label=s["label"])
               for s in STYLE.values()]
    handles.append(plt.Line2D([], [], color="black", marker="D", ls="none",
                              markersize=4, markerfacecolor="white",
                              label="ChEMBL median (bar = IQR)"))
    fig.legend(handles=handles, frameon=False, ncol=4, loc="upper center",
               bbox_to_anchor=(0.5, 1.0), handletextpad=0.4,
               columnspacing=1.3)

    for ax, letter in zip(axes, "abc"):
        ax.text(-0.22, 1.02, letter, transform=ax.transAxes,
                fontsize=BASE + 2, fontweight="bold", va="bottom", ha="left")

    fig.tight_layout(rect=[0, 0, 1, 0.90])
    out = os.path.join(HERE, "figures", "fig_affinity.png")
    fig.savefig(out, bbox_inches="tight")
    print(f"{len(names)} compounds plotted")
    print("wrote", out)


if __name__ == "__main__":
    main()
