"""Figure 5: predicted against measured potency, showing compression."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE, MID, SMALL = 9, 8, 7
plt.rcParams.update({
    "font.size": BASE, "axes.labelsize": BASE, "axes.titlesize": BASE,
    "legend.fontsize": MID, "xtick.labelsize": SMALL, "ytick.labelsize": SMALL,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.8, "figure.dpi": 400, "savefig.dpi": 400,
})

BLUE, ORANGE, GREY = "#0072B2", "#E69F00", "#6B6B6B"

# name, measured median, predicted mean, predicted sd, matched-pair flag
DATA = [
    ("CHEMBL190651", 5.00, 5.94, 0.03, True),
    ("vandetanib",   7.61, 7.05, 0.07, False),
    ("erlotinib",    7.64, 6.46, 0.03, False),
    ("CHEMBL188762", 9.37, 6.70, 0.08, True),
    ("CHEMBL53428", 10.04, 6.67, 0.03, False),
]
DECOY_MEAN = 4.87

x = np.array([d[1] for d in DATA])
y = np.array([d[2] for d in DATA])
e = np.array([d[3] for d in DATA])

slope, icpt = np.polyfit(x, y, 1)
r = np.corrcoef(x, y)[0, 1]

fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3),
                         gridspec_kw={"width_ratios": [1.25, 1]})

# ---------------- panel a: predicted vs measured ----------------
ax = axes[0]
lim = (4.4, 10.6)
ax.plot(lim, lim, color=GREY, lw=0.9, ls=(0, (3, 3)), zorder=1)
ax.annotate("perfect\nagreement", xy=(9.9, 9.9), xytext=(-6, 6),
            textcoords="offset points", fontsize=SMALL, color=GREY,
            ha="right", va="bottom")

xs = np.linspace(*lim, 10)
ax.plot(xs, slope * xs + icpt, color=BLUE, lw=1.4, zorder=2)
ax.annotate(f"fitted slope {slope:.2f}", xy=(6.2, slope * 6.2 + icpt),
            xytext=(0, 10), textcoords="offset points",
            fontsize=MID, color=BLUE, ha="left")

for name, mx, my, sd, pair in DATA:
    col = ORANGE if pair else BLUE
    ax.errorbar([mx], [my], yerr=[sd], fmt="o", ms=5.5, color=col,
                ecolor=col, elinewidth=1.1, capsize=2.5, zorder=4)

# label the extremes
ax.annotate("CHEMBL53428\nerr \u22123.37", xy=(10.04, 6.67), xytext=(-4, -30),
            textcoords="offset points", fontsize=SMALL, color=BLUE,
            ha="center")
ax.annotate("CHEMBL190651\nerr +0.94", xy=(5.00, 5.94), xytext=(4, -28),
            textcoords="offset points", fontsize=SMALL, color=ORANGE,
            ha="left")

ax.set_xlim(lim)
ax.set_ylim(lim)
ax.set_xlabel("measured pIC50 (ChEMBL median)")
ax.set_ylabel("predicted pIC50")
ax.set_title("Predictions collapse toward the mean", loc="left", pad=6)

# ---------------- panel b: ranges ----------------
ax = axes[1]
for i, (lo, hi, lab, col) in enumerate([
        (x.min(), x.max(), "measured", "#2B2B2B"),
        (y.min(), y.max(), "predicted", BLUE)]):
    ax.plot([i, i], [lo, hi], color=col, lw=9, solid_capstyle="butt",
            zorder=3)
    ax.annotate(f"{hi - lo:.2f}", xy=(i, (lo + hi) / 2), xytext=(16, 0),
                textcoords="offset points", fontsize=MID, color=col,
                va="center")
    ax.annotate(f"{hi:.2f}", xy=(i, hi), xytext=(0, 5),
                textcoords="offset points", fontsize=SMALL, color=col,
                ha="center")
    ax.annotate(f"{lo:.2f}", xy=(i, lo), xytext=(0, -13),
                textcoords="offset points", fontsize=SMALL, color=col,
                ha="center")

ax.axhline(DECOY_MEAN, color=GREY, lw=0.8, ls=(0, (3, 3)), zorder=1)
ax.annotate("decoy mean 4.87", xy=(1.45, DECOY_MEAN), xytext=(0, 4),
            textcoords="offset points", fontsize=SMALL, color=GREY,
            ha="right")

ax.set_xlim(-0.6, 1.9)
ax.set_ylim(4.4, 10.8)
ax.set_xticks([0, 1])
ax.set_xticklabels(["measured", "predicted"])
ax.set_ylabel("pIC50")
ax.set_title("4.5-fold compression", loc="left", pad=6)

handles = [
    plt.Line2D([], [], color=BLUE, marker="o", ls="none", markersize=4,
               label="distinct scaffolds"),
    plt.Line2D([], [], color=ORANGE, marker="o", ls="none", markersize=4,
               label="matched pair (same scaffold)"),
]
fig.legend(handles=handles, frameon=False, ncol=2, loc="upper center",
           bbox_to_anchor=(0.5, 1.0), handletextpad=0.4, columnspacing=1.6)

for ax, letter in zip(axes, "ab"):
    ax.text(-0.22, 1.02, letter, transform=ax.transAxes,
            fontsize=BASE + 2, fontweight="bold", va="bottom", ha="left")

fig.tight_layout(rect=[0, 0, 1, 0.90])
fig.savefig("/home/claude/figs/fig5_compression.png", bbox_inches="tight")

print(f"slope {slope:.3f}   intercept {icpt:.2f}   r {r:.3f}")
print(f"measured range {x.max()-x.min():.2f}, "
      f"predicted range {y.max()-y.min():.2f}, "
      f"compression {(x.max()-x.min())/(y.max()-y.min()):.1f}x")
print("wrote figs/fig5_compression.png")
