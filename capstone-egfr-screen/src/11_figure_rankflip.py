"""Measured ranking against predicted ranking, with connecting lines."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE, MID, SMALL = 9, 8.2, 7.4
plt.rcParams.update({"font.size": BASE, "figure.dpi": 400,
                     "savefig.dpi": 400})

INK = "#1A1A1A"
BLUE = "#0072B2"
ORANGE = "#E69F00"
GREY = "#8C8C8C"

# name, measured pIC50, predicted pIC50
DATA = [
    ("CHEMBL53428", 10.04, 6.67),
    ("CHEMBL188762", 9.37, 6.70),
    ("Erlotinib", 7.64, 6.46),
    ("Vandetanib", 7.61, 7.05),
    ("CHEMBL190651", 5.00, 5.94),
]

meas = sorted(DATA, key=lambda d: -d[1])
pred = sorted(DATA, key=lambda d: -d[2])
mpos = {d[0]: i for i, d in enumerate(meas)}
ppos = {d[0]: i for i, d in enumerate(pred)}

fig, ax = plt.subplots(figsize=(7.2, 3.6))
ax.set_xlim(-0.42, 1.42)
ax.set_ylim(len(DATA) - 0.4, -1.15)
ax.axis("off")

ax.text(0, -0.85, "MEASURED", ha="center", va="center", fontsize=MID,
        fontweight="bold", color=INK)
ax.text(1, -0.85, "PREDICTED", ha="center", va="center", fontsize=MID,
        fontweight="bold", color=INK)
ax.text(0, -0.52, "by potency", ha="center", va="center", fontsize=SMALL,
        color=GREY)
ax.text(1, -0.52, "by affinity score", ha="center", va="center",
        fontsize=SMALL, color=GREY)

for name, m, p in DATA:
    y1, y2 = mpos[name], ppos[name]
    moved = y1 != y2
    ax.plot([0.08, 0.92], [y1, y2],
            color=ORANGE if moved else GREY,
            lw=2.0 if moved else 1.0,
            alpha=0.95 if moved else 0.55,
            solid_capstyle="round", zorder=2)

for name, m, p in meas:
    y = mpos[name]
    ax.plot([0], [y], "o", ms=7, color=BLUE, zorder=3)
    ax.text(-0.07, y, f"{name}   {m:.2f}", ha="right", va="center",
            fontsize=SMALL, color=INK)

for name, m, p in pred:
    y = ppos[name]
    ax.plot([1], [y], "o", ms=7, color=BLUE, zorder=3)
    ax.text(1.07, y, f"{p:.2f}   {name}", ha="left", va="center",
            fontsize=SMALL, color=INK)

moved_n = sum(1 for n, _, _ in DATA if mpos[n] != ppos[n])
ax.text(0.5, len(DATA) - 0.62,
        f"{moved_n} of {len(DATA)} compounds changed position",
        ha="center", va="center", fontsize=MID, color=ORANGE,
        fontweight="bold")

fig.tight_layout(pad=0.4)
fig.savefig("/home/claude/figs/fig_rankflip.png", bbox_inches="tight",
            facecolor="white")
print("measured order :", [d[0] for d in meas])
print("predicted order:", [d[0] for d in pred])
print(f"{moved_n} of {len(DATA)} moved")
print("wrote figs/fig_rankflip.png")
