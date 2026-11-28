"""Figures for the two-conventions result (docs/10)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 150})
BLUE, RED, GREY = "#2b6cb0", "#c53030", "#718096"

# ---- Fig 4: the two failure modes ----------------------------------------
fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.2, 3.4))

# (a) null calibration
labels = ["EXTRAP\n(GDSC)", "CAP\n(CCLE)", "Emax\n(bounded)"]
welch = [5.11, 9.18, 5.52]
mw = [4.86, 4.96, 4.85]
x = np.arange(3); w = 0.36
a1.bar(x - w/2, welch, w, label="Welch t-test", color=RED)
a1.bar(x + w/2, mw, w, label="Mann-Whitney", color=BLUE)
a1.axhline(5.0, color="k", ls="--", lw=1.1)
a1.text(-0.55, 5.0, "nominal 5%", fontsize=7, ha="left", va="bottom", color="0.35")
for xi, v in zip(x - w/2, welch):
    a1.text(xi, v + 0.15, f"{v:.2f}", ha="center", fontsize=7.5)
for xi, v in zip(x + w/2, mw):
    a1.text(xi, v + 0.15, f"{v:.2f}", ha="center", fontsize=7.5)
a1.set_xticks(x); a1.set_xticklabels(labels)
a1.set_ylabel("false positives (%)"); a1.set_ylim(0, 11.2)
a1.legend(fontsize=7.5, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 1.0))
a1.set_title("Under permuted labels: capping breaks the t-test", fontsize=9)

# (b) attenuation vs censoring
bins = ["≤50%", "50–75%", "75–90%", "90–97%"]
ratio = [0.985, 0.897, 0.669, 0.468]
a2.plot(range(4), ratio, "o-", color=RED, lw=2, ms=7)
a2.axhline(1.0, color="k", ls="--", lw=1.1)
a2.text(3.4, 1.01, "no attenuation", fontsize=7, ha="right")
for i, v in enumerate(ratio):
    a2.text(i, v - 0.055, f"{v:.3f}", ha="center", fontsize=7.5)
a2.set_xticks(range(4)); a2.set_xticklabels(bins)
a2.set_xlabel("share of the drug's curves that are censored")
a2.set_ylabel("effect size, capped / extrapolated")
a2.set_ylim(0.38, 1.08)
a2.set_title("Even with a valid test, capping halves the effect", fontsize=9)
fig.suptitle("Two conventions for an incomplete curve, applied to identical data", y=1.03, fontsize=10)
fig.tight_layout(); fig.savefig("fig4_conventions.png", bbox_inches="tight"); plt.close(fig)

# ---- Fig 5: the literature this sits under -------------------------------
yrs = list(range(2018, 2027))
n = [15, 24, 34, 43, 68, 85, 83, 121, 120]
fig, ax = plt.subplots(figsize=(5.6, 3.2))
ax.bar(yrs[:-1], n[:-1], color=BLUE)
ax.bar(yrs[-1:], n[-1:], color=BLUE, alpha=0.45)
ax.text(2026, n[-1] + 3, "partial\nyear", fontsize=6.5, ha="center", color=GREY)
ax.set_xlabel("year"); ax.set_ylabel("papers")
ax.set_title("GDSC + \"drug response prediction\" (Europe PMC)", fontsize=9)
ax.set_xticks(yrs)
fig.tight_layout(); fig.savefig("fig5_literature.png", bbox_inches="tight"); plt.close(fig)

import os
for f in ("fig4_conventions.png", "fig5_literature.png"):
    print(f"  {f}: {os.path.getsize(f)/1000:.0f} kB")
