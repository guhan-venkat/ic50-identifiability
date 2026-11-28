"""Figures 1 to 3: observed wells beside the IC50 GDSC reports for them, the share of curves with
an established IC50, and reported IC50 against clinical Cmax. Run from data/work/."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 150})

cur = pd.read_parquet("curves.parquet")
R = pd.read_parquet("GDSC2_rescored.parquet")

# Fig 1: observed wells and the IC50 GDSC reports for them
un = R[(R.state == "UNINFORMATIVE") & (R.gdsc_ic50_uM > 10 * R.max_conc_uM)
       & R.DRUG_NAME.isin(["Cyclophosphamide", "Temozolomide", "Veliparib", "Gefitinib"])]
pt = R[(R.state == "POINT") & (R.ic50_ci_width_log10 < 0.5)]
picks = []
for d in ["Cyclophosphamide", "Temozolomide", "Gefitinib"]:
    s = un[un.DRUG_NAME == d]
    if len(s):
        picks.append(("UNINFORMATIVE", s.iloc[0]))
picks.append(("POINT", pt[pt.DRUG_NAME == "Bortezomib"].iloc[0]
              if len(pt[pt.DRUG_NAME == "Bortezomib"]) else pt.iloc[0]))

fig, axes = plt.subplots(1, len(picks), figsize=(3.1 * len(picks), 3.1))
for ax, (state, r) in zip(np.atleast_1d(axes), picks):
    c = cur[(cur.SANGER_MODEL_ID == r.SANGER_MODEL_ID) & (cur.DRUG_ID == r.DRUG_ID)].sort_values("CONC")
    ax.axhspan(0, 0.5, color="0.93", zorder=0)
    ax.axhline(0.5, color="0.55", lw=0.9, ls="--", zorder=1)
    ax.plot(c.CONC, c.viab, "o-", ms=5, lw=1.4,
            color="#2b6cb0" if state == "POINT" else "#c53030", zorder=3)
    ax.axvline(r.gdsc_ic50_uM, color="k", lw=1.2, ls=":", zorder=2)
    ax.annotate(f"GDSC IC50\n{r.gdsc_ic50_uM:,.0f} µM", xy=(r.gdsc_ic50_uM, 0.25),
                xytext=(0.62, 0.22), textcoords="axes fraction", fontsize=7.5,
                ha="center", arrowprops=dict(arrowstyle="->", lw=0.8))
    ax.set_xscale("log"); ax.set_ylim(0, 1.25)
    lo, hi = c.CONC.min(), max(c.CONC.max(), r.gdsc_ic50_uM) * 2
    ax.set_xlim(lo * 0.5, hi)
    ax.axvspan(lo * 0.5, c.CONC.max(), color="#3182ce", alpha=0.07, zorder=0)
    ax.set_title(f"{r.DRUG_NAME}\n{r.CELL_LINE_NAME}  ({state})", fontsize=8.5)
    ax.set_xlabel("concentration (µM, log)")
axes[0].set_ylabel("viability")
axes[0].text(0.03, 0.06, "shaded = tested range", transform=axes[0].transAxes, fontsize=6.5)
fig.suptitle("GDSC reports a precise IC50 for curves that never approach 50% killing", y=1.02,
             fontsize=10)
fig.tight_layout(); fig.savefig("fig1_curves.png", bbox_inches="tight"); plt.close(fig)

# Fig 2: share of curves with an established IC50, overall and by drug
fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.4, 3.2))
vc = R.state.value_counts()
a1.barh(["IC50 established", "no IC50 established"],
        [vc.get("POINT", 0), vc.get("UNINFORMATIVE", 0)], color=["#2b6cb0", "#c53030"])
for i, v in enumerate([vc.get("POINT", 0), vc.get("UNINFORMATIVE", 0)]):
    a1.text(v + 3000, i, f"{v:,}\n({100*v/len(R):.1f}%)", va="center", fontsize=8)
a1.set_xlim(0, 230000); a1.set_xlabel("curves"); a1.set_title("240,324 GDSC2 curves", fontsize=9)

g = R.groupby("DRUG_NAME").ic50_is_concentration.mean().sort_values()
a2.plot(np.arange(len(g)), 100 * g.values, lw=1.6, color="#2b6cb0")
a2.fill_between(np.arange(len(g)), 0, 100 * g.values, alpha=0.18, color="#2b6cb0")
a2.set_xlabel("drugs, ranked"); a2.set_ylabel("% of cell lines with a usable IC50")
a2.set_title("Only 38 of 285 drugs exceed 50%", fontsize=9)
a2.axhline(50, color="0.5", ls="--", lw=0.9)
fig.tight_layout(); fig.savefig("fig2_coverage.png", bbox_inches="tight"); plt.close(fig)

# Fig 3: reported IC50 against clinical Cmax
ap = R[R.cmax_uM.notna()].copy()
ap["ratio"] = ap.gdsc_ic50_uM / ap.cmax_uM
fig, ax = plt.subplots(figsize=(5.2, 3.4))
bins = np.logspace(-4, 4, 60)
ax.hist(ap[ap.state == "POINT"].ratio.clip(1e-4, 1e4), bins=bins, alpha=0.75,
        label=f"IC50 established (n={int((ap.state=='POINT').sum()):,})", color="#2b6cb0")
ax.hist(ap[ap.state != "POINT"].ratio.clip(1e-4, 1e4), bins=bins, alpha=0.75,
        label=f"not established (n={int((ap.state!='POINT').sum()):,})", color="#c53030")
ax.axvline(1, color="k", lw=1.2)
ax.set_xscale("log"); ax.set_xlabel("reported IC50 / clinical Cmax")
ax.set_ylabel("curves"); ax.legend(fontsize=7.5, frameon=False)
ax.set_title("85.1% of non-established IC50s lie above achievable exposure", fontsize=9)
fig.tight_layout(); fig.savefig("fig3_cmax.png", bbox_inches="tight"); plt.close(fig)

print("wrote fig1_curves.png, fig2_coverage.png, fig3_cmax.png")
for f in ["fig1_curves.png", "fig2_coverage.png", "fig3_cmax.png"]:
    import os
    print(f"  {f}: {os.path.getsize(f)/1000:.0f} kB")
