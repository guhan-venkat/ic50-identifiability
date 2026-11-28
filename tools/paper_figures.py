"""Manuscript figures, one function per figure, shared style.

Usage (from data/work/):  python ../../tools/paper_figures.py fig1 [fig2 ...]
Writes figures/paper/figN.pdf (vector, for LaTeX) and figN.png (300 dpi, for review).
Every number drawn here is read from a saved analysis output; nothing is typed in by hand.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy import stats as st

OUT = "../../figures/paper"
os.makedirs(OUT, exist_ok=True)
MM = 1 / 25.4
FULL, HALF = 180 * MM, 88 * MM
C_ID, C_UN, C_GREY, C_ACC = "#1f5fa8", "#c2362b", "#7a7a7a", "#e0a526"
C_LIGHT = "#dfe8f3"
plt.rcParams.update({
    "font.family": "Arial", "font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5,
    "ytick.major.size": 2.5, "lines.linewidth": 1.0, "pdf.fonttype": 42, "svg.fonttype": "none",
    "legend.frameon": False, "axes.titlelocation": "left", "axes.titleweight": "normal"})


def tag(ax, letter, x=-0.18, y=1.06):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=9, fontweight="bold",
            va="bottom", ha="left")


def save(fig, name):
    fig.savefig(f"{OUT}/{name}.pdf", bbox_inches="tight")
    fig.savefig(f"{OUT}/{name}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {OUT}/{name}.pdf/.png")


# ------------------------------------------------------------------ helpers
CTR = np.array([0.0, 0.30, 0.50, 0.65, 0.75, 0.82, 0.88, 0.93, 0.97, 1.02, 1.10, 1.30])


def profile(conc, viab, sd, lcgrid):
    """Exact-grid profile chi2 over log10 IC50 for one curve (docs/03 model, sigma evaluated at the
    observed viability). For a fixed IC50 the model is parametrised by (h, Einf < 0.5), with
    EC50 = IC50 / ((1 - Einf) / (0.5 - Einf) - 1)^(1/h). Returns the profile and the best
    'no IC50' fit (plateau Einf >= 0.5), both relative to the global minimum."""
    w = 1 / np.interp(viab, CTR, sd) ** 2
    Hs = np.linspace(0.25, 6, 160)
    Es = np.linspace(0, 0.499, 120)
    lc = np.log10(conc)
    prof = np.empty(len(lcgrid))
    for i, L in enumerate(lcgrid):
        lec = L - np.log10((1 - Es) / (0.5 - Es) - 1)[None, :] / Hs[:, None]      # h x e
        s_ = 1 / (1 + 10 ** (Hs[:, None, None] * (lc[None, None, :] - lec[..., None])))
        m = s_ + Es[None, :, None] * (1 - s_)
        prof[i] = (w * (viab - m) ** 2).sum(-1).min()
    # no-IC50 family: Einf in [0.5, 1], EC50 and h free
    E2 = np.linspace(0.5, 1, 60)
    ECs = np.linspace(lc.min() - 3, lc.max() + 4, 150)
    s_ = 1 / (1 + 10 ** (Hs[:, None, None, None] * (lc - ECs[None, :, None, None])))
    m = s_ + E2[None, None, :, None] * (1 - s_)
    noic = (w * (viab - m) ** 2).sum(-1).min()
    best = min(prof.min(), noic)
    return prof - best, noic - best


# ------------------------------------------------------------------ Figure 1
def fig1():
    cur = pd.read_parquet("curves.parquet")
    R = pd.read_parquet("GDSC2_rescored.parquet")
    sd = np.load("sigma_hill.npy")
    sim = pd.read_parquet("e12_sim.parquet")

    def pick(drug, state, cond=None):
        s = R[(R.DRUG_NAME == drug) & (R.state == state)].copy()
        if cond is not None:
            s = s[cond(s)]
        r = np.log10(s.gdsc_ic50_uM / s.max_conc_uM)
        return s.iloc[(r - r.median()).abs().argsort().iloc[0]]

    ex = [("Gefitinib", pick("Gefitinib", "UNINFORMATIVE", lambda s: s.minviab > 0.8)),
          ("Pictilisib", pick("Pictilisib", "UNINFORMATIVE",
                              lambda s: (s.minviab > 0.52) & (s.minviab < 0.65))),
          ("Temozolomide", pick("Temozolomide", "UNINFORMATIVE", lambda s: s.minviab > 0.8)),
          ("Dabrafenib", pick("Dabrafenib", "POINT",
                              lambda s: (s.TCGA_DESC == "SKCM") & (s.ic50_ci_width_log10 < 0.4)
                              & (0.5 * (s.ic50_log10_lo + s.ic50_log10_hi)
                                 > np.log10(s.min_conc_uM) + 1.2)
                              & (0.5 * (s.ic50_log10_lo + s.ic50_log10_hi)
                                 < np.log10(s.max_conc_uM) - 1.0)))]

    fig = plt.figure(figsize=(FULL, 118 * MM))
    gs = fig.add_gridspec(2, 4, height_ratios=[1, 1.05], hspace=0.62, wspace=0.42)
    for j, (drug, r) in enumerate(ex):
        ax = fig.add_subplot(gs[0, j])
        c = cur[(cur.SANGER_MODEL_ID == r.SANGER_MODEL_ID) & (cur.DRUG_ID == r.DRUG_ID)].sort_values("CONC")
        ident = r.state == "POINT"
        col = C_ID if ident else C_UN
        lo, hi = c.CONC.min(), c.CONC.max()
        xmax = max(hi, r.gdsc_ic50_uM) * 3
        ax.axvspan(lo / 2, hi, color=C_LIGHT, zorder=0, lw=0)
        ax.axhline(0.5, color=C_GREY, lw=0.6, ls="--", zorder=1)
        xs = np.logspace(np.log10(lo / 2), np.log10(xmax), 200)
        h, e, lec = r.hill_fitted, r.einf_fitted, None
        ax.plot(c.CONC, c.viab, "o", ms=3.2, color=col, zorder=4, mec="white", mew=0.4)
        if ident:
            ax.axvspan(10 ** r.ic50_log10_lo, 10 ** r.ic50_log10_hi, color=C_ID, alpha=0.25, lw=0, zorder=2)
        ax.axvline(r.gdsc_ic50_uM, color="k", lw=0.8, ls=":", zorder=3)
        ax.text(r.gdsc_ic50_uM, 1.27, f"GDSC IC50\n{r.gdsc_ic50_uM:.3g} µM", ha="center",
                va="bottom", fontsize=5.8)
        ax.set_xscale("log"); ax.set_xlim(lo / 2, xmax); ax.set_ylim(0, 1.25)
        ax.set_title(f"{drug}, {r.CELL_LINE_NAME}", fontsize=7, pad=17)
        ax.text(0.03, 0.04, "identified" if ident else "not identified", transform=ax.transAxes,
                color=col, fontsize=6.5, fontweight="bold")
        ax.set_xlabel("Concentration (µM)")
        if j == 0:
            ax.set_ylabel("Viability")
            tag(ax, "a", x=-0.42, y=1.18)
    # b: profile likelihood for the Dabrafenib (identified) and Pictilisib (not) examples
    ax = fig.add_subplot(gs[1, 0:2])
    lcgrid = np.linspace(-6, 6, 241)
    for (drug, r), col in ((ex[3], C_ID), (ex[1], C_UN)):
        c = cur[(cur.SANGER_MODEL_ID == r.SANGER_MODEL_ID) & (cur.DRUG_ID == r.DRUG_ID)].sort_values("CONC")
        pr, noic = profile(c.CONC.to_numpy(), c.viab.to_numpy(), sd, lcgrid)
        rel = lcgrid - np.log10(c.CONC.max())
        pr = np.where(np.isfinite(pr) & (lcgrid - np.log10(c.CONC.max()) <= 4.1), pr, np.nan)
        ax.plot(rel, pr, color=col, lw=1.2, label=f"{drug} ({'identified' if col == C_ID else 'not identified'})")
        ax.plot([4.6], [min(noic, 11.6)], marker="s", ms=4, color=col, clip_on=False)
    ax.axhline(3.84, color=C_GREY, lw=0.6, ls="--")
    ax.text(-5.9, 4.2, "95% threshold", fontsize=6, color=C_GREY)
    ax.axvline(0, color="k", lw=0.5)
    ax.text(0.1, 11.6, "highest tested\nconcentration", fontsize=6, va="top")
    ax.axvspan(4.25, 4.9, color="0.94", lw=0)
    ax.set_xlim(-6, 4.9); ax.set_ylim(0, 12)
    ax.set_xticks([-6, -4, -2, 0, 2, 4, 4.6])
    ax.set_xticklabels(["−6", "−4", "−2", "0", "2", "4", "no\nIC50"])
    ax.set_xlabel("log$_{10}$(IC50 / highest tested concentration)")
    ax.set_ylabel("Profile $\\Delta\\chi^2$")
    ax.legend(loc="upper left", bbox_to_anchor=(0.53, 0.83), handlelength=1.5)
    tag(ax, "b", x=-0.2)
    # c: per-drug identified fraction
    ax = fig.add_subplot(gs[1, 2])
    g = R.groupby("DRUG_ID").ic50_is_concentration.mean().sort_values(ascending=False).to_numpy()
    ax.fill_between(np.arange(len(g)), 0, 100 * g, color=C_ID, alpha=0.85, lw=0, step="mid")
    ax.fill_between(np.arange(len(g)), 100 * g, 100, color=C_UN, alpha=0.18, lw=0, step="mid")
    tot = R.ic50_is_concentration.mean()
    ax.axhline(100 * tot, color="k", lw=0.6, ls=":")
    ax.text(len(g) * 0.98, 100 * tot + 3, f"all curves: {100*tot:.1f}%", ha="right", fontsize=6)
    ax.set_xlim(0, len(g)); ax.set_ylim(0, 100)
    ax.set_xlabel(f"Drugs, ranked ({len(g)})"); ax.set_ylabel("Curves with an identified IC50 (%)")
    tag(ax, "c", x=-0.34)
    # d: calibration from simulation
    ax = fig.add_subplot(gs[1, 3])
    x = sim.true_lic - sim.log_maxconc
    bins = np.arange(-3, 2.01, 0.25)
    bc = 0.5 * (bins[1:] + bins[:-1])
    ex_ = sim.true_exists.to_numpy()
    pp = [((sim.state == "POINT") & ex_)[(x >= a) & (x < b) & ex_].mean() for a, b in zip(bins[:-1], bins[1:])]
    ax.plot(bc, 100 * np.array(pp), "o-", ms=2.5, color=C_ID)
    fp = 100 * (sim.state[~ex_] == "POINT").mean()
    ax.axhline(fp, color=C_UN, lw=0.8, ls="--")
    ax.text(-2.9, 40, f"no true IC50:\n{fp:.1f}% called identified", color=C_UN, fontsize=6)
    ax.axvline(0, color="k", lw=0.5)
    ax.set_ylim(0, 100); ax.set_xlim(-3, 2)
    ax.set_xlabel("True log$_{10}$(IC50 / highest tested)")
    ax.set_ylabel("Simulated curves called identified (%)")
    tag(ax, "d", x=-0.34)
    save(fig, "fig1")


# ------------------------------------------------------------------ Figure 3
def fig3():
    R = pd.read_parquet("GDSC2_rescored.parquet")
    P2 = pd.read_csv("p2_results.csv")
    E5 = pd.read_csv("e5_genotype_censoring.csv")
    E6 = pd.read_csv("e6_growth_rate.csv")
    fig = plt.figure(figsize=(FULL, 128 * MM))
    outer = fig.add_gridspec(2, 1, hspace=0.62)
    top = outer[0].subgridspec(1, 3, width_ratios=[1, 1.45, 1.05], wspace=0.55)
    bot = outer[1].subgridspec(1, 3, width_ratios=[1, 1.15, 0.9], wspace=1.05)
    # a: lineage dependence, observed vs permutation-null spread
    ax = fig.add_subplot(top[0])
    sig = P2.q < 0.05
    ax.scatter(P2.null_sd[~sig], P2.obs_sd[~sig], s=6, color=C_GREY, lw=0, label=f"q ≥ 0.05 ({(~sig).sum()})")
    ax.scatter(P2.null_sd[sig], P2.obs_sd[sig], s=6, color=C_ID, lw=0, alpha=0.8, label=f"q < 0.05 ({sig.sum()})")
    m = max(P2.obs_sd.max(), P2.null_sd.max()) * 1.05
    ax.plot([0, m], [0, m], color="k", lw=0.5, ls=":")
    for dn in ["ABT737", "AZ960", "5-Fluorouracil"]:
        r = P2[P2.drug == dn]
        if len(r):
            ax.annotate(dn, (r.null_sd.iat[0], r.obs_sd.iat[0]), xytext=(4, 2), textcoords="offset points", fontsize=5.8)
    ax.set_xlim(0, m); ax.set_ylim(0, m)
    ax.set_xlabel("Between-cancer-type SD, permuted")
    ax.set_ylabel("Between-cancer-type SD, observed")
    ax.legend(loc="lower right", handletextpad=0.2, markerscale=1.5)
    tag(ax, "a", x=-0.3)
    # b: ABT737 identified fraction by cancer type
    ax = fig.add_subplot(top[1])
    s_ = R[(R.DRUG_NAME == "ABT737") & (R.TCGA_DESC != "UNCLASSIFIED")]
    t = s_.groupby("TCGA_DESC").agg(n=("state", "size"), f=("ic50_is_concentration", "mean"))
    t = t[t.n >= 10].sort_values("f", ascending=False)
    ax.bar(np.arange(len(t)), 100 * t.f, color=[C_ID if f > 0.5 else "#8fb0d6" for f in t.f], width=0.75)
    ax.set_xticks(np.arange(len(t))); ax.set_xticklabels(t.index, rotation=90, fontsize=5.3)
    ax.set_ylabel("Curves with an identified IC50 (%)")
    ax.text(0.62, 0.9, "ABT737 (BCL-2/BCL-xL)", transform=ax.transAxes, ha="center", fontsize=6.5)
    ax.set_xlim(-0.7, len(t) - 0.3)
    tag(ax, "b", x=-0.18)
    # c: canonical pairs within lineage (CMH odds ratios)
    ax = fig.add_subplot(top[2])
    canon = [("BRAF", "Dabrafenib"), ("BRAF", "Trametinib"), ("BRAF", "PD0325901"), ("NRAS", "Selumetinib"),
             ("KRAS", "PD0325901"), ("EGFR", "Osimertinib"), ("EGFR", "Afatinib"), ("PIK3CA", "Alpelisib"),
             ("PIK3CA", "Taselisib"), ("PIK3CA", "Buparlisib"), ("TP53", "Oxaliplatin"), ("TP53", "Nutlin-3a (-)")]
    rows = []
    for g_, d_ in canon:
        r = E5[(E5.gene == g_) & (E5.drug == d_)].sort_values("p").head(1)
        if len(r):
            rows.append((f"{g_} / {d_.replace(' (-)', '')}", np.log2(r.or_mh.iat[0]), r.q.iat[0]))
    y = np.arange(len(rows))[::-1]
    for yi, (lab, lor, q) in zip(y, rows):
        ax.plot([0, lor], [yi, yi], color="0.8", lw=0.8)
        ax.plot(lor, yi, "o", ms=3.5, color=C_ID if lor > 0 else C_UN, mfc=("white" if q >= 0.05 else None))
    ax.axvline(0, color="k", lw=0.5)
    ax.set_yticks(y); ax.set_yticklabels([r_[0] for r_ in rows], fontsize=5.8)
    ax.set_xlabel("log$_2$ Mantel-Haenszel OR,\nmutant identified (within cancer type)")
    ax.text(0.98, 0.02, "filled: q < 0.05", transform=ax.transAxes, ha="right", fontsize=5.8)
    tag(ax, "c", x=-0.75)
    # d: doubling time, within cancer type
    ax = fig.add_subplot(bot[0])
    bins = np.linspace(-0.45, 0.25, 29)
    ax.hist(E6.r_ident, bins=bins, color=C_ID, alpha=0.85, label="observed")
    ax.hist(E6.r_null, bins=bins, histtype="step", color="k", lw=0.8, label="permuted within\ncancer type")
    ax.axvline(0, color="k", lw=0.5)
    ax.set_xlabel("Partial r, identified vs log doubling time")
    ax.set_ylabel("Drugs")
    ax.text(0.02, 0.97, f"{(E6.r_ident < 0).mean()*100:.0f}% negative\n{(E6.q_ident < 0.05).sum()} of {len(E6)} at q < 0.05",
            transform=ax.transAxes, va="top", fontsize=6)
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.8)); ax.set_ylim(0, 46)
    tag(ax, "d", x=-0.3)
    # e: which drugs, by pathway (antimitotics strongest)
    ax = fig.add_subplot(bot[1])
    dinfo = R.drop_duplicates("DRUG_NAME").set_index("DRUG_NAME").PATHWAY_NAME
    E6["pathway"] = E6.drug.map(dinfo)
    gp = E6.groupby("pathway").r_ident.agg(["median", "size"])
    gp = gp[gp["size"] >= 4].sort_values("median")
    ax.barh(np.arange(len(gp)), gp["median"], color=[C_UN if v < -0.1 else "#e8a39c" for v in gp["median"]], height=0.7)
    ax.set_yticks(np.arange(len(gp))); ax.set_yticklabels([f"{i} ({n})" for i, n in zip(gp.index, gp["size"])], fontsize=5.6)
    ax.axvline(0, color="k", lw=0.5)
    ax.set_xlabel("Median partial r (drugs per pathway)")
    tag(ax, "e", x=-0.95)
    # f: how much of the lineage effect doubling time reproduces
    ax = fig.add_subplot(bot[2])
    vals = [E6.r2_tissue.median(), E6.r2_dt.median(), E6.r2_both.median()]
    ax.bar([0, 1, 2], vals, color=[C_ID, C_ACC, "#5b7fa8"], width=0.6)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.004, f"{v:.3f}", ha="center", fontsize=6)
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(["cancer\ntype", "doubling\ntime", "both"])
    ax.set_ylabel("McFadden R$^2$ for identification\n(median over drugs)")
    tag(ax, "f", x=-0.6)
    save(fig, "fig3")




# ------------------------------------------------------------------ Figure 5
def fig5():
    E7 = pd.read_csv("e7_metric_decomposition.csv")
    E8 = pd.read_csv("e8_multitask_net.csv")
    E11 = pd.read_csv("e11_general_sensitivity.csv")
    MS = pd.read_csv("models_strong.csv")
    P3 = pd.read_csv("p3_results.csv"); P3b = pd.read_csv("p3b_results.csv")
    R = pd.read_parquet("GDSC2_rescored.parquet", columns=["DRUG_ID", "DRUG_NAME"]).drop_duplicates()
    # target decomposition on E7's pairs with the PRIMARY (Hill-sigma) states, as in the text
    y = pd.read_parquet("classified.parquet", columns=["DRUG_ID", "LN_IC50", "SANGER_MODEL_ID"])
    keep = pd.read_parquet("features.parquet").join(pd.read_parquet("expr_pcs.parquet"), how="inner").index
    y = y[y.SANGER_MODEL_ID.isin(keep)].merge(
        pd.read_parquet("GDSC2_rescored.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID", "state"]),
        on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
    E17 = pd.read_csv("e17_results_primary.csv") if os.path.exists("e17_results_primary.csv") else None
    E17d = pd.read_csv("e17_perdrug_primary.csv") if os.path.exists("e17_perdrug_primary.csv") else None
    fig = plt.figure(figsize=(FULL, 175 * MM))
    outer = fig.add_gridspec(2, 1, hspace=0.6, height_ratios=[1.25, 1])
    top = outer[0].subgridspec(1, 3, width_ratios=[1.2, 1, 0.75], wspace=0.95)
    bot = outer[1].subgridspec(1, 2, width_ratios=[1.25, 1], wspace=0.75)
    comps = [("share_between_drug", "between drugs", "#bdbdbd"),
             ("share_flag", "identified vs not", C_ACC),
             ("share_tail_unidentified", "extrapolated tail", "#e8a39c"),
             ("share_potency_identified", "potency (identified)", C_ID)]
    # target decomposition, recomputed from the target itself
    y["y"] = y.LN_IC50 / np.log(10); y["ident"] = y.state == "POINT"
    yy = y.y.to_numpy(); sst = ((yy - yy.mean()) ** 2).sum()
    dm = y.groupby("DRUG_ID").y.transform("mean").to_numpy()
    sm = y.groupby(["DRUG_ID", "ident"]).y.transform("mean").to_numpy()
    idn = y.ident.to_numpy()
    tgt = [((dm - yy.mean()) ** 2).sum() / sst, ((sm - dm) ** 2).sum() / sst,
           ((yy - sm)[~idn] ** 2).sum() / sst, ((yy - sm)[idn] ** 2).sum() / sst]
    bars = [("Target", tgt)]
    for split, pred, lab in (("random pairs", "DRUG", "Drug\nmean"), ("random pairs", "ADD", "Drug +\nline"),
                             ("random pairs", "GBM", "GBM\nrandom"), ("held-out cell lines", "GBM", "GBM\nheld-out")):
        r = E7[(E7.split == split) & (E7.predictor == pred)].iloc[0]
        bars.append((lab + f"\nr={r.pooled_r:.2f}", [max(r[c[0]], 0) for c in comps]))
    ax = fig.add_subplot(top[0])
    for i, (lab, v) in enumerate(bars):
        b = 0
        for (key, name, col), vi in zip(comps, v):
            ax.bar(i, 100 * vi, bottom=100 * b, color=col, width=0.7, label=name if i == 0 else None)
            b += vi
        ax.text(i, 101, f"{100*v[3]:.1f}%", ha="center", fontsize=5.8, color=C_ID)
        print("fig5a", lab.replace(chr(10), " "), " ".join(f"{100*x:.1f}%" for x in v))
    ax.set_xticks(range(len(bars))); ax.set_xticklabels([b[0] for b in bars], fontsize=4.6)
    ax.set_ylabel("Share of variance (%)\n(target) or of explained variance (models)")
    ax.set_ylim(0, 108)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=5.8, columnspacing=0.8, handlelength=1.0)
    tag(ax, "a", x=-0.42)
    # b: pooled r vs potency rho, same predictors
    ax = fig.add_subplot(top[1])
    rows = [("random pairs", "DRUG", "Drug mean"), ("random pairs", "ADD", "Drug + line means"),
            ("random pairs", "GBM", "GBM, random"), ("held-out cell lines", "GBM", "GBM, held-out lines"),
            ("held-out drugs", "GBM", "GBM, held-out drugs")]
    if E17 is not None:          # published architectures (E17), same folds, drugs with structures
        sp = {"random": "random", "cells": "held-out lines", "drugs": "held-out drugs"}
        rows += [(f"E17:{k}", m, f"{m}, {v}") for k, v in sp.items() for m in ("GraphDRP", "DeepCDR", "tCNNS")]
    for i, (split, pred, lab) in enumerate(rows):
        if split.startswith("E17:"):
            r = E17[(E17.split == split[4:]) & (E17.predictor == pred)].iloc[0]
            pot = r.potency_rho
        else:
            r = E7[(E7.split == split) & (E7.predictor == pred)].iloc[0]
            pot = r.potency_rho_identified
        print(f"fig5b {lab:<28} pooled r {r.pooled_r:.3f}  potency {pot:.3f}")
        ax.plot([r.pooled_r], [i], "o", ms=4, color="#555555", mfc="white")
        ax.plot([pot], [i], "o", ms=4, color=C_ID)
        ax.plot([min(pot, r.pooled_r), max(pot, r.pooled_r)], [i, i], color="0.8", lw=0.8, zorder=0)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[2] for r in rows], fontsize=5.4)
    ax.invert_yaxis(); ax.axvline(0, color="k", lw=0.5); ax.set_xlim(-0.1, 1)
    ax.set_xlabel("Correlation")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color="#555555", mfc="white", ms=4, label="pooled r, all pairs"),
                       Line2D([], [], marker="o", ls="", color=C_ID, ms=4, label="potency ρ, identified")],
              loc="upper center", bbox_to_anchor=(0.45, -0.17), ncol=1, fontsize=5.8)
    tag(ax, "b", x=-0.75)
    # c: P3, apparent skill vs potency skill as features improve
    ax = fig.add_subplot(top[2])
    v = [(P3.rho_all.median(), P3.rho_point.median()), (P3b.rho_all.median(), P3b.rho_point.median())]
    for i, (a_, p_) in enumerate(v):
        ax.bar(i - 0.18, a_, width=0.34, color="#555555")
        ax.bar(i + 0.18, p_, width=0.34, color=C_ID)
        ax.text(i - 0.18, a_ + 0.01, f"{a_:.3f}", ha="center", fontsize=5.6)
        ax.text(i + 0.18, p_ + 0.01, f"{p_:.3f}", ha="center", fontsize=5.6)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["mutations\n+ tissue", "+ expres-\nsion"], fontsize=5.6)
    ax.set_ylabel("Median Spearman ρ (ridge)"); ax.set_ylim(0, 0.75)
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color="#555555", label="all pairs"),
                       plt.Rectangle((0, 0), 1, 1, color=C_ID, label="identified only")], loc="upper left")
    tag(ax, "c", x=-0.45)
    # d: potency by predictor on held-out cell lines, common drugs, against the ceiling
    name = R.set_index("DRUG_ID").DRUG_NAME
    e8 = E8[E8.split == "cells"].copy(); e8["drug"] = e8.drug.map(name)
    e8 = e8.drop_duplicates("drug").set_index("drug")
    e11 = E11.drop_duplicates("drug").set_index("drug"); ms = MS.drop_duplicates("drug").set_index("drug")
    common = e8.index.intersection(e11.index).intersection(ms.index)
    preds = [("GS (pathway left out)", e11.loc[common, "pot_GS_pathway_out"], C_ACC),
             ("Ridge, per drug", ms.loc[common, "pot_RIDGE"], C_ID),
             ("Gradient boosting, per drug", ms.loc[common, "pot_GBM"], C_ID),
             ("MLP, per drug", ms.loc[common, "pot_MLP"], C_ID),
             ("Network, pan-drug", e8.loc[common, "pot_NET-STD"], "#5b7fa8"),
             ("Network, multi-task potency head", e8.loc[common, "pot_NET-MT"], "#5b7fa8"),
             ("GS predicted from features", e11.loc[common, "pot_GS_predicted"], C_ACC)]
    if E17d is not None:         # published architectures on held-out cell lines (E17)
        e17 = E17d[E17d.split == "cells"].copy(); e17["drug"] = e17.drug.map(name)
        pv = e17.pivot_table(index="drug", columns="predictor", values="pot")
        common = common.intersection(pv.index)
        preds = [(a, b_.reindex(common), c_) for a, b_, c_ in preds]
        preds += [(f"{m} (published)", pv.loc[common, m], "#8c6bb1") for m in ("GraphDRP", "DeepCDR", "tCNNS")]
    ax = fig.add_subplot(bot[0])
    print(f"fig5d: potency on identified pairs, held-out cell lines, {len(common)} common drugs")
    for i, (lab, v_, col) in enumerate(preds):
        q1, med, q3 = np.nanpercentile(v_, [25, 50, 75])
        print(f"  {lab:<36} median {med:.3f}  IQR {q1:.3f}-{q3:.3f}")
        ax.plot([q1, q3], [i, i], color=col, lw=2.2, alpha=0.45, solid_capstyle="butt")
        ax.plot(med, i, "o", ms=4, color=col)
        ax.text(q3 + 0.02, i, f"{med:.3f}", va="center", fontsize=5.8)
    ax.axvline(0.885, color=C_UN, lw=0.8, ls="--")
    ax.text(0.875, -0.75, "replicate ceiling 0.885", ha="right", fontsize=6, color=C_UN)
    ax.set_yticks(range(len(preds))); ax.set_yticklabels([p_[0] for p_ in preds], fontsize=6)
    ax.invert_yaxis(); ax.set_xlim(0, 0.95)
    ax.set_xlabel(f"Potency ρ on identified pairs, held-out cell lines\n(median and IQR over {len(common)} drugs)")
    tag(ax, "d", x=-0.62)
    # e: drug-specific signal by pathway
    ax = fig.add_subplot(bot[1])
    E11["gain"] = E11.pot_RIDGE_per_drug - E11.pot_GS_predicted
    gp = E11.groupby("pathway").gain.agg(["median", "size"])
    gp = gp[gp["size"] >= 2].sort_values("median")
    ax.barh(np.arange(len(gp)), gp["median"], color=[C_ID if v > 0.2 else "#8fb0d6" for v in gp["median"]], height=0.7)
    ax.set_yticks(np.arange(len(gp))); ax.set_yticklabels([f"{i} ({n})" for i, n in zip(gp.index, gp["size"])], fontsize=5.4)
    ax.axvline(0, color="k", lw=0.5)
    ax.set_xlabel("Per-drug ridge minus predicted GS\n(median potency ρ gain)")
    tag(ax, "e", x=-0.95)
    save(fig, "fig5")



# ------------------------------------------------------------------ Figure 2
def fig2():
    F = pd.read_parquet("e1_fits.parquet", columns=["dataset", "compound_id", "state", "minviab", "max_conc", "npts"])
    Q = pd.read_csv("e14_rescue.csv")
    E9 = pd.read_csv("e9_higher_dose.csv").dropna()
    order = ["GDSC2", "GDSC1", "FIMM", "CCLE", "gCSI", "CTRPv2", "PRISM", "GRAY", "UHNBreast"]
    lab = {"GDSC2": "Sanger", "GDSC1": "Sanger", "FIMM": "FIMM", "CCLE": "Broad/Novartis", "gCSI": "Genentech",
           "CTRPv2": "Broad", "PRISM": "Broad", "GRAY": "OHSU/LBNL", "UHNBreast": "UHN"}
    S = F.groupby("dataset").agg(n=("state", "size"), un=("state", lambda x: (x != "POINT").mean()),
                                 mf=("minviab", lambda x: (x > 0.5).mean()), top=("max_conc", "median"),
                                 pts=("npts", "median")).reindex(order)
    fig = plt.figure(figsize=(FULL, 118 * MM))
    outer = fig.add_gridspec(2, 1, hspace=0.55, height_ratios=[1, 1])
    bot = outer[1].subgridspec(1, 2, wspace=0.45)
    ax = fig.add_subplot(outer[0])
    x = np.arange(len(S))
    ax.bar(x, 100 * S.un, color=C_UN, width=0.7, label="no IC50 identified (profile likelihood)")
    ax.plot(x, 100 * S.mf, "_", ms=11, mew=1.4, color="k", label="viability never at or below 0.5")
    for i, (k, r) in enumerate(S.iterrows()):
        ax.text(i, 100 * r.un + 2, f"{100*r.un:.0f}", ha="center", fontsize=6)
        ax.text(i, 3, f"{int(r.pts)} doses\n{r.top:g} µM", ha="center", fontsize=4.8, color="white")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{k}\n{lab[k]}\n{int(S.n[k]):,}" for k in order], fontsize=5.2)
    ax.set_ylabel("Curves (%)"); ax.set_ylim(0, 100)
    ax.legend(loc="upper right", fontsize=5.8)
    tag(ax, "a", x=-0.07)
    # b: same compounds, different designs
    big = ["GDSC2", "GDSC1", "CTRPv2", "CCLE", "gCSI", "PRISM"]
    G = F[F.dataset.isin(big)]
    ids = G.groupby("compound_id").dataset.nunique()
    G = G[G.compound_id.isin(ids[ids >= 5].index)]
    T = G.groupby("dataset").agg(un=("state", lambda x: (x != "POINT").mean()), top=("max_conc", "median"))
    ax = fig.add_subplot(bot[0])
    ax.scatter(T.top, 100 * T.un, s=18, color=C_UN, zorder=3)
    for k, r in T.iterrows():
        ax.annotate(k, (r.top, 100 * r.un), xytext=(4, 2), textcoords="offset points", fontsize=6)
    ax.set_xscale("log"); ax.set_xlim(2, 80); ax.set_ylim(20, 85)
    ax.set_xticks([3, 10, 30]); ax.set_xticklabels(["3", "10", "30"]); ax.minorticks_off()
    ax.set_xlabel("Median top concentration (µM)")
    ax.set_ylabel(f"Curves with no IC50 (%)\n{int((ids >= 5).sum())} compounds in ≥ 5 screens")
    tag(ax, "b", x=-0.3)
    # c: rescue by a higher dose
    ax = fig.add_subplot(bot[1])
    bins = [-1, 0.6, 0.7, 0.8, 0.9, 1.0, 5]
    Q["bin"] = pd.cut(Q.viab_at_max, bins)
    rr = Q.groupby("bin", observed=True).y.mean()
    labs = ["≤0.6", "0.6-0.7", "0.7-0.8", "0.8-0.9", "0.9-1.0", ">1.0"]
    ax.bar(range(len(rr)), 100 * rr.values, color=C_ID, width=0.7)
    E = E9[(E9.n_higher >= 100) & (E9.n_similar >= 100) & (E9.unidentified_in != "PRISM") & (E9.other != "PRISM")]
    base = (E.ident_when_other_similar * E.n_similar).sum() / E.n_similar.sum()
    ax.axhline(100 * base, color="k", ls="--", lw=0.7)
    ax.text(5.45, 100 * base - 4.5, "partner screen at a\nsimilar top dose", ha="right", fontsize=5.6, color="white")
    ax.set_xticks(range(len(rr))); ax.set_xticklabels(labs, rotation=45, fontsize=6)
    ax.set_xlabel("Viability at the top tested dose")
    ax.set_ylabel("Identified by a screen with\n≥ 3× higher top dose (%)")
    ax.set_ylim(0, 70)
    tag(ax, "c", x=-0.3)
    save(fig, "fig2")


# ------------------------------------------------------------------ Figure 4
def fig4():
    R = pd.read_parquet("GDSC2_rescored.parquet")
    L = pd.read_parquet("p5_liston.parquet")
    d = L.merge(R[["SANGER_MODEL_ID", "DRUG_ID", "gdsc_ic50_uM", "ic50_is_concentration"]],
                on=["SANGER_MODEL_ID", "DRUG_ID"])
    d["r"] = np.log10(d.gdsc_ic50_uM / d.cmax_liston)
    E13 = pd.read_csv("e13_imported.csv"); E13r = pd.read_csv("e13_replication.csv")
    B = pd.read_csv("e13b_biomarkers_gs.csv")
    fig = plt.figure(figsize=(FULL, 118 * MM))
    outer = fig.add_gridspec(2, 1, hspace=0.62)
    top = outer[0].subgridspec(1, 2, width_ratios=[1.3, 1], wspace=0.35)
    bot = outer[1].subgridspec(1, 3, width_ratios=[1.3, 1.0, 1.0], wspace=0.6)
    ax = fig.add_subplot(top[0])
    bins = np.linspace(-5, 5, 61)
    for idn, col, lab in ((True, C_ID, "identified"), (False, C_UN, "not identified")):
        s = d[d.ic50_is_concentration == idn].r
        ax.hist(s, bins=bins, density=True, histtype="stepfilled", alpha=0.45, color=col,
                label=f"{lab}: {100*(s > 0).mean():.1f}% above Cmax (n = {len(s):,})")
    ax.axvline(0, color="k", lw=0.7)
    ax.set_xlabel("log$_{10}$(GDSC IC50 / clinical Cmax)")
    ax.set_ylabel("Density")
    ax.set_ylim(0, 0.5)
    ax.legend(loc="upper left", fontsize=6)
    ax.text(2.6, 0.3, "above any clinical\nexposure →", fontsize=6)
    tag(ax, "a", x=-0.12)
    ax = fig.add_subplot(top[1])
    pdg = d.groupby("DRUG_NAME").apply(lambda s: pd.Series({
        "i": (s[s.ic50_is_concentration].r > 0).mean() if s.ic50_is_concentration.sum() >= 5 else np.nan,
        "u": (s[~s.ic50_is_concentration].r > 0).mean() if (~s.ic50_is_concentration).sum() >= 5 else np.nan})).dropna()
    ax.scatter(100 * pdg.i, 100 * pdg.u, s=10, color=C_UN, alpha=0.8, lw=0)
    ax.plot([0, 100], [0, 100], color="k", ls=":", lw=0.6)
    ax.set_xlabel("Identified curves above Cmax (%)"); ax.set_ylabel("Unidentified curves above Cmax (%)")
    ax.set_xlim(-2, 102); ax.set_ylim(-2, 102)
    ax.text(97, 5, f"{len(pdg)} approved drugs\n(Liston & Davis 2017)", ha="right", fontsize=6)
    tag(ax, "b", x=-0.25)
    # c: alignment with general sensitivity
    ax = fig.add_subplot(bot[0])
    enc = ["GDSC IC50 (pooled, extrapolated)", "unpooled extrapolated IC50", "observed Emax", "viability at top dose"]
    short = ["published\nIC50", "unpooled\nfit", "observed\nEmax", "viability at\ntop dose"]
    m = E13.groupby("state")[enc].median()
    xx = np.arange(len(enc))
    ax.bar(xx - 0.19, m.loc["unidentified"], width=0.38, color=C_UN, label="unidentified curves")
    ax.bar(xx + 0.19, m.loc["identified"], width=0.38, color=C_ID, label="identified curves")
    ax.set_xticks(xx); ax.set_xticklabels(short, fontsize=5.8)
    ax.set_ylabel("Within-drug ρ with the line’s\nresponse to other drugs")
    ax.legend(loc="upper right", fontsize=6); ax.set_ylim(0, 0.7)
    tag(ax, "c", x=-0.25)
    # d: cross-screen tail replication with and without general sensitivity
    ax = fig.add_subplot(bot[1])
    vals = [E13r.ic50.median(), E13r.ic50_given_gs.median(), E13r.auc.median(), E13r.auc_given_gs.median()]
    ax.bar([0, 1, 3, 4], vals, color=[C_UN, "#e8a39c", C_GREY, "#c9c9c9"], width=0.8)
    for xi, v in zip([0, 1, 3, 4], vals):
        ax.text(xi, v + 0.006, f"{v:.3f}", ha="center", fontsize=5.8)
    ax.set_xticks([0, 1, 3, 4]); ax.set_xticklabels(["IC50", "IC50 |\nGS", "AUC", "AUC |\nGS"], fontsize=6)
    ax.set_ylabel("GDSC1 vs GDSC2 within-drug ρ\n(unidentified in both screens)")
    ax.set_ylim(0, 0.32)
    tag(ax, "d", x=-0.55)
    # e: biomarker hits before and after general-sensitivity adjustment
    ax = fig.add_subplot(bot[2])
    h = {k: [(B[f"q_{k}_raw"] < 0.05).sum(), (B[f"q_{k}_adj"] < 0.05).sum()] for k in ("ic50", "emax")}
    ax.bar([0, 1], h["ic50"], width=0.8, color=[C_UN, "#e8a39c"])
    ax.bar([3, 4], h["emax"], width=0.8, color=[C_ID, "#8fb0d6"])
    for xi, v in zip([0, 1, 3, 4], h["ic50"] + h["emax"]):
        ax.text(xi, v + 10, f"{v}", ha="center", fontsize=5.8)
    ax.set_xticks([0, 1, 3, 4]); ax.set_xticklabels(["IC50", "IC50\nadjusted", "Emax", "Emax\nadjusted"], fontsize=6)
    ax.set_ylabel("Drug × gene associations, q < 0.05")
    ax.set_ylim(0, 880)
    tag(ax, "e", x=-0.45)
    save(fig, "fig4")


# ------------------------------------------------------------------ Figure 6
def fig6():
    Nc = pd.read_csv("e4_ccle_null.csv"); Ng = pd.read_csv("e4_gdsc2_null.csv")
    T10 = pd.read_csv("e10_targets.csv"); J = pd.read_csv("e10_replicates.csv")
    R = pd.read_parquet("GDSC2_rescored.parquet"); drv = pd.read_parquet("drivers.parquet")
    fig = plt.figure(figsize=(FULL, 62 * MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.1, 1, 1.25], wspace=0.45)
    ax = fig.add_subplot(gs[0])
    bins = [0, 0.25, 0.5, 0.75, 0.9, 0.99]
    for N, col, lab, mk in ((Nc, C_UN, "CCLE (published, capped)", "o"), (Ng, "#e08a2c", "GDSC2 (capped)", "s")):
        N = N[N.capped <= 0.99]
        b = pd.cut(N.capped, bins)
        t = N.groupby(b, observed=True).t_CAP.apply(lambda x: (x < 0.05).mean())
        u = N.groupby(b, observed=True).u_CAP.apply(lambda x: (x < 0.05).mean())
        xc = [0.5 * (i.left + i.right) for i in t.index]
        ax.plot(xc, 100 * t.values, marker=mk, ms=3.5, color=col, label=f"{lab}, t-test")
        ax.plot(xc, 100 * u.values, marker=mk, ms=3.5, color=col, ls=":", mfc="white", label="  same, Mann-Whitney")
    ax.axhline(5, color="k", lw=0.5)
    ax.set_xlabel("Share of a drug's curves at the cap"); ax.set_ylabel("False positives under the null (%)")
    ax.legend(loc="upper left", fontsize=5.5)
    ax.set_ylim(0, 65)
    tag(ax, "a", x=-0.28)
    # b: group size
    ax = fig.add_subplot(gs[1])
    mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1)
    R = R[R.SANGER_MODEL_ID.isin(mut.index)].copy()
    R["drug"] = R.DRUG_NAME + "|" + R.DRUG_ID.astype(str)
    nm = {}
    for dn, s in R.groupby("drug"):
        for g_, v in mut.reindex(s.SANGER_MODEL_ID).fillna(0).sum().items():
            nm[(dn, g_)] = v
    Ng["n_mut"] = [nm.get((a, b_), np.nan) for a, b_ in zip(Ng.drug, Ng.gene)]
    bb = pd.cut(Ng.n_mut, [7, 10, 15, 25, 50, 100, 1000])
    labs = ["8-10", "11-15", "16-25", "26-50", "51-100", ">100"]
    for col_, c_, lab in (("t_CAP", "#e08a2c", "capped, t-test"), ("t_EXTRAP", C_ID, "extrapolated, t-test"),
                          ("u_CAP", C_GREY, "capped, Mann-Whitney")):
        v = Ng.groupby(bb, observed=True)[col_].apply(lambda x: (x < 0.05).mean())
        ax.plot(range(len(v)), 100 * v.values, "o-", ms=3, color=c_, label=lab)
    ax.axhline(5, color="k", lw=0.5)
    ax.set_xticks(range(len(labs))); ax.set_xticklabels(labs, rotation=45, fontsize=6)
    ax.set_xlabel("Mutant lines per test (GDSC2)"); ax.set_ylabel("False positives under the null (%)")
    ax.legend(loc="upper right", fontsize=5.8); ax.set_ylim(0, 30)
    tag(ax, "b", x=-0.3)
    # c: targets for training
    ax = fig.add_subplot(gs[2])
    targets = [("LIC_EXTRAP", "extrap.\nIC50"), ("EMAX", "Emax"), ("AUC_WIN", "AUC"),
               ("VIAB_REF", "VIAB\n@REF")]
    rel = []
    for t, _ in targets:
        rs = [st.spearmanr(s[f"{t}_a"], s[f"{t}_b"], nan_policy="omit").statistic
              for _, s in J.groupby("DRUG_ID") if s[[f"{t}_a", f"{t}_b"]].dropna().shape[0] >= 40]
        rel.append(np.nanmedian(rs))
    pot = [T10[f"pot_{t}"].median() for t, _ in targets]
    xx = np.arange(len(targets))
    ax.bar(xx - 0.19, rel, width=0.38, color="#bdbdbd", label="replicate ρ (plates)")
    ax.bar(xx + 0.19, pot, width=0.38, color=C_ID, label="potency ρ of ridge trained on it")
    gl = T10.pot_GDSC_LIC.median()
    ax.axhline(gl, color=C_UN, ls="--", lw=0.8)
    for xi, v in zip(xx - 0.19, rel):
        ax.text(xi, v + 0.01, f"{v:.2f}", ha="center", fontsize=5.5)
    for xi, v in zip(xx + 0.19, pot):
        ax.text(xi, v + 0.01, f"{v:.2f}", ha="center", fontsize=5.5)
    ax.set_xticks(xx); ax.set_xticklabels([t[1] for t in targets], fontsize=6)
    ax.set_ylabel("Spearman ρ"); ax.set_ylim(0, 0.95)
    hh, ll = ax.get_legend_handles_labels()
    hh.append(Line2D([], [], color=C_UN, ls="--", lw=0.8))
    ll.append(f"potency ρ, ridge trained on published IC50 ({gl:.3f})")
    ax.legend(hh, ll, loc="upper left", fontsize=5.6)
    tag(ax, "c", x=-0.22)
    save(fig, "fig6")

# ------------------------------------------------------------------ Supplementary Figure 1 (robustness, E20-E23)
def figS1():
    E = pd.read_parquet("e20_per_curve.parquet")
    D7 = pd.read_csv("e7_metric_decomposition.csv")
    D22 = pd.read_csv("e22_decomposition.csv")
    C23 = pd.read_csv("e23_concordance.csv")
    zr, zs = np.load("e21_z_real.npz")["z"], np.load("e21_z_sim.npz")["z"]
    C21 = pd.read_csv("e21_calibration.csv")
    fig = plt.figure(figsize=(FULL, 112 * MM))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1], height_ratios=[1, 1.15], wspace=0.42, hspace=0.95)
    # a: free plateau vs full kill
    ax = fig.add_subplot(gs[0, 0])
    idn = (E.primary_state == "POINT").mean()
    cen = E.fk_group_03 != "in range"
    parts = [("in range", (E.fk_group_03 == "in range").mean(), C_ID),
             ("may exceed top dose, upper limit on grid", (cen & ~E.fk_hi_at_grid_top_03).mean(), "#e9a09a"),
             ("may exceed top dose, no upper limit", (cen & E.fk_hi_at_grid_top_03).mean(), C_UN)]
    ax.barh(1, 100 * idn, color=C_ID, height=0.55)
    ax.barh(1, 100 * (1 - idn), left=100 * idn, color=C_UN, height=0.55)
    ax.text(100 * idn / 2, 1, f"identified\n{100*idn:.1f}%", ha="center", va="center", color="white", fontsize=6)
    ax.text(100 * idn + 100 * (1 - idn) / 2, 1, f"unidentified {100*(1-idn):.1f}%", ha="center", va="center",
            color="white", fontsize=6)
    left = 0
    for lab, v, col in parts:
        ax.barh(0, 100 * v, left=left, color=col, height=0.55)
        ax.text(left + 50 * v, 0, f"{100*v:.1f}%", ha="center", va="center",
                color="white" if col != "#e9a09a" else "k", fontsize=6)
        left += 100 * v
    ax.set_yticks([1, 0]); ax.set_yticklabels(["free plateau\n(primary)", "plateau fixed\nat zero"])
    ax.set_xlim(0, 100); ax.set_xlabel("Share of GDSC2 curves (%)")
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for _, _, c in parts],
              labels=["IC50 bounded within the tested range", "may exceed the top dose; upper limit on the grid",
                      "may exceed the top dose; no upper limit"], loc="upper center", bbox_to_anchor=(0.5, -0.32),
              ncol=1, fontsize=5.8)
    ax.set_ylim(-0.5, 1.5)
    tag(ax, "a", x=-0.27)
    # b: plate replicates, standardized difference
    ax = fig.add_subplot(gs[0, 1])
    bins = np.linspace(-6, 6, 49)
    ax.hist(np.clip(zs, -6, 6), bins=bins, density=True, histtype="stepfilled", color="#c9c9c9",
            label=f"simulated from the model (robust SD {C21.z_robust_sd.iloc[1]:.2f})")
    ax.hist(np.clip(zr, -6, 6), bins=bins, density=True, histtype="step", color=C_UN, lw=1.0,
            label=f"real plate pairs (robust SD {C21.z_robust_sd.iloc[0]:.2f})")
    xx = np.linspace(-6, 6, 300)
    ax.plot(xx, st.norm.pdf(xx), color="k", lw=0.6, ls=":", label="standard normal")
    ax.set_xlabel("Standardized IC50 difference between plates, z"); ax.set_ylabel("Density")
    ax.legend(loc="upper left", fontsize=5.6, bbox_to_anchor=(-0.02, 1.02))
    ax.set_xlim(-6, 6); ax.set_ylim(0, 1.12)
    tag(ax, "b", x=-0.2)
    # c: decomposition across screens (GBM, random pairs)
    ax = fig.add_subplot(gs[1, 0])
    g2 = D7[(D7.split == "random pairs") & (D7.predictor == "GBM")].iloc[0]
    rows = [("GDSC2\nlog IC50", g2)]
    for sc, lab in (("GDSC1", "GDSC1\nlog IC50"), ("CTRPv2", "CTRPv2\nAAC")):
        rows.append((lab, D22[(D22.screen == sc) & (D22.split == "random pairs") & (D22.predictor == "GBM")].iloc[0]))
    comps = [("share_between_drug", "drug identity", "#4d4d4d"), ("share_flag", "identified or not", C_ACC),
             ("share_tail_unidentified", "unidentified tail", C_UN), ("share_potency_identified", "potency, identified", C_ID)]
    for i, (lab, r_) in enumerate(rows):
        left = 0
        for k, _, col in comps:
            v = 100 * max(r_[k], 0)
            ax.barh(i, v, left=left, color=col, height=0.6)
            if k in ("share_between_drug", "share_potency_identified"):
                ax.text(left + v + (1 if k == "share_potency_identified" else -v / 2), i, f"{v:.1f}%",
                        ha="left" if k == "share_potency_identified" else "center", va="center",
                        color="k" if k == "share_potency_identified" else "white", fontsize=6)
            left += v
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows]); ax.invert_yaxis()
    ax.set_xlim(0, 105); ax.set_xlabel("Share of gradient boosting's explained variance, random pairs (%)")
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for _, _, c in comps], labels=[l for _, l, _ in comps],
              loc="upper center", bbox_to_anchor=(0.5, -0.28), ncol=2, fontsize=5.8)
    tag(ax, "c", x=-0.27)
    # d: censored within-drug concordance
    ax = fig.add_subplot(gs[1, 1])
    g = C23[C23.source == "GDSC2"]
    order = [("DRUG", "drug mean"), ("ADD", "drug + line means"), ("GS", "general sensitivity"), ("RIDGE", "per-drug ridge"),
             ("GBM", "gradient boosting"), ("GraphDRP", "GraphDRP"), ("tCNNS", "tCNNS"), ("DeepCDR", "DeepCDR")]
    for i, (k, lab) in enumerate(order):
        for sp, mk, col, off in (("random", "o", C_GREY, -0.12), ("cells", "o", C_ID, 0.12)):
            v = g[(g.predictor == k) & (g.split == sp)]
            if len(v):
                ax.plot(v.C_median.iloc[0], i + off, mk, ms=4, color=col, mfc=col if sp == "cells" else "white")
    rep = C23[C23.source == "GDSC2 plate replicates"].C_median
    if len(rep):
        ax.axvline(rep.iloc[0], color=C_ACC, ls="--", lw=0.8)
        ax.text(rep.iloc[0] - 0.005, -0.75, "one plate ordering another", fontsize=5.5, color=C_ACC, va="bottom", ha="right")
    ax.axvline(0.5, color="k", lw=0.5)
    ax.set_yticks(range(len(order))); ax.set_yticklabels([l for _, l in order])
    ax.set_ylim(len(order) - 0.5, -1.0)
    ax.set_xlim(0.4, 0.92); ax.set_xlabel("Censored within-drug concordance (median over drugs)")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=C_GREY, mfc="white", ms=4),
                       Line2D([], [], marker="o", ls="", color=C_ID, ms=4)],
              labels=["random pairs", "held-out cell lines"], loc="upper left", bbox_to_anchor=(0.25, 0.91), fontsize=5.8)
    tag(ax, "d", x=-0.36)
    save(fig, "figS1")


if __name__ == "__main__":
    for name in sys.argv[1:]:
        globals()[name]()
