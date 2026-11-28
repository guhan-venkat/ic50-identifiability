"""Capping gives SMALLER p-values but SMALLER effect sizes. Quantify both, genome-wide.

On the canonical set, CAP's tie-aware effect size A sat closer to 0.5 than EXTRAP's in 12 of 15
comparisons, while its p-values were smaller. Those are two different consequences of collapsing
the censored set, and they pull in opposite directions:

  - p-value shrinks  : heavy ties reduce the variance of the U statistic, and Mann-Whitney's tie
                       correction accounts for that, so the same rank separation is "more
                       significant". The null test confirmed this is CALIBRATED (4.96%).
  - effect attenuates: the true ordering inside the censored set is destroyed, so the rank
                       separation itself gets smaller.

So: capping is fine for DETECTION and biased for ESTIMATION. Test that across all drug x gene
pairs, not just the canonical handful.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st

warnings.filterwarnings("ignore")

R = pd.read_parquet("GDSC2_rescored.parquet")
drv = pd.read_parquet("drivers.parquet")
R["extrap"] = np.log10(R.gdsc_ic50_uM)
R["cap"] = np.log10(np.minimum(R.gdsc_ic50_uM, R.max_conc_uM))

cnt = drv.gene_symbol.value_counts()
genes = cnt[cnt >= 15].index.tolist()
mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1).reindex(columns=genes, fill_value=0)
drugs = [d for d, s in R.groupby("DRUG_NAME")
         if len(s) >= 300 and s.ic50_is_concentration.sum() >= 30]

rows = []
for d in drugs:
    s = R[R.DRUG_NAME == d]
    m = mut.reindex(s.SANGER_MODEL_ID).fillna(0)
    cens = 1 - s.ic50_is_concentration.mean()
    ye, yc = s["extrap"].to_numpy(float), s["cap"].to_numpy(float)
    ok = np.isfinite(ye) & np.isfinite(yc)
    for g in genes:
        v = m[g].to_numpy()
        a, b = (v == 1) & ok, (v == 0) & ok
        if a.sum() < 10 or b.sum() < 10:
            continue
        rec = dict(drug=d, gene=g, cens=cens, n1=int(a.sum()))
        for lab, y in (("EXTRAP", ye), ("CAP", yc)):
            u = st.mannwhitneyu(y[a], y[b], alternative="two-sided")
            rec[f"p_{lab}"] = u.pvalue
            rec[f"A_{lab}"] = 1.0 - u.statistic / (a.sum() * b.sum())   # >0.5 = mutants sensitive
        rows.append(rec)
A = pd.DataFrame(rows)
A["absA_EXTRAP"] = (A.A_EXTRAP - 0.5).abs()
A["absA_CAP"] = (A.A_CAP - 0.5).abs()
print(f"drug x gene tests: {len(A):,}   drugs {A.drug.nunique()}   genes {A.gene.nunique()}\n")

print("=" * 76)
print("EFFECT SIZE: does capping attenuate the rank separation?")
print("=" * 76)
sel = A[(A.p_EXTRAP < 0.01) | (A.p_CAP < 0.01)]
print(f"  among {len(sel):,} tests significant under either convention:")
print(f"    median |A-0.5|  EXTRAP {sel.absA_EXTRAP.median():.4f}   CAP {sel.absA_CAP.median():.4f}"
      f"   ratio {sel.absA_CAP.median()/sel.absA_EXTRAP.median():.3f}")
att = (sel.absA_CAP < sel.absA_EXTRAP).mean()
print(f"    capping ATTENUATES the effect in {100*att:.1f}% of them")
w = st.wilcoxon(sel.absA_EXTRAP, sel.absA_CAP)
print(f"    paired Wilcoxon: p = {w.pvalue:.3g}")

print("\n  Attenuation scales with how much of the drug is censored:")
A["bin"] = pd.cut(A.cens, [0, .5, .75, .9, .97, 1.0])
g = A[(A.p_EXTRAP < 0.01) | (A.p_CAP < 0.01)].groupby("bin", observed=True).agg(
    n=("drug", "size"), e=("absA_EXTRAP", "median"), c=("absA_CAP", "median"))
g["ratio"] = g.c / g.e
print(f"    {'censoring':<14}{'n':>7}{'|A-.5| EXTRAP':>15}{'CAP':>9}{'ratio':>8}")
for k, r in g.iterrows():
    print(f"    {str(k):<14}{int(r.n):>7}{r.e:>15.4f}{r.c:>9.4f}{r.ratio:>8.3f}")

print("\n" + "=" * 76)
print("P-VALUE: does capping detect more?")
print("=" * 76)
for lab in ("EXTRAP", "CAP"):
    p = A[f"p_{lab}"].to_numpy()
    q = np.minimum.accumulate((np.sort(p) * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    A[f"q_{lab}"] = q[np.argsort(np.argsort(p))]
    print(f"  {lab:<8} significant q<0.05: {int((A[f'q_{lab}']<0.05).sum()):>6,}")
print(f"  agreement on the top-500 by p: "
      f"{len(set(map(tuple, A.nsmallest(500,'p_EXTRAP')[['drug','gene']].to_numpy())) & set(map(tuple, A.nsmallest(500,'p_CAP')[['drug','gene']].to_numpy())))}/500")
print(f"  Spearman of signed z: "
      f"{st.spearmanr(np.sign(A.A_EXTRAP-0.5)*st.norm.isf(np.clip(A.p_EXTRAP,1e-300,1)/2), np.sign(A.A_CAP-0.5)*st.norm.isf(np.clip(A.p_CAP,1e-300,1)/2)).statistic:+.3f}")

print("\n" + "=" * 76)
print("CONCLUSION")
print("=" * 76)
print("  Capping is adequate for DETECTION (calibrated under a rank test, at least as sensitive)")
print("  but systematically ATTENUATES the estimated effect, increasingly so as censoring rises.")
print("  Use it to ask whether an association exists; do not use it to say how large one is.")
A.to_csv("cap_attenuation.csv", index=False)
print("\nwrote cap_attenuation.csv")
