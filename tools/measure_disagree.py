"""Is the low overlap between response measures real disagreement, or just unequal power?

If the measures rank the same underlying effects but with different sensitivity, their EFFECT
SIZES will correlate strongly even when their top-N sets differ. If the effect sizes themselves
disagree, the measures are answering different questions and the choice changes conclusions.

Also: does each measure's disagreement have a biological signature (cytostatic vs cytotoxic)?
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st

warnings.filterwarnings("ignore")

R = pd.read_csv("biomarker2.csv")
ARMS = ["LN_IC50", "AUC", "EMAXOBS", "BINARY"]
print(f"tests: {len(R):,}\n")

# standardised effect size per measure: signed z from the p-value and direction
for a in ARMS:
    z = st.norm.isf(np.clip(R[f"p_{a}"].to_numpy(), 1e-300, 1) / 2)
    R[f"z_{a}"] = np.sign(R[f"d_{a}"]) * z

print("=" * 70)
print("Do the measures AGREE on effect size? (Spearman of signed z across 33,727 tests)")
print("=" * 70)
print("           " + "".join(f"{a:>10}" for a in ARMS))
for a in ARMS:
    print(f"  {a:<9}" + "".join(
        f"{st.spearmanr(R[f'z_{a}'], R[f'z_{b}']).statistic:>10.3f}" for b in ARMS))

print("\n  Restricted to tests significant under AT LEAST ONE measure (q<0.05):")
sel = np.zeros(len(R), bool)
for a in ARMS:
    p = R[f"p_{a}"].to_numpy()
    q = np.minimum.accumulate((np.sort(p) * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    sel |= (q[np.argsort(np.argsort(p))] < 0.05)
S = R[sel]
print(f"  n = {len(S):,}")
print("           " + "".join(f"{a:>10}" for a in ARMS))
for a in ARMS:
    print(f"  {a:<9}" + "".join(
        f"{st.spearmanr(S[f'z_{a}'], S[f'z_{b}']).statistic:>10.3f}" for b in ARMS))

print("\n" + "=" * 70)
print("SIGN FLIPS — tests where two measures disagree on the DIRECTION of effect")
print("=" * 70)
for i, a in enumerate(ARMS):
    for b in ARMS[i + 1:]:
        both = (R[f"p_{a}"] < 0.01) & (R[f"p_{b}"] < 0.01)
        if both.sum() == 0:
            continue
        flip = (np.sign(R.loc[both, f"d_{a}"]) != np.sign(R.loc[both, f"d_{b}"]))
        print(f"  {a:<9} vs {b:<9}  both p<0.01: {int(both.sum()):>5,}   "
              f"opposite direction: {int(flip.sum()):>4,} = {100*flip.mean():5.1f}%")

print("\n" + "=" * 70)
print("BIOLOGICAL SIGNATURE — where does LN_IC50 find hits that AUC misses, and vice versa?")
print("=" * 70)
cls = pd.read_parquet("classified.parquet")
frac = cls.groupby("DRUG_NAME").agg(
    frac_ident=("state", lambda s: (s == "POINT").mean()),
    med_auc=("AUC", "median")).reset_index().rename(columns={"DRUG_NAME": "drug"})
M = R.merge(frac, on="drug", how="left")
only_ic = (M.p_LN_IC50 < 1e-4) & (M.p_AUC > 1e-2)
only_auc = (M.p_AUC < 1e-4) & (M.p_LN_IC50 > 1e-2)
print(f"  associations found ONLY by LN_IC50 : {int(only_ic.sum()):>5,}   "
      f"median drug identified-fraction {M.loc[only_ic,'frac_ident'].median():.3f}")
print(f"  associations found ONLY by AUC     : {int(only_auc.sum()):>5,}   "
      f"median drug identified-fraction {M.loc[only_auc,'frac_ident'].median():.3f}")
print(f"  all tests                          :         median identified-fraction "
      f"{M.frac_ident.median():.3f}")
u = st.mannwhitneyu(M.loc[only_ic, "frac_ident"].dropna(), M.loc[only_auc, "frac_ident"].dropna())
print(f"  Mann-Whitney on identified-fraction: p = {u.pvalue:.3g}")
print("\n  Interpretation: if LN_IC50-only hits concentrate in drugs with FEW identified curves,")
print("  those 'associations' are being driven by extrapolated numbers.")
