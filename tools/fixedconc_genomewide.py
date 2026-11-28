"""VIAB@1uM was judged on 15 hand-picked canonical associations. Check it genome-wide.

docs/10 showed that conclusions drawn from a handful of textbook examples can be wrong: capping
looked BETTER than extrapolation on the canonical set and worse across 33,811 tests. Apply the
same standard here before recommending VIAB@1uM.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st

warnings.filterwarnings("ignore")

M = pd.read_parquet("fixedconc.parquet")
drv = pd.read_parquet("drivers.parquet")
M["extrap"] = np.log10(M.gdsc_ic50_uM)
cnt = drv.gene_symbol.value_counts()
genes = cnt[cnt >= 15].index.tolist()
mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1).reindex(columns=genes, fill_value=0)

ARMS = [("EXTRAP", "extrap", -1), ("VIAB1", "viab_1.0", -1), ("EMAX", "emax_obs", +1)]
drugs = [d for d, s in M.groupby("DRUG_NAME")
         if len(s) >= 300 and s.ic50_is_concentration.sum() >= 30]
rows = []
for d in drugs:
    s = M[M.DRUG_NAME == d]
    mm = mut.reindex(s.SANGER_MODEL_ID).fillna(0)
    for g in genes:
        v = mm[g].to_numpy()
        rec = dict(drug=d, gene=g)
        okall = True
        for lab, col, sign in ARMS:
            y = s[col].to_numpy(float)
            ok = np.isfinite(y)
            a, b = y[(v == 1) & ok], y[(v == 0) & ok]
            if len(a) < 10 or len(b) < 10:
                okall = False; break
            u = st.mannwhitneyu(a, b, alternative="two-sided")
            A = (1 - u.statistic / (len(a) * len(b))) if sign < 0 else u.statistic / (len(a) * len(b))
            rec[f"p_{lab}"] = u.pvalue
            rec[f"A_{lab}"] = A
        if okall:
            rows.append(rec)
R = pd.DataFrame(rows)
print(f"drug x gene tests where all three measures are defined: {len(R):,}"
      f"   drugs {R.drug.nunique()}   genes {R.gene.nunique()}\n")

for lab, _, _ in ARMS:
    p = R[f"p_{lab}"].to_numpy()
    q = np.minimum.accumulate((np.sort(p) * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    R[f"q_{lab}"] = q[np.argsort(np.argsort(p))]

print("=" * 74)
print("GENOME-WIDE COMPARISON (Mann-Whitney, tie-aware effect size)")
print("=" * 74)
print(f"  {'measure':<12}{'significant q<0.05':>21}{'median |A-0.5| (sig)':>24}")
for lab, _, _ in ARMS:
    sig = R[f"q_{lab}"] < 0.05
    print(f"  {lab:<12}{int(sig.sum()):>21,}{(R.loc[sig, f'A_{lab}']-0.5).abs().median():>24.4f}")

print("\n  Effect-size agreement with EXTRAP (Spearman of signed z):")
for lab, _, _ in ARMS:
    R[f"z_{lab}"] = np.sign(R[f"A_{lab}"] - 0.5) * st.norm.isf(np.clip(R[f"p_{lab}"], 1e-300, 1) / 2)
for lab in ("VIAB1", "EMAX"):
    print(f"    EXTRAP vs {lab:<8} {st.spearmanr(R.z_EXTRAP, R[f'z_{lab}']).statistic:+.3f}")

print("\n  SIGN FLIPS where both are significant (p<0.01):")
for lab in ("VIAB1", "EMAX"):
    both = (R.p_EXTRAP < 0.01) & (R[f"p_{lab}"] < 0.01)
    flip = (np.sign(R.loc[both, "A_EXTRAP"] - 0.5) != np.sign(R.loc[both, f"A_{lab}"] - 0.5))
    print(f"    EXTRAP vs {lab:<8} both sig: {int(both.sum()):>5,}   opposite: {int(flip.sum()):>4}"
          f" = {100*flip.mean() if both.sum() else 0:.2f}%")

print("\n  Top-500 agreement by p-value:")
t = {lab: set(map(tuple, R.nsmallest(500, f"p_{lab}")[["drug", "gene"]].to_numpy()))
     for lab, _, _ in ARMS}
print(f"    EXTRAP & VIAB1 : {len(t['EXTRAP'] & t['VIAB1'])}/500")
print(f"    EXTRAP & EMAX  : {len(t['EXTRAP'] & t['EMAX'])}/500")

print("\n" + "=" * 74)
print("VERDICT")
print("=" * 74)
nv, ne = int((R.q_VIAB1 < 0.05).sum()), int((R.q_EXTRAP < 0.05).sum())
print(f"  VIAB@1uM finds {nv:,} significant associations vs {ne:,} for extrapolated IC50"
      f"  ({nv/ne:.2f}x)")
print(f"  and agrees with it at Spearman {st.spearmanr(R.z_EXTRAP, R.z_VIAB1).statistic:.3f}"
      f" with {100*((R.p_EXTRAP<0.01)&(R.p_VIAB1<0.01)&(np.sign(R.A_EXTRAP-0.5)!=np.sign(R.A_VIAB1-0.5))).sum()/max(1,((R.p_EXTRAP<0.01)&(R.p_VIAB1<0.01)).sum()):.2f}% sign flips.")
R.to_csv("fixedconc_genomewide.csv", index=False)
print("\nwrote fixedconc_genomewide.csv")
