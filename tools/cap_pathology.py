"""Why does capping produce 5x more 'significant' associations while recovering known biology worse?

Hypothesis: capping collapses every censored curve onto one value. That creates a large point mass,
which SHRINKS the within-group variance. A t-test divides by that variance, so the statistic
inflates even when nothing has changed biologically. Capping does not find more signal - it
manufactures significance out of ties.

Three tests:
  1. do CAP's excess hits concentrate in drugs with MORE censoring?
  2. does the within-group SD actually collapse under capping?
  3. a NULL test: permute the mutation labels. A convention that only reflects real signal should
     yield ~5% false positives at q<0.05 whichever way it encodes the response. If capping inflates
     variance-driven significance, its false-positive rate will be higher.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st

warnings.filterwarnings("ignore")

A = pd.read_csv("convention.csv")
R = pd.read_parquet("GDSC2_rescored.parquet")
drv = pd.read_parquet("drivers.parquet")
R["extrap"] = np.log10(R.gdsc_ic50_uM)
R["cap"] = np.log10(np.minimum(R.gdsc_ic50_uM, R.max_conc_uM))

frac = R.groupby("DRUG_NAME").agg(
    cens=("ic50_is_concentration", lambda s: 1 - s.mean()),
    sd_extrap=("extrap", "std"), sd_cap=("cap", "std")).reset_index().rename(
    columns={"DRUG_NAME": "drug"})
M = A.merge(frac, on="drug", how="left")

print("=" * 76)
print("1. Where are CAP's extra hits?")
print("=" * 76)
only_cap = (M.q_CAP < 0.05) & (M.q_EXTRAP > 0.05)
only_ext = (M.q_EXTRAP < 0.05) & (M.q_CAP > 0.05)
both = (M.q_CAP < 0.05) & (M.q_EXTRAP < 0.05)
print(f"  significant under CAP only   : {int(only_cap.sum()):>6,}  "
      f"median drug censoring {M.loc[only_cap,'cens'].median():.3f}")
print(f"  significant under EXTRAP only: {int(only_ext.sum()):>6,}  "
      f"median drug censoring {M.loc[only_ext,'cens'].median():.3f}")
print(f"  significant under both       : {int(both.sum()):>6,}  "
      f"median drug censoring {M.loc[both,'cens'].median():.3f}")
print(f"  all tests                    : {len(M):>6,}  "
      f"median drug censoring {M.cens.median():.3f}")
u = st.mannwhitneyu(M.loc[only_cap, "cens"].dropna(), M.loc[both, "cens"].dropna())
print(f"  Mann-Whitney (CAP-only vs both) on drug censoring: p = {u.pvalue:.3g}")

print("\n" + "=" * 76)
print("2. Does capping collapse the spread?")
print("=" * 76)
f2 = frac.dropna()
print(f"  median SD of log10 IC50 across cell lines, per drug:")
print(f"    extrapolated : {f2.sd_extrap.median():.3f}")
print(f"    capped       : {f2.sd_cap.median():.3f}"
      f"   ({100*(1-f2.sd_cap.median()/f2.sd_extrap.median()):.0f}% smaller)")
hi = f2[f2.cens > 0.9]
print(f"  for drugs >90% censored (n={len(hi)}):  extrap {hi.sd_extrap.median():.3f}"
      f"   capped {hi.sd_cap.median():.3f}")

print("\n" + "=" * 76)
print("3. NULL TEST — permuted mutation labels; a fair test should give ~5% at q<0.05")
print("=" * 76)
cnt = drv.gene_symbol.value_counts()
genes = cnt[cnt >= 15].index.tolist()
mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1).reindex(columns=genes, fill_value=0)
rng = np.random.default_rng(0)
drugs = [d for d, s in R.groupby("DRUG_NAME")
         if len(s) >= 300 and s.ic50_is_concentration.sum() >= 30]
rows = []
for d in drugs:
    s = R[R.DRUG_NAME == d]
    m = mut.reindex(s.SANGER_MODEL_ID).fillna(0)
    for g in genes[:60]:
        v = m[g].to_numpy().copy()
        rng.shuffle(v)                       # permuted -> no true association
        n1 = int(v.sum())
        if n1 < 8 or n1 > len(s) - 8:
            continue
        rec = {"drug": d, "gene": g}
        for lab, col in [("EXTRAP", "extrap"), ("CAP", "cap")]:
            y = s[col].to_numpy(float)
            ok = np.isfinite(y)
            a, b = (v == 1) & ok, (v == 0) & ok
            rec[f"p_{lab}"] = (st.ttest_ind(y[a], y[b], equal_var=False).pvalue
                               if a.sum() >= 5 and b.sum() >= 5 else 1.0)
        rows.append(rec)
N = pd.DataFrame(rows)
print(f"  permuted tests: {len(N):,}")
for lab in ["EXTRAP", "CAP"]:
    p = np.nan_to_num(N[f"p_{lab}"].to_numpy(), nan=1.0)
    q = np.minimum.accumulate((np.sort(p) * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    q = q[np.argsort(np.argsort(p))]
    print(f"    {lab:<8} false positives at q<0.05: {int((q < 0.05).sum()):>5,} "
          f"= {100*(q<0.05).mean():5.2f}%   |   raw p<0.05: {100*(p<0.05).mean():5.2f}% "
          f"(expected 5.00%)")
N.to_csv("cap_null.csv", index=False)
print("\nwrote cap_null.csv")
