"""The extrapolation and capping conventions, applied to the same curves.

GDSC extrapolates an IC50 past the tested range. CCLE caps incomplete curves at the maximum
tested concentration (8 uM in their case). The two are not usually compared on the same data,
because each comes with its own experiment. Here each rule is applied to GDSC2's curves.

  EXTRAP  = GDSC's published LN_IC50                      (extrapolated)
  CAP     = min(IC50, MAX_CONC)                           (CCLE's rule)
  CAPNaN  = IC50 where established, else dropped          (the strict reading)
  EMAXOBS = 1 - min observed viability                    (bounded, model-free)

Prediction, written before running: capping collapses every censored curve onto a single value
and loses the ordering within the censored set. docs/05 showed that extrapolated values are
ordinally informative (rho 0.87 to 0.89 against bounded measures), so capping should perform
worse than extrapolating, although it looks like the safer convention.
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
R["capnan"] = np.where(R.ic50_is_concentration, R.extrap, np.nan)
R["emaxobs"] = R.emax_obs

print(f"curves: {len(R):,}")
print(f"  capping changes the value for {100*(R.extrap>np.log10(R.max_conc_uM)).mean():.1f}% of curves")
ties = R.groupby("DRUG_NAME")["cap"].apply(lambda s: (s == s.max()).mean())
print(f"  after capping, median fraction of a drug's curves sharing the same capped value: "
      f"{ties.median():.3f}")

cnt = drv.gene_symbol.value_counts()
genes = cnt[cnt >= 15].index.tolist()
mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1).reindex(columns=genes, fill_value=0)

ARMS = [("EXTRAP", "extrap", -1), ("CAP", "cap", -1),
        ("CAPNaN", "capnan", -1), ("EMAXOBS", "emaxobs", +1)]

drugs = [d for d, s in R.groupby("DRUG_NAME")
         if len(s) >= 300 and s.ic50_is_concentration.sum() >= 30]
rows = []
for d in drugs:
    s = R[R.DRUG_NAME == d]
    m = mut.reindex(s.SANGER_MODEL_ID).fillna(0)
    for g in genes:
        v = m[g].to_numpy()
        n1 = int(v.sum())
        if n1 < 8 or n1 > len(s) - 8:
            continue
        rec = dict(drug=d, gene=g, n_mut=n1)
        for lab, col, sign in ARMS:
            y = s[col].to_numpy(float)
            ok = np.isfinite(y)
            a, b = (v == 1) & ok, (v == 0) & ok
            if a.sum() < 5 or b.sum() < 5:
                rec[f"p_{lab}"], rec[f"d_{lab}"] = 1.0, 0.0
                continue
            t = st.ttest_ind(y[a], y[b], equal_var=False)
            rec[f"p_{lab}"] = t.pvalue if np.isfinite(t.pvalue) else 1.0
            rec[f"d_{lab}"] = sign * (np.nanmean(y[a]) - np.nanmean(y[b]))
        rows.append(rec)
A = pd.DataFrame(rows)
print(f"\ndrug x gene tests: {len(A):,}\n")

CANON = [("BRAF", ["Dabrafenib", "PLX-4720", "Trametinib", "Selumetinib", "PD0325901"], +1),
         ("EGFR", ["Afatinib", "Osimertinib", "Gefitinib", "Erlotinib"], +1),
         ("PIK3CA", ["Pictilisib", "Taselisib", "Alpelisib", "Buparlisib", "GNE-317"], +1),
         ("TP53", ["Nutlin-3a (-)"], -1)]
print("canonical association recovery under each convention (p-value; * = correct direction)")
print(f"  {'gene/drug':<28}" + "".join(f"{a[0]:>16}" for a in ARMS))
score = {a[0]: [] for a in ARMS}
for gene, dl, want in CANON:
    for dn in dl:
        sub = A[(A.gene == gene) & (A.drug == dn)]
        if not len(sub):
            continue
        r_ = sub.iloc[0]
        line = f"  {gene+'/'+dn[:18]:<28}"
        for lab, _, _ in ARMS:
            p, dd = r_[f"p_{lab}"], r_[f"d_{lab}"]
            good = (dd > 0) == (want > 0)
            line += f"{p:>14.1e}{'*' if good else ' ':>2}"
            score[lab].append(-np.log10(max(p, 1e-300)) * (1 if good else -1))
        print(line)
print("-" * 88)
print(f"  {'mean signed -log10(p)':<28}" + "".join(f"{np.mean(score[a[0]]):>16.2f}" for a in ARMS))
print(f"  {'hits p<0.01, right direction':<28}"
      + "".join(f"{sum(1 for v in score[a[0]] if v>2):>16d}" for a in ARMS))

print("\nall tests")
for lab, _, _ in ARMS:
    p = A[f"p_{lab}"].to_numpy()
    q = np.minimum.accumulate((np.sort(p) * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    A[f"q_{lab}"] = q[np.argsort(np.argsort(p))]
    print(f"  {lab:<10} significant q<0.05: {int((A[f'q_{lab}'] < 0.05).sum()):>6,}")

print("\n  Effect-size agreement with EXTRAP (Spearman of signed z):")
for lab, _, _ in ARMS:
    z = np.sign(A[f"d_{lab}"]) * st.norm.isf(np.clip(A[f"p_{lab}"], 1e-300, 1) / 2)
    A[f"z_{lab}"] = z
for lab, _, _ in ARMS[1:]:
    print(f"    EXTRAP vs {lab:<10} {st.spearmanr(A.z_EXTRAP, A[f'z_{lab}']).statistic:+.3f}")
A.to_csv("convention.csv", index=False)
print("\nwrote convention.csv")
