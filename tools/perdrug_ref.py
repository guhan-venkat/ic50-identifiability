"""Viability at a per-drug reference concentration, compared genome-wide with other measures.

VIAB@1uM failed genome-wide because one global reference does not suit a panel spanning
nanomolar to millimolar potencies. A per-drug reference inside each drug's tested range avoids
this.

Three candidate per-drug references, all defined without extrapolation:
  REF_MED   - the drug's median established IC50 (its own potency scale)
  REF_MID   - the geometric midpoint of the tested range
  REF_STEEP - the concentration where the drug's median viability curve is steepest
              (where cell lines differ most)

REF_MED and REF_STEEP are compared genome-wide against EXTRAP, EMAX and VIAB1 on the same
31,497 tests. REF_MID is computed and its coverage printed, but it is not tested.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st

warnings.filterwarnings("ignore")

cur = pd.read_parquet("curves.parquet")
R = pd.read_parquet("GDSC2_rescored.parquet")
nm = R[["DRUG_ID", "DRUG_NAME"]].drop_duplicates()
cur = cur.merge(nm, on="DRUG_ID", how="left")

# reference concentrations per drug
refs = {}
for d, s in R.groupby("DRUG_NAME"):
    est = s.loc[s.ic50_is_concentration, "gdsc_ic50_uM"]
    lo, hi = s.min_conc_uM.median(), s.max_conc_uM.median()
    med = float(est.median()) if len(est) >= 20 else np.nan
    mid = float(np.sqrt(lo * hi))
    refs[d] = dict(ref_med=np.clip(med, lo, hi) if np.isfinite(med) else mid,
                   ref_mid=mid, lo=lo, hi=hi)
# steepest point of the drug's median curve
for d, s in cur.groupby("DRUG_NAME", observed=True):
    prof = s.groupby("CONC", observed=True)["viab"].median()
    if len(prof) < 4:
        continue
    x = np.log10(prof.index.to_numpy()); y = prof.to_numpy()
    dydx = np.gradient(y, x)
    refs.setdefault(d, {})["ref_steep"] = float(10 ** x[np.argmin(dydx)])
RF = pd.DataFrame(refs).T
print("per-drug reference concentrations (uM):")
for c in ("ref_med", "ref_mid", "ref_steep"):
    if c in RF:
        print(f"  {c:<10} median {RF[c].median():8.3g}   p10 {RF[c].quantile(.1):8.3g}"
              f"   p90 {RF[c].quantile(.9):8.3g}")

# viability interpolated at each per-drug reference
vals = {c: {} for c in ("ref_med", "ref_mid", "ref_steep")}
for (m, did), s in cur.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True):
    dn = s["DRUG_NAME"].iloc[0]
    if dn not in refs:
        continue
    x = np.log10(s["CONC"].to_numpy()); y = s["viab"].to_numpy()
    for c in vals:
        r = refs[dn].get(c, np.nan)
        if np.isfinite(r):
            lc = np.log10(r)
            if x[0] <= lc <= x[-1]:
                vals[c][(m, did)] = float(np.interp(lc, x, y))
V = pd.DataFrame({c: pd.Series(vals[c]) for c in vals})
V.index = pd.MultiIndex.from_tuples(V.index, names=["SANGER_MODEL_ID", "DRUG_ID"])
M = R.merge(V.reset_index(), on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
M["extrap"] = np.log10(M.gdsc_ic50_uM)
F = pd.read_parquet("fixedconc.parquet")[["SANGER_MODEL_ID", "DRUG_ID", "viab_1.0"]]
M = M.merge(F, on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
for c in vals:
    print(f"  coverage {c:<10} {100*M[c].notna().mean():5.1f}%")

drv = pd.read_parquet("drivers.parquet")
cnt = drv.gene_symbol.value_counts()
genes = cnt[cnt >= 15].index.tolist()
mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1).reindex(columns=genes, fill_value=0)
ARMS = [("EXTRAP", "extrap", -1), ("EMAX", "emax_obs", +1), ("VIAB1", "viab_1.0", -1),
        ("REF_MED", "ref_med", -1), ("REF_STEEP", "ref_steep", -1)]
drugs = [d for d, s in M.groupby("DRUG_NAME")
         if len(s) >= 300 and s.ic50_is_concentration.sum() >= 30]
rows = []
for d in drugs:
    s = M[M.DRUG_NAME == d]
    mm = mut.reindex(s.SANGER_MODEL_ID).fillna(0)
    for g in genes:
        v = mm[g].to_numpy()
        rec = dict(drug=d, gene=g)
        ok_all = True
        for lab, col, sign in ARMS:
            y = s[col].to_numpy(float)
            ok = np.isfinite(y)
            a, b = y[(v == 1) & ok], y[(v == 0) & ok]
            if len(a) < 10 or len(b) < 10:
                ok_all = False; break
            u = st.mannwhitneyu(a, b, alternative="two-sided")
            A = (1 - u.statistic / (len(a) * len(b))) if sign < 0 else u.statistic / (len(a) * len(b))
            rec[f"p_{lab}"], rec[f"A_{lab}"] = u.pvalue, A
        if ok_all:
            rows.append(rec)
A = pd.DataFrame(rows)
print(f"\ntests where every measure is defined: {len(A):,}   drugs {A.drug.nunique()}\n")
print("genome-wide tests, per-drug references against the global one")
print(f"  {'measure':<12}{'significant q<0.05':>20}{'vs EXTRAP':>12}{'rho w/ EXTRAP':>16}{'sign flips':>12}")
for lab, _, _ in ARMS:
    p = A[f"p_{lab}"].to_numpy()
    q = np.minimum.accumulate((np.sort(p) * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    A[f"q_{lab}"] = q[np.argsort(np.argsort(p))]
    A[f"z_{lab}"] = np.sign(A[f"A_{lab}"] - 0.5) * st.norm.isf(np.clip(p, 1e-300, 1) / 2)
ne = int((A.q_EXTRAP < 0.05).sum())
for lab, _, _ in ARMS:
    n = int((A[f"q_{lab}"] < 0.05).sum())
    rho = st.spearmanr(A.z_EXTRAP, A[f"z_{lab}"]).statistic
    both = (A.p_EXTRAP < 0.01) & (A[f"p_{lab}"] < 0.01)
    fl = (np.sign(A.loc[both, "A_EXTRAP"] - .5) != np.sign(A.loc[both, f"A_{lab}"] - .5)).mean() if both.sum() else 0
    print(f"  {lab:<12}{n:>20,}{n/ne:>12.2f}x{rho:>16.3f}{100*fl:>11.2f}%")
A.to_csv("perdrug_ref.csv", index=False)
print("\nwrote perdrug_ref.csv")
