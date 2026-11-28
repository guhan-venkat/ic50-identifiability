"""Pre-empt the obvious rebuttal: 'capping is fine, you just used the wrong test.'

A Welch t-test is known to misbehave when a variable has a large point mass. If a rank-based
test restores calibration, the finding is narrower ("capping requires rank tests"). If the
inflation persists, capping is broken regardless of the test.

Null: permute mutation labels within drug (breaks association, preserves the response
distribution). Both conventions see the SAME permuted labels. Repeat over several seeds.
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
R["emaxobs"] = R.emax_obs

cnt = drv.gene_symbol.value_counts()
genes = cnt[cnt >= 15].index.tolist()[:60]
mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1).reindex(columns=genes, fill_value=0)
drugs = [d for d, s in R.groupby("DRUG_NAME")
         if len(s) >= 300 and s.ic50_is_concentration.sum() >= 30]

ARMS = [("EXTRAP", "extrap"), ("CAP", "cap"), ("EMAXOBS", "emaxobs")]
TESTS = [("Welch t", lambda a, b: st.ttest_ind(a, b, equal_var=False).pvalue),
         ("Mann-Whitney", lambda a, b: st.mannwhitneyu(a, b, alternative="two-sided").pvalue)]

print(f"drugs {len(drugs)}, genes {len(genes)}\n")
print(f"{'test':<15}{'arm':<10}{'raw p<0.05':>12}{'q<0.05':>10}{'n':>9}   (expected 5.00% / ~0%)")
print("-" * 70)
summary = {}
for tname, tfun in TESTS:
    for arm, col in ARMS:
        rates_raw, rates_q, ns = [], [], []
        for seed in (0, 1, 2):
            rng = np.random.default_rng(seed)
            ps = []
            for d in drugs:
                s = R[R.DRUG_NAME == d]
                m = mut.reindex(s.SANGER_MODEL_ID).fillna(0)
                y = s[col].to_numpy(float)
                ok = np.isfinite(y)
                for g in genes:
                    v = m[g].to_numpy().copy()
                    rng.shuffle(v)
                    a, b = (v == 1) & ok, (v == 0) & ok
                    if a.sum() < 8 or b.sum() < 8:
                        continue
                    try:
                        p = tfun(y[a], y[b])
                    except Exception:
                        p = 1.0
                    ps.append(p if np.isfinite(p) else 1.0)
            p = np.array(ps)
            q = np.minimum.accumulate((np.sort(p) * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
            q = q[np.argsort(np.argsort(p))]
            rates_raw.append(100 * (p < 0.05).mean())
            rates_q.append(100 * (q < 0.05).mean())
            ns.append(len(p))
        summary[(tname, arm)] = (np.mean(rates_raw), np.mean(rates_q))
        print(f"{tname:<15}{arm:<10}{np.mean(rates_raw):>11.2f}%{np.mean(rates_q):>9.2f}%"
              f"{int(np.mean(ns)):>9,}")

print("\n" + "=" * 70)
print("VERDICT")
print("=" * 70)
for tname, _ in TESTS:
    e = summary[(tname, "EXTRAP")][0]
    c = summary[(tname, "CAP")][0]
    print(f"  {tname:<14} EXTRAP {e:5.2f}%   CAP {c:5.2f}%   inflation {c/e:.2f}x")
mw_cap = summary[("Mann-Whitney", "CAP")][0]
if abs(mw_cap - 5.0) < 1.0:
    print("\n  => A rank test RESTORES calibration. The finding narrows to:")
    print("     'capping is usable, but only with rank-based statistics'.")
else:
    print("\n  => Inflation PERSISTS under a rank test. Capping is not rescued by changing the")
    print("     statistic; the point mass destroys the information itself.")
