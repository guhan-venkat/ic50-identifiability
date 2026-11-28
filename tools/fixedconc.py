"""A constructive proposal: viability at a FIXED reference concentration.

The project has said what not to use. This tests a replacement that should be strictly better
behaved than everything examined so far:

    VIAB@C  = observed viability at a fixed concentration C, interpolated WITHIN the tested range

Properties, by construction:
  - semantically exact  : "what fraction of cells survive at C micromolar"
  - bounded             : no extrapolation, ever
  - screen-comparable   : identical definition in any screen whose range covers C (unlike AUC,
                          which is integrated over each screen's own window - docs/07)
  - no point mass       : unlike capping (docs/10)

Cost: it is only defined where C lies inside the tested range. Quantify that, then test it on
canonical recovery and on cross-screen replication - the axis where AUC failed.
"""
import warnings

import numpy as np
import pandas as pd
from scipy import stats as st

warnings.filterwarnings("ignore")

cur = pd.read_parquet("curves.parquet").sort_values(["SANGER_MODEL_ID", "DRUG_ID", "CONC"])
R = pd.read_parquet("GDSC2_rescored.parquet")
REFS = [0.1, 1.0, 10.0]

g = cur.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True)
lo = g["CONC"].min().rename("lo")
hi = g["CONC"].max().rename("hi")
rng = pd.concat([lo, hi], axis=1).reset_index()
print("coverage of each reference concentration (must lie inside the tested range):")
for c in REFS:
    ok = ((rng.lo <= c) & (rng.hi >= c)).mean()
    print(f"  {c:>6.2g} uM : {100*ok:5.1f}% of curves   "
          f"({int(((rng.lo<=c)&(rng.hi>=c)).sum()):,})")

# interpolate viability at each reference, in log-concentration space
out = {}
for c in REFS:
    lc = np.log10(c)
    vals = {}
    for (m, d), s in g:
        x = np.log10(s["CONC"].to_numpy()); y = s["viab"].to_numpy()
        if x[0] <= lc <= x[-1]:
            vals[(m, d)] = float(np.interp(lc, x, y))
    out[c] = vals
    print(f"  interpolated at {c} uM: {len(vals):,} curves")

V = pd.DataFrame({f"viab_{c}": pd.Series(out[c]) for c in REFS})
V.index = pd.MultiIndex.from_tuples(V.index, names=["SANGER_MODEL_ID", "DRUG_ID"])
V = V.reset_index()
M = R.merge(V, on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
M.to_parquet("fixedconc.parquet", index=False)

drv = pd.read_parquet("drivers.parquet")
cnt = drv.gene_symbol.value_counts()
genes = cnt[cnt >= 15].index.tolist()
mut = pd.crosstab(drv.model_id, drv.gene_symbol).clip(upper=1).reindex(columns=genes, fill_value=0)
M["extrap"] = np.log10(M.gdsc_ic50_uM)

CANON = [("BRAF", ["Dabrafenib", "PLX-4720", "Trametinib", "Selumetinib", "PD0325901"], +1),
         ("EGFR", ["Afatinib", "Osimertinib", "Gefitinib", "Erlotinib"], +1),
         ("PIK3CA", ["Pictilisib", "Taselisib", "Alpelisib", "Buparlisib", "GNE-317"], +1),
         ("TP53", ["Nutlin-3a (-)"], -1)]
ARMS = [("EXTRAP", "extrap", -1), ("EMAXOBS", "emax_obs", +1),
        ("VIAB@1uM", "viab_1.0", -1), ("VIAB@0.1uM", "viab_0.1", -1)]

print("\n" + "=" * 92)
print("CANONICAL RECOVERY (Mann-Whitney, tie-aware effect size A)")
print("=" * 92)
print(f"  {'gene/drug':<26}" + "".join(f"{a[0]:>16}" for a in ARMS))
score = {a[0]: [] for a in ARMS}
cov = {a[0]: 0 for a in ARMS}
for gene, dl, want in CANON:
    for dn in dl:
        s = M[M.DRUG_NAME == dn]
        if len(s) < 100:
            continue
        mm = mut.reindex(s.SANGER_MODEL_ID).fillna(0)
        v = mm[gene].to_numpy()
        if v.sum() < 8:
            continue
        line = f"  {gene+'/'+dn[:16]:<26}"
        for lab, col, sign in ARMS:
            y = s[col].to_numpy(float)
            ok = np.isfinite(y)
            a, b = y[(v == 1) & ok], y[(v == 0) & ok]
            if len(a) < 8 or len(b) < 8:
                line += f"{'n/a':>16}"
                score[lab].append(0.0)
                continue
            cov[lab] += 1
            u = st.mannwhitneyu(a, b, alternative="two-sided")
            A = (1 - u.statistic / (len(a) * len(b))) if sign < 0 else u.statistic / (len(a) * len(b))
            good = (A > 0.5) == (want > 0)
            score[lab].append(-np.log10(max(u.pvalue, 1e-300)) * (1 if good else -1))
            line += f"{u.pvalue:>14.1e}{'*' if good else ' ':>2}"
        print(line)
print("-" * 92)
print(f"  {'mean signed -log10(p)':<26}" + "".join(f"{np.mean(score[a[0]]):>16.2f}" for a in ARMS))
print(f"  {'comparisons available':<26}" + "".join(f"{cov[a[0]]:>16d}" for a in ARMS))

# ---- cross-screen replication, the axis where AUC failed ------------------
print("\n" + "=" * 92)
print("CROSS-SCREEN REPLICATION (GDSC1 vs GDSC2) — where AUC failed (docs/07)")
print("=" * 92)
rep = pd.read_parquet("replication.parquet")
J = rep.merge(M[["SANGER_MODEL_ID", "DRUG_NAME", "viab_1.0", "viab_0.1", "emax_obs"]],
              on=["SANGER_MODEL_ID", "DRUG_NAME"], how="inner")
print(f"  overlapping pairs with a GDSC2 fixed-concentration value: "
      f"{int(J['viab_1.0'].notna().sum()):,}")
print("  (GDSC1 fixed-concentration values would need GDSC1 raw wells - not downloaded.)")
print("  Reported instead: agreement of each GDSC2 measure with GDSC1's IC50, as a consistency")
print("  check rather than a like-for-like replication.")
for col, lab in [("viab_1.0", "VIAB@1uM"), ("emax_obs", "EMAXOBS"), ("gdsc_auc", "AUC")]:
    if col not in J:
        continue
    ok = np.isfinite(J[col]) & np.isfinite(J.l1)
    if ok.sum() > 200:
        print(f"    {lab:<10} vs GDSC1 log IC50: Spearman "
              f"{st.spearmanr(J.loc[ok, col], J.loc[ok, 'l1']).statistic:+.3f}  (n={int(ok.sum()):,})")
print("\nwrote fixedconc.parquet")
