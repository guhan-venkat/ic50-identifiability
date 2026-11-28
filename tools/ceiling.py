"""A reliability ceiling for drug-response prediction.

104,623 pairs are measured twice, in two independent screens. That gives a test-retest
reliability per drug, and reliability bounds what any predictor can achieve:

  if X1, X2 are noisy measures of a true value T with reliability rho = r(X1, X2),
  then for any predictor P,  r(P, X1) = r(P, T) * r(T, X1) <= sqrt(rho).

Models are evaluated within drug across cell lines, so reliability is computed the same way.
Comparing achieved performance with that ceiling shows whether drug-response prediction is
limited by the models or by the benchmark.
"""
import numpy as np
import pandas as pd
from scipy import stats as st

m = pd.read_parquet("replication.parquet")
m["ident_both"] = (~m.cens1) & (m.state == "POINT")
m["ident_neither"] = m.cens1 & (m.state != "POINT")

rows = []
for d, s in m.groupby("DRUG_NAME"):
    if len(s) < 60:
        continue
    ok = np.isfinite(s.l1) & np.isfinite(s.l2)
    if ok.sum() < 60:
        continue
    r_all = st.spearmanr(s.l1[ok], s.l2[ok]).statistic
    b = s[s.ident_both]
    n = s[s.ident_neither]
    r_b = st.spearmanr(b.l1, b.l2).statistic if len(b) >= 30 else np.nan
    r_n = st.spearmanr(n.l1, n.l2).statistic if len(n) >= 30 else np.nan
    rows.append(dict(drug=d, n=int(ok.sum()), rel_all=r_all, n_both=len(b), rel_both=r_b,
                     n_neither=len(n), rel_neither=r_n,
                     frac_ident=(s.state == "POINT").mean()))
R = pd.DataFrame(rows)
print(f"drugs with >=60 pairs measured in both screens: {len(R)}\n")

print("within-drug test-retest reliability (Spearman, GDSC1 vs GDSC2, same cell lines)")
for lab, col, ncol in [("all pairs", "rel_all", "n"),
                       ("both screens established IC50", "rel_both", "n_both"),
                       ("neither established", "rel_neither", "n_neither")]:
    v = R[col].dropna()
    print(f"  {lab:<32} drugs={len(v):>4}   median rho = {v.median():.3f}"
          f"   IQR [{v.quantile(.25):.3f}, {v.quantile(.75):.3f}]")

print("\nreliability ceiling and achieved performance")
rel = R.rel_all.median()
rel_b = R.rel_both.dropna().median()
ach = 0.318          # docs/06: best held-out-cell-line potency Spearman, STANDARD tuned
ach_id = 0.318
print(f"  median within-drug reliability, all pairs        rho = {rel:.3f}"
      f"   -> ceiling sqrt(rho) = {np.sqrt(max(rel,0)):.3f}")
print(f"  median within-drug reliability, established only rho = {rel_b:.3f}"
      f"   -> ceiling sqrt(rho) = {np.sqrt(max(rel_b,0)):.3f}")
print(f"\n  best achieved in this project (held-out cell lines, potency on identified pairs):"
      f" {ach_id:.3f}")
print(f"  that is {100*ach_id/np.sqrt(max(rel_b,1e-9)):.0f}% of the reliability ceiling")

print("\n  drugs with the highest reliability:")
print(R.dropna(subset=["rel_both"]).nlargest(8, "rel_both")[
    ["drug", "n", "rel_all", "n_both", "rel_both", "frac_ident"]].to_string(
    index=False, float_format=lambda v: f"{v:.3f}"))
print("\n  drugs with the lowest reliability:")
print(R.dropna(subset=["rel_both"]).nsmallest(8, "rel_both")[
    ["drug", "n", "rel_all", "n_both", "rel_both", "frac_ident"]].to_string(
    index=False, float_format=lambda v: f"{v:.3f}"))

print("\n  reliability against the identified fraction of the drug:")
ok = R.dropna(subset=["rel_both"])
print(f"    Spearman(frac_identified, within-drug reliability) = "
      f"{st.spearmanr(ok.frac_ident, ok.rel_both).statistic:+.3f}"
      f"   (n={len(ok)} drugs)")
R.to_csv("reliability.csv", index=False)
print("\nwrote reliability.csv")
