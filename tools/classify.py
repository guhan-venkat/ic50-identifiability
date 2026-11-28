"""Classify every GDSC2 curve by what the data actually constrains, and validate the fit.

Null control FIRST: where the data ARE informative, my independent fit must reproduce
GDSC's own IC50. If it does not, the fit is wrong and nothing downstream counts.
"""
import numpy as np
import pandas as pd

h = pd.read_parquet("hillfit.parquet")
f = pd.read_excel("GDSC2.xlsx")
f["IC50"] = np.exp(f["LN_IC50"])
f["log_ic50_gdsc"] = f["LN_IC50"] / np.log(10)
f["cens_fit"] = f["IC50"] > f["MAX_CONC"]
d = pd.read_parquet("decomposed.parquet")[
    ["SANGER_MODEL_ID", "DRUG_ID", "cens_empirical", "minviab", "viab_at_max", "drop"]]

m = f.merge(h, on=["SANGER_MODEL_ID", "DRUG_ID"], how="inner").merge(
    d, on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
print(f"joined: {len(m):,}\n")

GRID_TOP = h["ic50_ci_hi"].max()
m["ci_width"] = m["ic50_ci_hi"] - m["ic50_ci_lo"]
m["upper_unbounded"] = m["ic50_ci_hi"] >= GRID_TOP - 1e-9

def cls(r):
    if r["no_ic50_compatible"]:
        return "UNINFORMATIVE"
    if r["upper_unbounded"]:
        return "LOWER"
    return "POINT"

m["state"] = m.apply(cls, axis=1)

# ================= NULL CONTROL ====================================
print("=" * 72)
print("CONTROL: does my fit reproduce GDSC's IC50 where the data are informative?")
print("=" * 72)
pt = m[(m.state == "POINT") & m.log_ic50_gdsc.notna()]
best_ic = 0.5 * (pt["ic50_ci_lo"] + pt["ic50_ci_hi"])
r = np.corrcoef(best_ic, pt["log_ic50_gdsc"])[0, 1]
diff = best_ic - pt["log_ic50_gdsc"]
print(f"  POINT curves: n={len(pt):,}")
print(f"  Pearson r (my log10 IC50 vs GDSC's): {r:.4f}")
print(f"  median difference {diff.median():+.3f} log10 units "
      f"({10**abs(diff.median()):.2f}x), IQR [{diff.quantile(.25):+.3f}, {diff.quantile(.75):+.3f}]")
print(f"  within 0.5 log10 (3.2x): {100*(diff.abs()<0.5).mean():.1f}%")
verdict = "PASS" if (r > 0.9 and abs(diff.median()) < 0.3) else "FAIL"
print(f"  => {verdict}")

print("\n  Negative control - the same comparison on UNINFORMATIVE curves,")
print("  where GDSC still reports a number but the data constrain nothing:")
un = m[(m.state == "UNINFORMATIVE") & m.log_ic50_gdsc.notna()]
print(f"    n={len(un):,}  GDSC median log10 IC50 {un.log_ic50_gdsc.median():.2f} "
      f"({10**un.log_ic50_gdsc.median():,.0f} uM), "
      f"median max tested {un.MAX_CONC.median():,.1f} uM")

# ================= THE CLASSIFICATION ====================================
print("\n" + "=" * 72)
print("WHAT THE DATA ACTUALLY CONSTRAIN, per curve")
print("=" * 72)
vc = m["state"].value_counts()
for s in ["POINT", "LOWER", "UNINFORMATIVE"]:
    n = int(vc.get(s, 0))
    print(f"  {s:<14} {n:>7,}  = {100*n/len(m):5.1f}%")
print(f"\n  GDSC reports a finite IC50 for ALL {len(m):,} of them.")

print("\n  Cross-tab against the naive IC50 > MAX_CONC flag:")
print(pd.crosstab(m["state"], m["cens_fit"], margins=True).to_string())

print("\n  Median GDSC-reported IC50 by state (uM), vs max concentration tested:")
for s in ["POINT", "LOWER", "UNINFORMATIVE"]:
    q = m[m.state == s]
    print(f"    {s:<14} IC50 {q.IC50.median():>10,.2f}   MAX_CONC {q.MAX_CONC.median():>8,.2f}"
          f"   ratio {(q.IC50/q.MAX_CONC).median():>8,.1f}x"
          f"   viab@max {q.viab_at_max.median():.3f}")

print("\n  Einf (viability floor the drug can reach) by state:")
for s in ["POINT", "LOWER", "UNINFORMATIVE"]:
    q = m[m.state == s]
    print(f"    {s:<14} median Einf {q.einf.median():.3f}  "
          f"frac with Einf>0.5 {100*(q.einf>0.5).mean():5.1f}%")

m.to_parquet("classified.parquet", index=False)
print("\nwrote classified.parquet")
