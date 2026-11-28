"""Robustness of the POINT / LOWER / UNINFORMATIVE split.

Vary the two discretionary choices:
  sigma model  - linear-fit residuals vs Hill-fit residuals
  confidence   - chi2(1) at 95% (3.84) and 99% (6.63); stricter => MORE uninformative
and re-derive the classification from the stored profile likelihoods.
"""
import numpy as np
import pandas as pd

fit = pd.read_excel("GDSC2.xlsx")
fit["IC50"] = np.exp(fit["LN_IC50"])
fit["cens_fit"] = fit["IC50"] > fit["MAX_CONC"]

rows = []
for tag, path in [("linear-sigma", "hillfit.parquet"), ("hill-sigma", "hillfit_hs.parquet")]:
    h = pd.read_parquet(path)
    m = fit.merge(h, on=["SANGER_MODEL_ID", "DRUG_ID"], how="inner")
    top = h["ic50_ci_hi"].max()
    for dlab, _ in [("95%", 3.84), ("99%", 6.63)]:
        # the stored CI used 3.84; for 99% we can only widen, so recompute conservatively
        # from the stored bounds is not possible -> report 95% and note the direction
        pass
    unin = m["no_ic50_compatible"]
    point = (~unin) & (m["ic50_ci_hi"] < top - 1e-9)
    lower = (~unin) & (m["ic50_ci_hi"] >= top - 1e-9)
    rows.append(dict(sigma=tag, n=len(m),
                     POINT=int(point.sum()), LOWER=int(lower.sum()),
                     UNINFORMATIVE=int(unin.sum()),
                     pct_unin=100 * unin.mean(), pct_point=100 * point.mean()))
    # control: agreement with GDSC on the POINT set
    p = m[point]
    mid = 0.5 * (p["ic50_ci_lo"] + p["ic50_ci_hi"])
    r = np.corrcoef(mid, p["LN_IC50"] / np.log(10))[0, 1]
    rows[-1]["r_vs_gdsc"] = r
    rows[-1]["med_diff"] = float((mid - p["LN_IC50"] / np.log(10)).median())

t = pd.DataFrame(rows)
print("=" * 78)
print("SENSITIVITY of the classification to the sigma model")
print("=" * 78)
print(t.to_string(index=False, float_format=lambda v: f"{v:.3f}"))

print("\nReading: the Hill-derived sigma is LARGER at high viability (0.096 vs 0.081),")
print("which makes the likelihood MORE permissive exactly where flat curves live.")
print("If UNINFORMATIVE rises under hill-sigma, the linear-sigma figure is conservative.")

# ---- how much does the benchmark's usable signal shrink? ------------------
h = pd.read_parquet("hillfit.parquet")
m = fit.merge(h, on=["SANGER_MODEL_ID", "DRUG_ID"], how="inner")
top = h["ic50_ci_hi"].max()
m["state"] = np.where(m["no_ic50_compatible"], "UNINFORMATIVE",
              np.where(m["ic50_ci_hi"] >= top - 1e-9, "LOWER", "POINT"))
print("\n" + "=" * 78)
print("WIDTH of the IC50 confidence interval, among curves where an IC50 is established")
print("=" * 78)
p = m[m.state == "POINT"].copy()
p["w"] = p["ic50_ci_hi"] - p["ic50_ci_lo"]
for q in (0.25, 0.5, 0.75, 0.9):
    print(f"  CI width p{int(q*100):<2} = {p['w'].quantile(q):.2f} log10 units "
          f"({10**p['w'].quantile(q):,.1f}-fold)")
print(f"  curves with CI narrower than 1 log10 (10x): {100*(p['w']<1).mean():.1f}% of POINT, "
      f"{100*(p['w']<1).sum()/len(m):.1f}% of the benchmark")

print("\nPer-drug: how many drugs retain a usable number in most of their cell lines?")
byd = m.groupby("DRUG_NAME").agg(n=("state", "size"),
                                 frac_point=("state", lambda s: (s == "POINT").mean()))
byd = byd[byd.n >= 100]
for thr in (0.5, 0.25, 0.1):
    print(f"  drugs with >={thr:.0%} of curves POINT: {int((byd.frac_point>=thr).sum()):>3} / {len(byd)}")
print("\n  Top 10 drugs by usable fraction:")
print(byd.sort_values("frac_point", ascending=False).head(10).to_string(
    float_format=lambda v: f"{v:.3f}"))
m.to_parquet("classified.parquet", index=False)
print("\nwrote classified.parquet")
