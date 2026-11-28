"""Make the FLAT/DECLINING split principled, not threshold-based.

Per curve, regress viability on log10(conc) and test H0: slope = 0 using the curve's own
residual noise. FLAT = cannot reject a zero slope. Then report what WOULD have been
detectable, sweep the threshold, and check the FLAT class against known biology.
"""
import numpy as np
import pandas as pd
from scipy import stats as st

cur = pd.read_parquet("curves.parquet")
dec = pd.read_parquet("decomposed.parquet")
cur["lc"] = np.log10(cur["CONC"])

gk = [cur["SANGER_MODEL_ID"], cur["DRUG_ID"]]
g = cur.groupby(gk, observed=True, sort=True)
nn = g.size()
xm = g["lc"].transform("mean").to_numpy()
ym = g["viab"].transform("mean").to_numpy()
dx = cur["lc"].to_numpy() - xm
dy = cur["viab"].to_numpy() - ym

sxy = pd.Series(dx * dy, index=cur.index).groupby(gk, observed=True, sort=True).sum()
sxx = pd.Series(dx * dx, index=cur.index).groupby(gk, observed=True, sort=True).sum()
slope = sxy / sxx

idx = pd.MultiIndex.from_arrays(gk)
resid = dy - slope.reindex(idx).to_numpy() * dx
sse = pd.Series(resid ** 2, index=cur.index).groupby(gk, observed=True, sort=True).sum()
dfree = nn - 2
s2 = sse / dfree
se = np.sqrt(s2 / sxx)
tstat = slope / se
logrange = g["lc"].max() - g["lc"].min()

res = pd.DataFrame({
    "slope": slope, "se": se, "t": tstat, "n": nn, "logrange": logrange,
    "p": st.t.cdf(tstat.to_numpy(), dfree.to_numpy()),      # H1: slope < 0
}).reset_index()
res.columns = ["SANGER_MODEL_ID", "DRUG_ID", "slope", "se", "t", "n", "logrange", "p"]

m = dec.merge(res.drop(columns=["slope"]), on=["SANGER_MODEL_ID", "DRUG_ID"], how="inner")
print(f"curves with slope test: {len(m):,}\n")

cens = m[m.cens_empirical].copy()
pv = np.sort(cens["p"].to_numpy())
k = len(pv)
qq = np.minimum.accumulate((pv * k / np.arange(1, k + 1))[::-1])[::-1]
thr_p = pv[qq < 0.05].max() if (qq < 0.05).any() else 0.0
cens["declining"] = cens["p"] <= thr_p

print("=" * 70)
print("PRINCIPLED SPLIT of censored curves (one-sided slope test, BH q < 0.05)")
print("=" * 70)
nd, nf = int(cens.declining.sum()), int((~cens.declining).sum())
print(f"  DECLINING (slope significantly < 0) : {nd:>7,} = {100*cens.declining.mean():5.1f}% of censored")
print(f"  FLAT      (cannot reject zero slope): {nf:>7,} = {100*(1-cens.declining.mean()):5.1f}% of censored")
print(f"  FLAT as a share of the WHOLE benchmark: {100*nf/len(m):.1f}%  ({nf:,} of {len(m):,})")

flat = cens[~cens.declining]
mdd = st.t.ppf(0.95, flat["n"] - 2) * flat["se"]
print(f"\nDetectability - what would have been detectable in the FLAT class:")
print(f"  median minimum-detectable slope : {mdd.median():.4f} viability per log10 conc")
print(f"  median tested range             : {flat.logrange.median():.2f} log10 units")
print(f"  => a total viability drop of {mdd.median()*flat.logrange.median():.3f} would have been seen")
print(f"  observed median total drop      : {flat['drop'].median():.3f}")

print("\nThreshold sweep (drop-based), for comparison with the test-based split:")
for t_ in (0.05, 0.10, 0.15, 0.20, 0.25):
    print(f"  drop < {t_:.2f}: {100*(cens['drop'] < t_).mean():5.1f}% of censored called FLAT")

print("\n" + "=" * 70)
print("BIOLOGICAL FACE VALIDITY of the FLAT class")
print("=" * 70)
fit = pd.read_excel("GDSC2.xlsx")[["DRUG_ID", "DRUG_NAME", "PUTATIVE_TARGET", "TCGA_DESC"]].drop_duplicates(
    subset=["DRUG_ID"])
cc = cens.merge(fit, on="DRUG_ID", how="left", suffixes=("", "_y"))
byd = (cc.groupby("DRUG_NAME")
         .agg(n=("declining", "size"), frac_flat=("declining", lambda s: 1 - s.mean()),
              target=("PUTATIVE_TARGET", "first"))
         .query("n >= 150").sort_values("frac_flat"))
print("\nMost DECLINING (real but sub-50% response) - these should be real drugs:")
print(byd.head(8).to_string(float_format=lambda v: f"{v:.3f}"))
print("\nMost FLAT (no dose-response at all):")
print(byd.tail(8).to_string(float_format=lambda v: f"{v:.3f}"))

out = m.merge(cens[["SANGER_MODEL_ID", "DRUG_ID", "declining"]],
              on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
out.to_parquet("decomposed2.parquet", index=False)
print("\nwrote decomposed2.parquet")
