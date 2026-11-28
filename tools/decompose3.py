"""Fix the power problem: a per-curve sigma on 5 residual df is far too noisy.

Pool the residual variance across all curves of the same DRUG (hundreds of curves, thousands
of df) instead. First check the variance really is poolable - i.e. that noise does not depend
strongly on viability level - then redo the FLAT/DECLINING test with the pooled sigma.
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
cur["resid"] = dy - slope.reindex(idx).to_numpy() * dx
cur["fitted"] = ym + slope.reindex(idx).to_numpy() * dx

# ---- is the noise poolable? ---------------------------------------------
print("Is residual noise homoscedastic in viability? (|resid| by fitted-viability decile)")
cur["bin"] = pd.qcut(cur["fitted"].clip(-0.2, 1.4), 10, duplicates="drop")
h = cur.groupby("bin", observed=True)["resid"].agg(sd="std", n="size")
for b, r in h.iterrows():
    print(f"  fitted {str(b):<16} n={int(r.n):>7,}  resid SD={r.sd:.4f}")
print(f"  ratio max/min SD across deciles: {h.sd.max()/h.sd.min():.2f}x")

# ---- pooled sigma per drug ----------------------------------------------
sse = cur.groupby(gk, observed=True, sort=True)["resid"].apply(lambda r: (r ** 2).sum())
dfree = nn - 2
per = pd.DataFrame({"sse": sse, "df": dfree, "slope": slope, "sxx": sxx, "n": nn}).reset_index()
per.columns = ["SANGER_MODEL_ID", "DRUG_ID", "sse", "df", "slope", "sxx", "n"]
pool = per.groupby("DRUG_ID").agg(sse=("sse", "sum"), df=("df", "sum"), ncur=("sse", "size"))
pool["sigma"] = np.sqrt(pool.sse / pool.df)
print(f"\npooled sigma per drug: median {pool.sigma.median():.4f}, "
      f"p5 {pool.sigma.quantile(.05):.4f}, p95 {pool.sigma.quantile(.95):.4f}")
print(f"median df behind each pooled sigma: {pool.df.median():,.0f}  "
      f"(vs 5 per curve before)")

per = per.merge(pool[["sigma", "df"]].rename(columns={"df": "pdf"}), on="DRUG_ID")
per["se"] = per["sigma"] / np.sqrt(per["sxx"])
per["t"] = per["slope"] / per["se"]
per["p"] = st.t.cdf(per["t"], per["pdf"])

m = dec.merge(per[["SANGER_MODEL_ID", "DRUG_ID", "slope", "se", "t", "p", "sigma"]],
              on=["SANGER_MODEL_ID", "DRUG_ID"], how="inner", suffixes=("", "_new"))
cens = m[m.cens_empirical].copy()
pv = np.sort(cens["p"].to_numpy()); k = len(pv)
qq = np.minimum.accumulate((pv * k / np.arange(1, k + 1))[::-1])[::-1]
thr_p = pv[qq < 0.05].max() if (qq < 0.05).any() else 0.0
cens["declining"] = cens["p"] <= thr_p

lr = cur.groupby(gk, observed=True)["lc"].agg(lambda v: v.max() - v.min()).reset_index()
lr.columns = ["SANGER_MODEL_ID", "DRUG_ID", "logrange"]
cens = cens.merge(lr, on=["SANGER_MODEL_ID", "DRUG_ID"])

print("\n" + "=" * 70)
print("FLAT / DECLINING with POOLED sigma (BH q < 0.05)")
print("=" * 70)
nd, nf = int(cens.declining.sum()), int((~cens.declining).sum())
print(f"  DECLINING : {nd:>7,} = {100*cens.declining.mean():5.1f}% of censored")
print(f"  FLAT      : {nf:>7,} = {100*(1-cens.declining.mean()):5.1f}% of censored")
print(f"  FLAT as a share of the WHOLE benchmark: {100*nf/len(m):.1f}%")
print(f"  (per-curve sigma gave 89.9% of censored / 65.0% of benchmark - that was underpowered)")

flat = cens[~cens.declining]
mdd = st.t.ppf(0.95, flat["p"].pipe(lambda s: 2000)) * flat["se"]   # pooled df is large
print(f"\nDetectability - detectability now:")
print(f"  median minimum-detectable slope : {mdd.median():.4f} per log10 conc")
print(f"  median tested range             : {flat.logrange.median():.2f} log10 units")
print(f"  => detectable total drop        : {(mdd.median()*flat.logrange.median()):.3f}"
      f"   (was 0.189)")
print(f"  observed median total drop in FLAT: {flat['drop'].median():.3f}")

out = m.merge(cens[["SANGER_MODEL_ID", "DRUG_ID", "declining"]],
              on=["SANGER_MODEL_ID", "DRUG_ID"], how="left")
out.to_parquet("decomposed3.parquet", index=False)
print("\nwrote decomposed3.parquet")
