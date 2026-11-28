"""Split censored curves into those still declining at the top of the range and those that are flat.

Follows from P1. Tobit assumes the event (reaching 50% kill) would happen at a higher dose, so
the observation is right-censored. A drug that produces no dose-response at all has no finite
IC50: the quantity does not exist. These are different kinds of missing value and need
different models (right-censoring vs a cure/mixture model).

Test: among censored curves, whether viability is still declining at the top of the range
(DECLINING) or not (FLAT).
"""
import numpy as np
import pandas as pd

cur = pd.read_parquet("curves.parquet")
j = pd.read_parquet("p1_joined.parquet")

cur["lc"] = np.log10(cur["CONC"])
g = cur.groupby(["SANGER_MODEL_ID", "DRUG_ID"], observed=True)

# per-curve slope of viability vs log10 concentration, and low->high drop
def stats(df):
    x = df["lc"].to_numpy(); y = df["viab"].to_numpy()
    xm = x.mean()
    sxx = ((x - xm) ** 2).sum()
    slope = (((x - xm) * (y - y.mean())).sum() / sxx) if sxx > 0 else np.nan
    resid = y - (y.mean() + slope * (x - xm))
    return pd.Series({"slope": slope,
                      "rmse": np.sqrt((resid ** 2).mean()),
                      "v_lo": y[x.argmin()], "v_hi": y[x.argmax()]})

print("computing per-curve dose-response slopes (242k curves)...")
s = g[["lc", "viab"]].apply(stats).reset_index()
s["drop"] = s["v_lo"] - s["v_hi"]
m = j.merge(s, on=["SANGER_MODEL_ID", "DRUG_ID"], how="inner")
print(f"joined: {len(m):,}\n")

cens = m[m.cens_empirical]
obs = m[~m.cens_empirical]
print(f"censored curves (never reached 50% kill): {len(cens):,}")
print(f"observed curves:                          {len(obs):,}\n")

# noise scale for judging a drop: per-curve residual rmse
noise = m["rmse"].median()
print(f"median per-curve residual RMSE (noise scale): {noise:.4f}")

for lab, s_ in (("observed", obs), ("censored", cens)):
    print(f"\n{lab}:")
    print(f"  slope (viab per log10 conc): median {s_.slope.median():+.4f}  "
          f"p25 {s_.slope.quantile(.25):+.4f}  p75 {s_.slope.quantile(.75):+.4f}")
    print(f"  drop (v_low - v_high):       median {s_['drop'].median():+.4f}  "
          f"p90 {s_['drop'].quantile(.90):+.4f}")
    print(f"  viability at top dose:       median {s_.v_hi.median():.3f}")

print("\ncensored curves, split by whether a dose-response exists")
thr = 0.10  # a 10-point viability drop across the whole range
flat = cens["drop"] < thr
print(f"  FLAT      (drop < {thr:.2f}, no usable dose-response): "
      f"{flat.sum():>7,} = {100*flat.mean():5.1f}% of censored")
print(f"  DECLINING (drop >= {thr:.2f}, right-censored):          "
      f"{(~flat).sum():>7,} = {100*(~flat).mean():5.1f}% of censored")
print(f"\n  FLAT curves as a share of all curves: {100*flat.sum()/len(m):.1f}%"
      f"  ({flat.sum():,} of {len(m):,} rows)")

print("\n  IC50 reported by GDSC for the FLAT curves:")
f_ = cens[flat]
print(f"    median reported IC50 {f_.IC50.median():,.1f} uM   "
      f"vs median MAX_CONC {f_.MAX_CONC.median():,.1f} uM   "
      f"median {(f_.IC50/f_.MAX_CONC).median():,.1f}x above max tested")

print("\n  and for the DECLINING censored curves:")
d_ = cens[~flat]
print(f"    median reported IC50 {d_.IC50.median():,.1f} uM   "
      f"median {(d_.IC50/d_.MAX_CONC).median():,.1f}x above max tested")

m.to_parquet("decomposed.parquet", index=False)
print("\nwrote decomposed.parquet")
