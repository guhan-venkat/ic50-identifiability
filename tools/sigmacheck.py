"""Is sigma calibrated, or did I inflate it and thereby manufacture "UNINFORMATIVE"?

Two checks:
 1. sigma was estimated from LINEAR-fit residuals. A linear fit misfits a sigmoid, so its
    residuals contain structure, not just noise -> sigma too large -> everything compatible
    with everything. Re-estimate from HILL-fit residuals and compare.
 2. If sigma is right, the weighted SSE at the best fit should be ~chi2 with (npts - 3) df.
    Median weighted SSE well below npts-3 proves sigma is too large.
"""
import numpy as np
import pandas as pd

MAXPTS = 12
cur = pd.read_parquet("curves.parquet").sort_values(["SANGER_MODEL_ID", "DRUG_ID", "CONC"])
h = pd.read_parquet("hillfit.parquet")

gk = [cur["SANGER_MODEL_ID"], cur["DRUG_ID"]]
g = cur.groupby(gk, observed=True, sort=True)
n_per = g.size().to_numpy()
starts = np.concatenate([[0], np.cumsum(n_per)[:-1]])
take = np.minimum(n_per, MAXPTS)
NCUR = len(n_per)
C = np.full((NCUR, MAXPTS), np.nan); V = np.full((NCUR, MAXPTS), np.nan)
ac, av = cur["CONC"].to_numpy(), cur["viab"].to_numpy()
for i, (s0, t) in enumerate(zip(starts, take)):
    C[i, :t], V[i, :t] = ac[s0:s0 + t], av[s0:s0 + t]

ec = 10.0 ** h["log_ec50"].to_numpy()[:, None]
hh = h["hill"].to_numpy()[:, None]
ei = h["einf"].to_numpy()[:, None]
with np.errstate(all="ignore"):
    s = 1.0 / (1.0 + (C / ec) ** hh)
pred = ei + (1.0 - ei) * s
res = V - pred
ok = ~np.isnan(C)

print("HILL-fit residual SD by fitted-viability bin (vs the LINEAR-fit sigma used before):")
lin_ctr = np.array([0.00, 0.30, 0.50, 0.65, 0.75, 0.82, 0.88, 0.93, 0.97, 1.02, 1.10, 1.30])
lin_sd = np.array([0.095, 0.119, 0.153, 0.167, 0.145, 0.119, 0.098, 0.085, 0.081, 0.084, 0.103, 0.137])
pv = pred[ok]; rv = res[ok]
new = []
for c0, s0 in zip(lin_ctr, lin_sd):
    sel = np.abs(pv - c0) < 0.04
    if sel.sum() > 500:
        sd_ = rv[sel].std()
        new.append(sd_)
        print(f"   viab~{c0:5.2f}  n={sel.sum():>8,}  hill-sigma={sd_:.4f}   "
              f"linear-sigma={s0:.4f}   ratio={sd_/s0:.2f}")
    else:
        new.append(np.nan)
new = pd.Series(new).interpolate(limit_direction="both").to_numpy()
print(f"\n  median ratio hill/linear sigma: {np.nanmedian(new/lin_sd):.3f}")

print("\nCHI-SQUARE CALIBRATION of the weighted SSE actually used:")
sig_lin = np.interp(np.nan_to_num(pred, nan=1.0), lin_ctr, lin_sd)
w = np.where(ok, 1.0 / sig_lin ** 2, 0.0)
sse = np.nansum(w * np.nan_to_num(res, nan=0.0) ** 2, axis=1)
df = take - 3
print(f"  median weighted SSE {np.median(sse):.2f}   median df {np.median(df):.0f}")
print(f"  ratio SSE/df: median {np.median(sse/df):.3f}   (1.0 = correctly calibrated)")
if np.median(sse / df) < 0.8:
    print("  => sigma is TOO LARGE. The test is too permissive and UNINFORMATIVE is inflated.")
elif np.median(sse / df) > 1.25:
    print("  => sigma is TOO SMALL. The test is too strict.")
else:
    print("  => sigma is adequately calibrated.")

print("\n  Same, using the HILL-derived sigma instead:")
sig_new = np.interp(np.nan_to_num(pred, nan=1.0), lin_ctr, new)
w2 = np.where(ok, 1.0 / sig_new ** 2, 0.0)
sse2 = np.nansum(w2 * np.nan_to_num(res, nan=0.0) ** 2, axis=1)
print(f"  ratio SSE/df: median {np.median(sse2/df):.3f}")
np.save("sigma_hill.npy", new)
print("\nwrote sigma_hill.npy")
