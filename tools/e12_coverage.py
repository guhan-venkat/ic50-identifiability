"""E12: calibration of the profile-likelihood classifier, by parametric simulation.

docs/03 checked calibration by chi2/df (1.047). That tests the noise model, not the interval.
This takes 20,000 GDSC2 curves at random, uses each curve's own fitted Hill parameters (Hill-sigma
fit, hillfit_hs.parquet) and its own concentrations as the truth, simulates new viabilities with
the same heteroscedastic noise, refits with the same machinery, and asks:
  - when a true IC50 exists (true Einf < 0.5), how often does the 95% interval contain it,
    and how often is the curve called POINT?
  - when no true IC50 exists (true Einf >= 0.5), how often is a POINT (false IC50) called?
  - is LOWER ever produced? (docs/03: LOWER = 0 on real data)
Run from data/work/.
"""
import numpy as np
import pandas as pd

rng = np.random.default_rng(2026)
DELTA, NBIN = 3.84, 80
H = np.array([0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0])

hf = pd.read_parquet("hillfit_hs.parquet")
cur = pd.read_parquet("curves.parquet")
sd = np.load("sigma_hill.npy")
CTR = np.array([0.0, 0.30, 0.50, 0.65, 0.75, 0.82, 0.88, 0.93, 0.97, 1.02, 1.10, 1.30])
pick = hf.sample(20000, random_state=1)
cur = cur.merge(pick[["SANGER_MODEL_ID", "DRUG_ID"]], on=["SANGER_MODEL_ID", "DRUG_ID"])
cur = cur.sort_values(["SANGER_MODEL_ID", "DRUG_ID", "CONC"])
g = cur.groupby(["SANGER_MODEL_ID", "DRUG_ID"], sort=True)
keys = g.size().index.to_frame(index=False)
truth = keys.merge(pick, on=["SANGER_MODEL_ID", "DRUG_ID"])
n = len(keys)
n_per = g.size().to_numpy(); take = np.minimum(n_per, 12)
starts = np.concatenate([[0], np.cumsum(n_per)[:-1]])
C = np.full((n, 12), np.nan)
ac = cur.CONC.to_numpy()
for i, (s0, t) in enumerate(zip(starts, take)):
    C[i, :t] = ac[s0:s0 + t]

lec, h, einf = truth.log_ec50.to_numpy(), truth.hill.to_numpy(), truth.einf.to_numpy()
s = 1 / (1 + (C / 10 ** lec[:, None]) ** h[:, None])
mu = s + einf[:, None] * (1 - s)
sig = np.interp(mu, CTR, sd)
V = mu + rng.normal(size=mu.shape) * sig
true_exists = einf < 0.5
with np.errstate(all="ignore"):
    true_lic = np.where(true_exists, lec + np.log10((1 - einf) / (0.5 - einf) - 1) / h, np.nan)

# refit with the docs/03 machinery (sigma evaluated at the observed value, as in a real fit)
S = np.interp(V, CTR, sd)
W = np.where(np.isnan(C), 0.0, 1 / np.nan_to_num(S, nan=1.0) ** 2)
Cf, Vf = np.nan_to_num(C, nan=1.0), np.nan_to_num(V, nan=0.0)
lcmin, lcmax = np.log10(np.nanmin(cur.CONC)), np.log10(np.nanmax(cur.CONC))
EC = np.logspace(lcmin - 3, lcmax + 4, 70)
edges = np.linspace(lcmin - 3, lcmax + 4, NBIN + 1); ctr = 0.5 * (edges[1:] + edges[:-1])
best = np.full(n, np.inf); prof = np.full((n, NBIN), np.inf); noic = np.full(n, np.inf)
for hh in H:
    for ec in EC:
        ss = 1 / (1 + (Cf / ec) ** hh); a = 1 - ss
        num = (W * a * (Vf - ss)).sum(1); den = (W * a * a).sum(1)
        e = np.clip(np.where(den > 1e-12, num / np.maximum(den, 1e-12), 0), 0, 1)
        sse = (W * (Vf - (ss + e[:, None] * a)) ** 2).sum(1)
        best = np.minimum(best, sse)
        ok = e < 0.5
        with np.errstate(all="ignore"):
            lic = np.log10(ec) + np.log10(np.clip((1 - e) / np.maximum(0.5 - e, 1e-12) - 1, 1e-12, None)) / hh
        b = np.digitize(lic, edges) - 1
        ii = np.nonzero(ok & (b >= 0) & (b < NBIN))[0]
        if ii.size:
            np.minimum.at(prof, (ii, b[ii]), sse[ii])
        noic = np.where(~ok & (sse < noic), sse, noic)
inCI = prof <= best[:, None] + DELTA
has = inCI.any(1)
lo = np.where(has, ctr[np.argmax(inCI, 1)], np.nan)
hi = np.where(has, ctr[NBIN - 1 - np.argmax(inCI[:, ::-1], 1)], np.nan)
state = np.where(noic <= best + DELTA, "UNINFORMATIVE",
                 np.where(hi >= ctr[-1] - 1e-9, "LOWER", "POINT"))
half = (edges[1] - edges[0]) / 2                         # grid resolution tolerance
cover = (true_lic >= lo - half) & (true_lic <= hi + half)
inrange = true_exists & (true_lic <= np.log10(np.nanmax(C, 1)))
print(f"simulated curves: {n:,}; true IC50 exists {true_exists.mean():.1%}; "
      f"exists inside tested range {inrange.mean():.1%}")
print(f"states: " + ", ".join(f"{k} {v:.1%}" for k, v in pd.Series(state).value_counts(normalize=True).items()))
pt = state == "POINT"
print(f"\ntrue IC50 exists and lies in range (n={inrange.sum():,}): called POINT {pt[inrange].mean():.1%}; "
      f"95% CI covers truth {cover[inrange & pt].mean():.1%} of POINT calls")
print(f"true IC50 exists but lies above the tested range (n={(true_exists & ~inrange).sum():,}): "
      f"called POINT {pt[true_exists & ~inrange].mean():.1%}")
print(f"no true IC50 (Einf >= 0.5, n={(~true_exists).sum():,}): false POINT {pt[~true_exists].mean():.1%}")
print(f"LOWER calls: {(state == 'LOWER').sum()}")
print(f"\nPOINT calls whose truth has no IC50 (false discoveries): "
      f"{(~true_exists & pt).sum()} of {pt.sum():,} = {(~true_exists & pt).sum()/pt.sum():.2%}")
pd.DataFrame({"true_lic": true_lic, "true_exists": true_exists, "log_maxconc": np.log10(np.nanmax(C, 1)),
              "state": state, "ci_lo": lo, "ci_hi": hi, "covers": cover}).to_parquet("e12_sim.parquet", index=False)
