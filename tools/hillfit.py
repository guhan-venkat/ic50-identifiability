"""Per-curve Hill fit with a heteroscedastic likelihood + profile-likelihood interval on the
ABSOLUTE IC50 (concentration where viability = 0.5).

Replaces the FLAT/DECLINING threshold test with the question that actually matters:
what does the data CONSTRAIN? Each curve lands in one of three states:
  POINT         - IC50 identified, finite two-sided CI
  LOWER         - right-censored: a lower bound only
  UNINFORMATIVE - the data are compatible with no IC50 existing at all

Model: viab(c) = Einf + (1-Einf)/(1+(c/EC50)^h),  Einf in [0,1], h > 0.
An absolute IC50 exists only when Einf < 0.5.
Grid over (EC50, h); Einf solved analytically (the model is linear in Einf).
Weighted by a heteroscedastic sigma(viability) estimated from preliminary linear-fit residuals.
"""
import os, sys
import numpy as np
import pandas as pd

SIGSRC = sys.argv[1] if len(sys.argv)>1 else "linear"
OUT = sys.argv[2] if len(sys.argv)>2 else "hillfit.parquet"

MAXPTS, CHUNK, NBIN, DELTA = 12, 20000, 80, 3.84   # chi2(1) 95%

cur = pd.read_parquet("curves.parquet").sort_values(["SANGER_MODEL_ID", "DRUG_ID", "CONC"])
cur["lc"] = np.log10(cur["CONC"])
gk = [cur["SANGER_MODEL_ID"], cur["DRUG_ID"]]
g = cur.groupby(gk, observed=True, sort=True)

# ---- preliminary linear fit -> heteroscedastic sigma(viability) -----------
ym = g["viab"].transform("mean").to_numpy()
xm = g["lc"].transform("mean").to_numpy()
dx = cur["lc"].to_numpy() - xm
dy = cur["viab"].to_numpy() - ym
sxy = pd.Series(dx * dy, index=cur.index).groupby(gk, observed=True, sort=True).sum()
sxx = pd.Series(dx * dx, index=cur.index).groupby(gk, observed=True, sort=True).sum()
sl = (sxy / sxx).reindex(pd.MultiIndex.from_arrays(gk)).to_numpy()
prelim = ym + sl * dx
resid = dy - sl * dx

ctr = np.array([0.0, 0.30, 0.50, 0.65, 0.75, 0.82, 0.88, 0.93, 0.97, 1.02, 1.10, 1.30])
edges = np.concatenate([[-np.inf], 0.5 * (ctr[1:] + ctr[:-1]), [np.inf]])
bi = np.digitize(prelim, edges) - 1
sd = np.array([resid[bi == k].std() if (bi == k).sum() > 200 else np.nan for k in range(len(ctr))])
sd = pd.Series(sd).interpolate(limit_direction="both").to_numpy()
print("sigma(viability):")
print("  " + "  ".join(f"{c:.2f}:{s:.3f}" for c, s in zip(ctr, sd)))
if SIGSRC != "linear":
    sd = np.load(SIGSRC)
    print("  using HILL-derived sigma:", np.round(sd,4).tolist())
cur["sig"] = np.interp(prelim, ctr, sd)

# ---- pack into padded arrays ---------------------------------------------
keys = g.size().reset_index()[["SANGER_MODEL_ID", "DRUG_ID"]]
n_per = g.size().to_numpy()
starts = np.concatenate([[0], np.cumsum(n_per)[:-1]])
take = np.minimum(n_per, MAXPTS)
NCUR = len(keys)
C = np.full((NCUR, MAXPTS), np.nan)
V = np.full((NCUR, MAXPTS), np.nan)
S = np.full((NCUR, MAXPTS), np.nan)
ac, av, asg = cur["CONC"].to_numpy(), cur["viab"].to_numpy(), cur["sig"].to_numpy()
for i, (s0, t) in enumerate(zip(starts, take)):
    C[i, :t], V[i, :t], S[i, :t] = ac[s0:s0 + t], av[s0:s0 + t], asg[s0:s0 + t]
W = np.where(np.isnan(C), 0.0, 1.0 / np.nan_to_num(S, nan=1.0) ** 2)
Cf = np.nan_to_num(C, nan=1.0)
Vf = np.nan_to_num(V, nan=0.0)
print(f"curves packed: {NCUR:,}   median points/curve {np.median(take):.0f}")

lcmin, lcmax = np.log10(np.nanmin(C)), np.log10(np.nanmax(C))
EC = np.logspace(lcmin - 3, lcmax + 4, 70)
H = np.array([0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0])
ic_edges = np.linspace(lcmin - 3, lcmax + 4, NBIN + 1)
ic_ctr = 0.5 * (ic_edges[1:] + ic_edges[:-1])
print(f"grid {len(EC)}x{len(H)}; EC50 {EC[0]:.1e} to {EC[-1]:.1e} uM; "
      f"tested range {10**lcmin:.1e} to {10**lcmax:.1e} uM")

BEST = np.empty(NCUR); LEC = np.empty(NCUR); HH = np.empty(NCUR); EI = np.empty(NCUR)
PROF = np.empty((NCUR, NBIN)); NOIC = np.empty(NCUR)

for lo in range(0, NCUR, CHUNK):
    hi = min(lo + CHUNK, NCUR)
    c, v, w = Cf[lo:hi], Vf[lo:hi], W[lo:hi]
    k = hi - lo
    best = np.full(k, np.inf); lec = np.zeros(k); hh = np.zeros(k); ei = np.zeros(k)
    prof = np.full((k, NBIN), np.inf); noic = np.full(k, np.inf)
    for h in H:
        for ec in EC:
            s = 1.0 / (1.0 + (c / ec) ** h)
            a = 1.0 - s
            num = (w * a * (v - s)).sum(axis=1)
            den = (w * a * a).sum(axis=1)
            einf = np.clip(np.where(den > 1e-12, num / np.maximum(den, 1e-12), 0.0), 0.0, 1.0)
            sse = (w * (v - (s + einf[:, None] * a)) ** 2).sum(axis=1)

            imp = sse < best
            best[imp] = sse[imp]; lec[imp] = np.log10(ec); hh[imp] = h; ei[imp] = einf[imp]

            ok = einf < 0.5
            with np.errstate(all="ignore"):
                ratio = (1.0 - einf) / np.maximum(0.5 - einf, 1e-12) - 1.0
                lic = np.log10(ec) + np.log10(np.clip(ratio, 1e-12, None)) / h
            b = np.digitize(lic, ic_edges) - 1
            good = ok & (b >= 0) & (b < NBIN)
            ii = np.nonzero(good)[0]
            if ii.size:
                np.minimum.at(prof, (ii, b[ii]), sse[ii])
            bad = ~ok
            noic = np.where(bad & (sse < noic), sse, noic)
    BEST[lo:hi] = best; LEC[lo:hi] = lec; HH[lo:hi] = hh; EI[lo:hi] = einf * 0 + ei
    PROF[lo:hi] = prof; NOIC[lo:hi] = noic
    print(f"  {hi:,}/{NCUR:,}", end="\r")
print()

inCI = PROF <= (BEST[:, None] + DELTA)
has = inCI.any(axis=1)
first = np.argmax(inCI, axis=1)
last = NBIN - 1 - np.argmax(inCI[:, ::-1], axis=1)
out = keys.copy()
out["sse"] = BEST
out["log_ec50"] = LEC
out["hill"] = HH
out["einf"] = EI
out["ic50_ci_lo"] = np.where(has, ic_ctr[first], np.nan)
out["ic50_ci_hi"] = np.where(has, ic_ctr[last], np.nan)
out["ic50_exists_rejected"] = ~has                       # no IC50 value fits acceptably
out["no_ic50_compatible"] = NOIC <= (BEST + DELTA)       # "drug never reaches 50%" fits fine
out["maxconc"] = np.nanmax(C, axis=1)
out["minconc"] = np.nanmin(C, axis=1)
out["npts"] = take
out.to_parquet(OUT, index=False)
print(f"wrote {OUT}  ({len(out):,} curves)")
