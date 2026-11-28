"""E19: how much does the 77.6% depend on the 95% profile-likelihood threshold? (2026-11-19)

hillfit.py classifies with DELTA = 3.84 (chi-square, 1 df, 95%) and does not save the statistics a
different threshold needs. This script reruns hillfit.py's grid exactly (same curves, same sigma,
same EC50 x Hill grid, same 80 IC50 bins), keeps the best fit, the best no-IC50 fit and the profile,
and classifies at four thresholds. At 3.84 it must reproduce the released states (GDSC2_rescored, Hill sigma) exactly,
which checks the reimplementation; it asserts that before reporting anything.

Run from data/work/ (heavy CPU, ~242k curves):
  python ../../tools/e19_threshold.py sigma_hill.npy
"""
import sys

import numpy as np
import pandas as pd

SIGSRC = sys.argv[1] if len(sys.argv) > 1 else "linear"
MAXPTS, CHUNK, NBIN = 12, 20000, 80
DELTAS = {"90%": 2.706, "95% (primary)": 3.841, "97.5%": 5.024, "99%": 6.635}

cur = pd.read_parquet("curves.parquet").sort_values(["SANGER_MODEL_ID", "DRUG_ID", "CONC"])
cur["lc"] = np.log10(cur["CONC"])
gk = [cur["SANGER_MODEL_ID"], cur["DRUG_ID"]]
g = cur.groupby(gk, observed=True, sort=True)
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
if SIGSRC != "linear":
    sd = np.load(SIGSRC)
cur["sig"] = np.interp(prelim, ctr, sd)

keys = g.size().reset_index()[["SANGER_MODEL_ID", "DRUG_ID"]]
n_per = g.size().to_numpy()
starts = np.concatenate([[0], np.cumsum(n_per)[:-1]])
take = np.minimum(n_per, MAXPTS)
NCUR = len(keys)
C = np.full((NCUR, MAXPTS), np.nan); V = np.full((NCUR, MAXPTS), np.nan); S = np.full((NCUR, MAXPTS), np.nan)
ac, av, asg = cur["CONC"].to_numpy(), cur["viab"].to_numpy(), cur["sig"].to_numpy()
for i, (s0, t) in enumerate(zip(starts, take)):
    C[i, :t], V[i, :t], S[i, :t] = ac[s0:s0 + t], av[s0:s0 + t], asg[s0:s0 + t]
W = np.where(np.isnan(C), 0.0, 1.0 / np.nan_to_num(S, nan=1.0) ** 2)
Cf = np.nan_to_num(C, nan=1.0); Vf = np.nan_to_num(V, nan=0.0)
lcmin, lcmax = np.log10(np.nanmin(C)), np.log10(np.nanmax(C))
EC = np.logspace(lcmin - 3, lcmax + 4, 70)
H = np.array([0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0])
ic_edges = np.linspace(lcmin - 3, lcmax + 4, NBIN + 1)
ic_ctr = 0.5 * (ic_edges[1:] + ic_edges[:-1])

BEST = np.empty(NCUR); PROF = np.empty((NCUR, NBIN)); NOIC = np.empty(NCUR)
for lo in range(0, NCUR, CHUNK):
    hi = min(lo + CHUNK, NCUR)
    c, v, w = Cf[lo:hi], Vf[lo:hi], W[lo:hi]
    k = hi - lo
    best = np.full(k, np.inf); prof = np.full((k, NBIN), np.inf); noic = np.full(k, np.inf)
    for h in H:
        for ec in EC:
            s = 1.0 / (1.0 + (c / ec) ** h)
            a = 1.0 - s
            num = (w * a * (v - s)).sum(axis=1)
            den = (w * a * a).sum(axis=1)
            einf = np.clip(np.where(den > 1e-12, num / np.maximum(den, 1e-12), 0.0), 0.0, 1.0)
            sse = (w * (v - (s + einf[:, None] * a)) ** 2).sum(axis=1)
            best = np.minimum(best, sse)
            ok = einf < 0.5
            with np.errstate(all="ignore"):
                ratio = (1.0 - einf) / np.maximum(0.5 - einf, 1e-12) - 1.0
                lic = np.log10(ec) + np.log10(np.clip(ratio, 1e-12, None)) / h
            b = np.digitize(lic, ic_edges) - 1
            ii = np.nonzero(ok & (b >= 0) & (b < NBIN))[0]
            if ii.size:
                np.minimum.at(prof, (ii, b[ii]), sse[ii])
            noic = np.where(~ok & (sse < noic), sse, noic)
    BEST[lo:hi] = best; PROF[lo:hi] = prof; NOIC[lo:hi] = noic
    print(f"  {hi:,}/{NCUR:,}", end="\r", flush=True)
print()

# reference states: the released (Hill-sigma, primary) table, or classified.parquet for linear sigma
cl = (pd.read_parquet("GDSC2_rescored.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID", "state"]) if SIGSRC != "linear"
      else pd.read_parquet("classified.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID", "state"]))
ref = keys.merge(cl, on=["SANGER_MODEL_ID", "DRUG_ID"], how="left").state.to_numpy()
inref = pd.notna(ref)
grid_top = ic_ctr[NBIN - 1]
rows = []
for lab, dlt in DELTAS.items():
    inCI = PROF <= (BEST[:, None] + dlt)
    has = inCI.any(axis=1)
    first = np.argmax(inCI, axis=1); last = NBIN - 1 - np.argmax(inCI[:, ::-1], axis=1)
    hi_ = np.where(has, ic_ctr[last], np.nan); lo_ = np.where(has, ic_ctr[first], np.nan)
    state = np.where(NOIC <= BEST + dlt, "UNINFORMATIVE", np.where(hi_ >= grid_top - 1e-9, "LOWER", "POINT"))
    st_ = state[inref]
    pt = (state == "POINT") & inref
    rows.append(dict(threshold=lab, delta=dlt, curves=int(inref.sum()),
                     unidentified=float((st_ != "POINT").mean()), lower_only=int((st_ == "LOWER").sum()),
                     median_ci_width_log10=float(np.median((hi_ - lo_)[pt])),
                     agree_with_primary=float((st_ == ref[inref]).mean())))
    if dlt == 3.841:
        agree = (st_ == ref[inref]).mean()
        print(f"reimplementation check at 3.84: agreement with classified.parquet {agree:.5f}")
        assert agree > 0.999, "did not reproduce the primary classification; wrong sigma source?"
T = pd.DataFrame(rows)
print(T.to_string(index=False, float_format=lambda v: f"{v:.4f}"))
T.to_csv("e19_threshold.csv", index=False)
print("wrote e19_threshold.csv")
