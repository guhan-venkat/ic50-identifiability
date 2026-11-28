"""E20 (docs/13, pre-registered 2026-11-20): does the unidentified share depend on the free lower plateau?

The primary model, v = E_inf + (1 - E_inf) / (1 + (c / EC50)^h) with E_inf free in [0, 1], lets
any incomplete curve also fit "no IC50". GDSC's own model fixes the bottom at zero (full kill).
This script refits every GDSC2 curve both ways in one pass over the primary grid (same curves,
sigma, EC50 x Hill grid and 80 IC50 bins as hillfit.py / e19_threshold.py) and reports:

  free model    reproduces the released primary states (asserted, as in e19)
  full kill     E_inf = 0, so IC50 = EC50; 95% profile interval [lo, hi] (bin centres, delta 3.84),
                each curve grouped against its own top dose: in range (hi <= top), straddling
                (lo <= top < hi), above range (lo > top). Repeated with the Hill grid restricted to
                h >= 0.5 and h >= 1.0 (slope sensitivity).
  LR statistic  D = SSE(full kill, h >= 0.3) - SSE(free); full kill rejected when D > 3.84
                (conservative on the boundary; 2.71 reported beside it)

Run from data/work/ (CPU, about a minute):  python ../../tools/e20_fixed_plateau.py sigma_hill.npy
Writes e20_fixed_plateau.csv (summary), e20_crosstab.csv, e20_per_curve.parquet.
"""
import sys

import numpy as np
import pandas as pd

SIGSRC = sys.argv[1] if len(sys.argv) > 1 else "sigma_hill.npy"
MAXPTS, CHUNK, NBIN, DELTA = 12, 20000, 80, 3.841
FLOORS = (0.3, 0.5, 1.0)

# ---- curves and sigma exactly as hillfit.py / e19_threshold.py ----------------------------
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
ctr = np.array([0.0, 0.30, 0.50, 0.65, 0.75, 0.82, 0.88, 0.93, 0.97, 1.02, 1.10, 1.30])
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
step = ic_edges[1] - ic_edges[0]
ltop = np.log10(np.nanmax(C, axis=1))
print(f"curves {NCUR:,}; IC50 grid step {step:.4f} log10")

BEST = np.empty(NCUR); PROF = np.empty((NCUR, NBIN)); NOIC = np.empty(NCUR)
FBEST = {f: np.empty(NCUR) for f in FLOORS}
FPROF = {f: np.empty((NCUR, NBIN)) for f in FLOORS}
FH = np.empty(NCUR)                       # best-fit slope under full kill, h >= 0.3
for lo in range(0, NCUR, CHUNK):
    hi = min(lo + CHUNK, NCUR)
    c, v, w = Cf[lo:hi], Vf[lo:hi], W[lo:hi]
    k = hi - lo
    best = np.full(k, np.inf); prof = np.full((k, NBIN), np.inf); noic = np.full(k, np.inf)
    fbest = {f: np.full(k, np.inf) for f in FLOORS}
    fprof = {f: np.full((k, NBIN), np.inf) for f in FLOORS}
    fh = np.zeros(k)
    for h in H:
        for ec in EC:
            s = 1.0 / (1.0 + (c / ec) ** h)
            a = 1.0 - s
            # free plateau (identical to hillfit.py)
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
        # full kill: E_inf = 0, so IC50 = EC50 and the profile is evaluated directly at the 80 bin
        # centres (the 70-value EC50 grid would leave some bins empty)
        for b0, l0 in enumerate(ic_ctr):
            s = 1.0 / (1.0 + (c / 10.0 ** l0) ** h)
            sse0 = (w * (v - s) ** 2).sum(axis=1)
            for f in FLOORS:
                if h >= f - 1e-12:
                    if f == FLOORS[0]:
                        fh = np.where(sse0 < fbest[f], h, fh)
                    fbest[f] = np.minimum(fbest[f], sse0)
                    fprof[f][:, b0] = np.minimum(fprof[f][:, b0], sse0)
    BEST[lo:hi] = best; PROF[lo:hi] = prof; NOIC[lo:hi] = noic; FH[lo:hi] = fh
    for f in FLOORS:
        FBEST[f][lo:hi] = fbest[f]; FPROF[f][lo:hi] = fprof[f]
    print(f"  {hi:,}/{NCUR:,}", end="\r", flush=True)
print()

# ---- free model: reproduce the released primary states -----------------------------------
inCI = PROF <= (BEST[:, None] + DELTA)
has = inCI.any(axis=1)
last = NBIN - 1 - np.argmax(inCI[:, ::-1], axis=1)
hi_free = np.where(has, ic_ctr[last], np.nan)
state = np.where(NOIC <= BEST + DELTA, "UNINFORMATIVE",
                 np.where(hi_free >= ic_ctr[NBIN - 1] - 1e-9, "LOWER", "POINT"))
ref = keys.merge(pd.read_parquet("GDSC2_rescored.parquet", columns=["SANGER_MODEL_ID", "DRUG_ID", "state"]),
                 on=["SANGER_MODEL_ID", "DRUG_ID"], how="left").state.to_numpy()
inref = pd.notna(ref)
agree = (state[inref] == ref[inref]).mean()
print(f"reimplementation check: free-plateau states agree with GDSC2_rescored on {agree:.5f} of {inref.sum():,} curves")
assert agree > 0.999, "did not reproduce the primary classification"
ident = (ref == "POINT")

# ---- full kill ----------------------------------------------------------------------------
out = keys.copy()
out["primary_state"] = ref
out["ltop"] = ltop
out["D"] = FBEST[0.3] - BEST
out["fk_hill"] = FH
for f in FLOORS:
    inc = FPROF[f] <= (FBEST[f][:, None] + DELTA)
    hs = inc.any(axis=1)
    first = np.argmax(inc, axis=1); lst = NBIN - 1 - np.argmax(inc[:, ::-1], axis=1)
    lo_ = np.where(hs, ic_ctr[first], np.nan); hi_ = np.where(hs, ic_ctr[lst], np.nan)
    grp = np.where(hi_ <= ltop, "in range", np.where(lo_ <= ltop, "straddling", "above range"))
    tag = str(f).replace(".", "")
    out[f"fk_lo_{tag}"] = lo_; out[f"fk_hi_{tag}"] = hi_; out[f"fk_group_{tag}"] = grp
    out[f"fk_hi_at_grid_top_{tag}"] = lst == NBIN - 1
out = out[inref].reset_index(drop=True)
ident = (out.primary_state == "POINT").to_numpy()
un = ~ident
N = len(out)

rows = []
def add(stat, val, note=""):
    rows.append(dict(statistic=stat, value=val, note=note))
    print(f"  {stat:<78} {val:10.4f}  {note}")

print("\nFULL KILL (E_inf = 0), h >= 0.3, all released curves")
add("primary identified share", ident.mean())
for gname in ("in range", "straddling", "above range"):
    add(f"full kill: share {gname}", (out.fk_group_03 == gname).mean())
add("full kill: interval reaches the grid top (4 decades above the highest dose)", out.fk_hi_at_grid_top_03.mean())
print("\nAMONG CURVES UNIDENTIFIED UNDER THE PRIMARY MODEL")
u = out[un]
add("unidentified: full kill cannot exclude IC50 above top dose (straddling or above)",
    u.fk_group_03.isin(["straddling", "above range"]).mean())
add("unidentified: full kill bounded in range", (u.fk_group_03 == "in range").mean())
add("unidentified: full kill rejected, D > 3.84", (u.D > 3.841).mean())
add("unidentified: full kill rejected, D > 2.71 (boundary-corrected 95%)", (u.D > 2.706).mean())
cens = u[u.fk_group_03.isin(["straddling", "above range"])]
for f in FLOORS:
    tag = str(f).replace(".", "")
    add(f"censored unidentified: median upper end above top dose, h >= {f} (log10)",
        float(np.median(cens[f"fk_hi_{tag}"] - cens.ltop)))
    add(f"censored unidentified: share whose upper end is the grid top, h >= {f}",
        float(cens[f"fk_hi_at_grid_top_{tag}"].mean()))
shift = cens.fk_hi_03 - cens.fk_hi_10
add("censored unidentified: median shift of upper end, h >= 0.3 minus h >= 1.0 (log10)", float(np.median(shift)))
add("censored unidentified: median full-kill best-fit slope", float(np.median(cens.fk_hill)))
print("\nAMONG CURVES IDENTIFIED UNDER THE PRIMARY MODEL")
iu = out[ident]
add("identified: full kill bounded in range", (iu.fk_group_03 == "in range").mean())
add("identified: full kill rejected, D > 3.84", (iu.D > 3.841).mean())
add("all curves: full kill rejected, D > 3.84", (out.D > 3.841).mean())

X = pd.crosstab(out.primary_state, out.fk_group_03, margins=True)
print("\n" + X.to_string())
X.to_csv("e20_crosstab.csv")
T = pd.DataFrame(rows)
T.to_csv("e20_fixed_plateau.csv", index=False)
out.to_parquet("e20_per_curve.parquet", index=False)

# ---- pre-registered verdicts --------------------------------------------------------------
v = dict(zip(T.statistic, T.value))
inr, pid = v["full kill: share in range"], v["primary identified share"]
print("\nPRE-REGISTERED (docs/13 E20)")
print(f"  E20a in range under full kill {inr:.3f} vs primary identified {pid:.3f} (within 0.05) -> "
      f"{'PASS' if abs(inr - pid) <= 0.05 else 'FAIL'}")
e20b = v["unidentified: full kill cannot exclude IC50 above top dose (straddling or above)"]
print(f"  E20b unidentified, cannot exclude IC50 above top dose under full kill {e20b:.3f} (bar >= 0.90) -> "
      f"{'PASS' if e20b >= 0.90 else 'FAIL'}")
e20c = v["censored unidentified: median shift of upper end, h >= 0.3 minus h >= 1.0 (log10)"]
print(f"  E20c median shift of upper end when slope floor 0.3 -> 1.0: {e20c:.3f} log10 (bar > 1) -> "
      f"{'PASS' if e20c > 1 else 'FAIL'}")
e20d = v["unidentified: full kill rejected, D > 3.84"]
print(f"  E20d unidentified rejecting full kill {e20d:.3f} (bar < 0.5) -> {'PASS' if e20d < 0.5 else 'FAIL'}")
print("wrote e20_fixed_plateau.csv, e20_crosstab.csv, e20_per_curve.parquet")
