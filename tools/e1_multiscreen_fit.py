"""E1 (docs/13): the docs/03 profile-likelihood identification analysis, applied to every screen in
PharmacoDB (CCLE, CTRPv2, FIMM, GDSC1, GDSC2, GRAY, PRISM, UHNBreast, gCSI) with one pipeline.

Per screen:
  1. average replicate wells at the same dose (PharmacoDB already does this for most studies)
  2. pass 1: heteroscedastic sigma(viability) from preliminary linear-fit residuals
  3. Hill fit by weighted least squares on a (EC50, h) grid with Einf solved analytically
  4. pass 2: sigma re-estimated from pass-1 HILL residuals, as in docs/03 (primary), refit
  5. profile-likelihood 95% interval on the absolute IC50 -> POINT / LOWER / UNINFORMATIVE
Also stores per-curve bounded measures used by E3 and E9: observed Emax, viability interpolated at
fixed concentrations (inside the tested range only), and a normalised in-window AUC.

Run from data/work/. Writes e1_fits.parquet and prints the per-screen summary.
"""
import glob
import sys

import numpy as np
import pandas as pd
from scipy.stats import chi2 as chi2dist

DELTA, NBIN, CHUNK = 3.84, 90, 20000
# "cal" (primary): robust MAD-based sigma, then one per-screen scale factor so the median
# chi2/df matches its expectation under the fitted model. "raw": plain SD, no rescaling.
MODE = sys.argv[1] if len(sys.argv) > 1 else "cal"
OUTF = "e1_fits.parquet" if MODE == "cal" else "e1_fits_raw.parquet"
H = np.array([0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0])
FIXED = [0.01, 0.1, 1.0, 10.0]                      # uM, for VIAB@C

cols = ["exp_id", "dataset", "cell_uid", "cell", "tissue", "compound_id", "compound",
        "AAC", "IC50", "EC50", "Einf", "HS", "dose", "response"]
fs = sorted(glob.glob("ext/pdb/*.parquet"))
D = pd.concat([pd.read_parquet(f, columns=cols) for f in fs], ignore_index=True)
D = D[(D.dose > 0) & D.response.notna()]
D["viab"] = D.response / 100.0
print(f"rows {len(D):,} from {len(fs)} compound files")

# one row per (experiment, dose)
meta = D.drop_duplicates("exp_id").set_index("exp_id")[
    ["dataset", "cell_uid", "cell", "tissue", "compound_id", "compound", "AAC", "IC50", "EC50",
     "Einf", "HS"]]
A = D.groupby(["exp_id", "dose"], sort=True).viab.mean().reset_index()
A["lc"] = np.log10(A.dose)
A = A.merge(meta[["dataset"]], left_on="exp_id", right_index=True)


def pack(a, maxpts):
    g = a.groupby("exp_id", sort=True)
    keys = g.size().index.to_numpy()
    n_per = g.size().to_numpy()
    starts = np.concatenate([[0], np.cumsum(n_per)[:-1]])
    take = np.minimum(n_per, maxpts)
    n = len(keys)
    C = np.full((n, maxpts), np.nan); V = np.full((n, maxpts), np.nan)
    ac, av = a.dose.to_numpy(), a.viab.to_numpy()
    for i, (s0, t) in enumerate(zip(starts, take)):
        C[i, :t], V[i, :t] = ac[s0:s0 + t], av[s0:s0 + t]
    return keys, C, V, take


CTR = np.array([0.0, 0.30, 0.50, 0.65, 0.75, 0.82, 0.88, 0.93, 0.97, 1.02, 1.10, 1.30])


def sigma_curve(pred, resid):
    edges = np.concatenate([[-np.inf], 0.5 * (CTR[1:] + CTR[:-1]), [np.inf]])
    bi = np.digitize(pred, edges) - 1
    spread = ((lambda r: 1.4826 * np.median(np.abs(r - np.median(r)))) if MODE == "cal"
              else (lambda r: r.std()))
    sd = np.array([spread(resid[bi == k]) if (bi == k).sum() > 200 else np.nan
                   for k in range(len(CTR))])
    return pd.Series(sd).interpolate(limit_direction="both").to_numpy()


def fit(C, V, S):
    n = len(C)
    W = np.where(np.isnan(C), 0.0, 1.0 / np.nan_to_num(S, nan=1.0) ** 2)
    Cf, Vf = np.nan_to_num(C, nan=1.0), np.nan_to_num(V, nan=0.0)
    lcmin, lcmax = np.log10(np.nanmin(C)), np.log10(np.nanmax(C))
    EC = np.logspace(lcmin - 3, lcmax + 4, 80)
    ic_edges = np.linspace(lcmin - 3, lcmax + 4, NBIN + 1)
    ic_ctr = 0.5 * (ic_edges[1:] + ic_edges[:-1])
    BEST = np.empty(n); LEC = np.empty(n); HH = np.empty(n); EI = np.empty(n)
    PROF = np.empty((n, NBIN)); NOIC = np.empty(n)
    for lo in range(0, n, CHUNK):
        hi = min(lo + CHUNK, n)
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
                ii = np.nonzero(ok & (b >= 0) & (b < NBIN))[0]
                if ii.size:
                    np.minimum.at(prof, (ii, b[ii]), sse[ii])
                noic = np.where(~ok & (sse < noic), sse, noic)
        BEST[lo:hi] = best; LEC[lo:hi] = lec; HH[lo:hi] = hh; EI[lo:hi] = ei
        PROF[lo:hi] = prof; NOIC[lo:hi] = noic
    inCI = PROF <= (BEST[:, None] + DELTA)
    has = inCI.any(axis=1)
    first = np.argmax(inCI, axis=1)
    last = NBIN - 1 - np.argmax(inCI[:, ::-1], axis=1)
    lo_ci = np.where(has, ic_ctr[first], np.nan)
    hi_ci = np.where(has, ic_ctr[last], np.nan)
    noic_ok = NOIC <= BEST + DELTA
    state = np.where(noic_ok, "UNINFORMATIVE",
                     np.where(hi_ci >= ic_ctr[-1] - 1e-9, "LOWER", "POINT"))
    return dict(sse=BEST, log_ec50=LEC, hill=HH, einf=EI, ci_lo=lo_ci, ci_hi=hi_ci, state=state)


def hill_pred(C, lec, h, einf):
    s = 1.0 / (1.0 + (C / 10.0 ** lec[:, None]) ** h[:, None])
    return s + einf[:, None] * (1 - s)


out = []
for ds, a in A.groupby("dataset"):
    maxpts = int(a.groupby("exp_id").size().max())
    keys, C, V, take = pack(a, maxpts)
    lc = np.log10(C)
    # pass 1 sigma: linear fit per curve
    xm = np.nanmean(lc, 1, keepdims=True); ym = np.nanmean(V, 1, keepdims=True)
    sl = np.nansum((lc - xm) * (V - ym), 1, keepdims=True) / np.nansum((lc - xm) ** 2, 1, keepdims=True)
    pre = ym + sl * (lc - xm)
    ok = np.isfinite(V)
    sd1 = sigma_curve(pre[ok], (V - pre)[ok])
    S1 = np.interp(pre, CTR, sd1)
    f1 = fit(C, V, S1)
    # pass 2 sigma: Hill residuals (primary, as in docs/03)
    hp = hill_pred(C, f1["log_ec50"], f1["hill"], f1["einf"])
    sd2 = sigma_curve(hp[ok], (V - hp)[ok])
    S2 = np.interp(hp, CTR, sd2)
    f2 = fit(C, V, S2)
    dof = np.maximum(take - 3, 1)
    chi = f2["sse"] / dof
    scale = 1.0
    if MODE == "cal":
        expect = np.median(chi2dist.median(dof) / dof)
        scale = float(np.sqrt(np.median(chi) / expect))
        f2 = fit(C, V, S2 * scale)
        chi = f2["sse"] / dof
    # bounded, model-free per-curve measures
    vmin = np.nanmin(V, 1)
    cmax = np.nanmax(C, 1); cmin = np.nanmin(C, 1)
    order = np.argsort(np.nan_to_num(C, nan=np.inf), 1)
    Cs = np.take_along_axis(C, order, 1); Vs = np.take_along_axis(V, order, 1)
    viab_fixed = {}
    for fc in FIXED:
        vv = np.full(len(C), np.nan)
        inr = (cmin <= fc) & (cmax >= fc)
        for i in np.nonzero(inr)[0]:
            m = np.isfinite(Cs[i])
            vv[i] = np.interp(np.log10(fc), np.log10(Cs[i, m]), Vs[i, m])
        viab_fixed[fc] = vv
    lcs = np.log10(Cs)
    with np.errstate(all="ignore"):
        trap = np.nansum(0.5 * (Vs[:, 1:] + Vs[:, :-1]) * np.diff(lcs, axis=1), 1)
        auc_win = trap / (np.log10(cmax) - np.log10(cmin))
    r = pd.DataFrame(dict(exp_id=keys, npts=take, min_conc=cmin, max_conc=cmax,
                          minviab=vmin, viab_at_max=np.array([Vs[i, np.isfinite(Vs[i])][-1]
                                                              for i in range(len(Vs))]),
                          chi2_df=chi, auc_window=np.clip(auc_win, -0.5, 2.0),
                          **{f"viab_{fc:g}uM": viab_fixed[fc] for fc in FIXED}, **f2))
    out.append(r)
    st_ = pd.Series(f2["state"]).value_counts(normalize=True)
    print(f"{ds:<10} curves {len(keys):>7,}  pts {np.median(take):>4.0f}  "
          f"range {np.median(cmax/cmin):>8.0f}x  top {np.median(cmax):>6.2f}uM  "
          f"sigma x{scale:.2f} chi2/df {np.median(chi):.2f}  POINT {100*st_.get('POINT',0):5.1f}%  "
          f"LOWER {100*st_.get('LOWER',0):4.1f}%  UNINF {100*st_.get('UNINFORMATIVE',0):5.1f}%  "
          f"never<=0.5 {100*(vmin>0.5).mean():5.1f}%", flush=True)

F = pd.concat(out, ignore_index=True).merge(meta, left_on="exp_id", right_index=True)
F.to_parquet(OUTF, index=False)
print(f"wrote {OUTF} ({len(F):,} curves)")
