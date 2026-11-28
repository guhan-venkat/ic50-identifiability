"""ic50id: is the IC50 of a dose-response curve identified by its data?

Two functions:

identify(conc, viab)
    Fits v(c) = E_inf + (1 - E_inf) / (1 + (c / EC50)^h), E_inf in [0, 1], h > 0, to every curve by
    weighted least squares on a grid (EC50 x h, E_inf solved exactly), and computes a profile-
    likelihood 95% interval on the absolute IC50 (the concentration where v = 0.5). Each curve gets
    one state:
      "identified"    the best fit with no IC50 (E_inf >= 0.5) is rejected and the interval is
                      bounded above: the IC50 is a concentration the data support
      "unidentified"  a curve that never reaches 50% fits within the threshold
      "lower_bound"   no-IC50 rejected but the interval is open above (never occurs with a free
                      lower plateau; kept for completeness)
    This is the procedure of the paper's primary classification (hillfit.py with the Hill-residual
    noise model). Called on all of GDSC2's curves at once with the default noise model it
    reproduces the released states (tests/test_reproduce.py).

censored_concordance(drug, identified, ic50_log10, top_dose_log10, prediction)
    A within-drug concordance index that uses every curve and imputes nothing: identified pairs
    are ordered by IC50, an identified curve and an unidentified one are ordered (the unidentified
    one is more resistant) when the identified IC50 lies within the other curve's tested range,
    and two unidentified curves are not compared.

Only numpy is required.
"""
from __future__ import annotations

import numpy as np

__all__ = ["identify", "censored_concordance", "GDSC2_SIGMA", "SIGMA_CENTRES", "chi2_per_df"]
__version__ = "0.1.0"

#: viability bin centres of the noise model
SIGMA_CENTRES = np.array([0.0, 0.30, 0.50, 0.65, 0.75, 0.82, 0.88, 0.93, 0.97, 1.02, 1.10, 1.30])
#: GDSC2's noise model: SD of a single-well viability at each centre, from Hill-fit residuals
GDSC2_SIGMA = np.array([0.021268723801533586, 0.06138065375499596, 0.08202172501209745,
                        0.07978204740513575, 0.07613044870905972, 0.07163675646672904,
                        0.0662917543323427, 0.06486975394726319, 0.09628169612092721,
                        0.10160752917098577, 0.10160752917098577, 0.10160752917098577])
HILL_GRID = np.array([0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0])


def _pack(conc, viab):
    """list of 1-D arrays (or a 2-D array, NaN-padded) -> padded arrays sorted by dose, all points."""
    if isinstance(conc, np.ndarray) and conc.ndim == 2:
        conc = [r[~np.isnan(r)] for r in conc]
        viab = [r[~np.isnan(r)] for r in np.asarray(viab, float)]
    n = len(conc)
    width = max(len(c) for c in conc)
    C = np.full((n, width), np.nan)
    V = np.full((n, width), np.nan)
    for i, (c, v) in enumerate(zip(conc, viab)):
        c = np.asarray(c, float); v = np.asarray(v, float)
        o = np.argsort(c, kind="stable")
        C[i, :len(o)], V[i, :len(o)] = c[o], v[o]
    return C, V


def _sigma(C, V, centres, sd):
    """sigma at each point's preliminary linear-fit prediction (viability on log10 dose)."""
    ok = ~np.isnan(C)
    lc = np.where(ok, np.log10(np.where(ok, C, 1.0)), 0.0)
    n = ok.sum(1)
    xm = lc.sum(1) / n
    ym = np.where(ok, V, 0.0).sum(1) / n
    dx = np.where(ok, lc - xm[:, None], 0.0)
    dy = np.where(ok, V - ym[:, None], 0.0)
    sl = (dx * dy).sum(1) / np.maximum((dx * dx).sum(1), 1e-300)
    pre = ym[:, None] + sl[:, None] * dx
    return np.where(ok, np.interp(pre, centres, sd), np.nan)


def identify(conc, viab, sigma=GDSC2_SIGMA, centres=SIGMA_CENTRES, delta=3.841, n_ec50=70, n_bins=80,
             conc_range=None, max_points=12, chunk=20000):
    """Classify each curve's IC50 as identified, unidentified or lower bound.

    conc, viab : list of 1-D arrays (one per curve; doses in any unit, replicate wells averaged
        or not), or 2-D NaN-padded arrays. Viability is the fraction of the untreated control.
    sigma, centres : noise model, SD of one viability measurement at each viability centre.
        The default is GDSC2's. For another screen estimate its own (see chi2_per_df).
    delta : likelihood-ratio threshold (3.841 = chi-square 1 df, 95%).
    conc_range : (min, max) dose that sets the grid, which spans 3 decades below to 4 above.
        Default: the range of the input, so call this on a whole screen at once to reproduce the
        paper's grid.
    Returns a dict of arrays: state, ic50_log10_lo, ic50_log10_hi (95% interval, bin centres,
    log10 of the dose unit; NaN unless identified), log_ec50, hill, einf (best fit), wsse (best
    weighted SSE), wsse_no_ic50 (best weighted SSE with E_inf >= 0.5), n_points.
    """
    C, V = _pack(conc, viab)
    S = _sigma(C, V, centres, np.asarray(sigma, float))   # linear fit on every point, as hillfit.py
    C, V, S = C[:, :max_points], V[:, :max_points], S[:, :max_points]   # then the lowest max_points doses
    W = np.where(np.isnan(C), 0.0, 1.0 / np.nan_to_num(S, nan=1.0) ** 2)
    Cf, Vf = np.nan_to_num(C, nan=1.0), np.nan_to_num(V, nan=0.0)
    lo_c, hi_c = (np.nanmin(C), np.nanmax(C)) if conc_range is None else conc_range
    lcmin, lcmax = np.log10(lo_c), np.log10(hi_c)
    EC = np.logspace(lcmin - 3, lcmax + 4, n_ec50)
    edges = np.linspace(lcmin - 3, lcmax + 4, n_bins + 1)
    ctr = 0.5 * (edges[1:] + edges[:-1])
    n = len(C)
    BEST = np.empty(n); NOIC = np.empty(n); LEC = np.empty(n); HH = np.empty(n); EI = np.empty(n)
    LO = np.full(n, np.nan); HI = np.full(n, np.nan)
    for a0 in range(0, n, chunk):
        a1 = min(a0 + chunk, n)
        c, v, w = Cf[a0:a1], Vf[a0:a1], W[a0:a1]
        k = a1 - a0
        best = np.full(k, np.inf); noic = np.full(k, np.inf); prof = np.full((k, n_bins), np.inf)
        lec = np.zeros(k); hh = np.zeros(k); ei = np.zeros(k)
        for h in HILL_GRID:
            for ec in EC:
                s = 1.0 / (1.0 + (c / ec) ** h)
                a = 1.0 - s
                num = (w * a * (v - s)).sum(1)
                den = (w * a * a).sum(1)
                e = np.clip(np.where(den > 1e-12, num / np.maximum(den, 1e-12), 0.0), 0.0, 1.0)
                sse = (w * (v - (s + e[:, None] * a)) ** 2).sum(1)
                imp = sse < best
                best[imp] = sse[imp]; lec[imp] = np.log10(ec); hh[imp] = h; ei[imp] = e[imp]
                ok = e < 0.5
                with np.errstate(all="ignore"):
                    lic = np.log10(ec) + np.log10(np.clip((1 - e) / np.maximum(0.5 - e, 1e-12) - 1, 1e-12, None)) / h
                b = np.digitize(lic, edges) - 1
                ii = np.nonzero(ok & (b >= 0) & (b < n_bins))[0]
                if ii.size:
                    np.minimum.at(prof, (ii, b[ii]), sse[ii])
                noic = np.where(~ok & (sse < noic), sse, noic)
        inc = prof <= best[:, None] + delta
        has = inc.any(1)
        first = np.argmax(inc, 1)
        last = n_bins - 1 - np.argmax(inc[:, ::-1], 1)
        BEST[a0:a1], NOIC[a0:a1], LEC[a0:a1], HH[a0:a1], EI[a0:a1] = best, noic, lec, hh, ei
        LO[a0:a1] = np.where(has, ctr[first], np.nan)
        HI[a0:a1] = np.where(has, ctr[last], np.nan)
    state = np.where(NOIC <= BEST + delta, "unidentified",
                     np.where(HI >= ctr[-1] - 1e-9, "lower_bound", "identified"))
    idn = state == "identified"
    return dict(state=state, ic50_log10_lo=np.where(idn, LO, np.nan), ic50_log10_hi=np.where(idn, HI, np.nan),
                log_ec50=LEC, hill=HH, einf=EI, wsse=BEST, wsse_no_ic50=NOIC,
                n_points=(~np.isnan(C)).sum(1), grid_step=edges[1] - edges[0])


def chi2_per_df(result):
    """median weighted SSE per degree of freedom (n_points - 3) of identify()'s best fits.

    Near 1 when the noise model suits the screen. If it is c instead, a common correction is to
    scale sigma by sqrt(c) and classify again (the paper does this per screen)."""
    df = np.maximum(result["n_points"] - 3, 1)
    return float(np.median(result["wsse"] / df))


def censored_concordance(drug, identified, ic50_log10, top_dose_log10, prediction, step=0.1913,
                         min_each=10, higher_is_resistant=True):
    """Within-drug concordance of a prediction with identified IC50s and identification states.

    drug : label per curve. identified : bool per curve. ic50_log10 : identified IC50 (interval
    midpoint; ignored for unidentified curves). top_dose_log10 : log10 of each curve's highest
    tested dose. prediction : any score per curve; by default higher = more resistant (pass
    higher_is_resistant=False for AUC- or AAC-like predictions).
    Pairs: identified vs identified, ordered by IC50 when at least `step` apart; identified i vs
    unidentified j, j more resistant, when ic50_i <= top_dose_j; unidentified pairs not compared.
    Prediction ties count 0.5. Drugs need >= min_each identified and unidentified curves.
    Returns (median over drugs, dict of per-drug arrays: drug, C, C_ii, C_iu, share_iu, n_pairs).
    """
    drug = np.asarray(drug); idn = np.asarray(identified, bool)
    val = np.asarray(ic50_log10, float); top = np.asarray(top_dose_log10, float)
    r = np.asarray(prediction, float) * (1.0 if higher_is_resistant else -1.0)
    out = {k: [] for k in ("drug", "C", "C_ii", "C_iu", "share_iu", "n_pairs")}
    for d in np.unique(drug):
        j = np.where((drug == d) & np.isfinite(r))[0]
        I, U = j[idn[j]], j[~idn[j]]
        if len(I) < min_each or len(U) < min_each:
            continue
        dv = val[I][:, None] - val[I][None, :]
        dr = r[I][:, None] - r[I][None, :]
        comp = dv >= step - 1e-9
        n_ii = int(comp.sum()); c_ii = ((dr > 0) & comp).sum() + 0.5 * ((dr == 0) & comp).sum()
        comp2 = val[I][:, None] <= top[U][None, :]
        d2 = r[U][None, :] - r[I][:, None]
        n_iu = int(comp2.sum()); c_iu = ((d2 > 0) & comp2).sum() + 0.5 * ((d2 == 0) & comp2).sum()
        nn = n_ii + n_iu
        out["drug"].append(d)
        out["C"].append((c_ii + c_iu) / nn if nn else np.nan)
        out["C_ii"].append(c_ii / n_ii if n_ii else np.nan)
        out["C_iu"].append(c_iu / n_iu if n_iu else np.nan)
        out["share_iu"].append(n_iu / nn if nn else np.nan)
        out["n_pairs"].append(nn)
    out = {k: np.asarray(v) for k, v in out.items()}
    return (float(np.nanmedian(out["C"])) if len(out["C"]) else np.nan), out
